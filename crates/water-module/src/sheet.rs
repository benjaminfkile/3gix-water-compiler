//! Sheet tiles of the frame (W5 brief items 3 to 6, `matter-format.md`
//! section 13, `client-compute.md` section 2.2).
//!
//! Vertex `(i, j)` of a surface tile (`matter-format.md` section 10.1) is
//! placed on the WGS84 ellipsoid by the core library and its geodetic
//! latitude and longitude come from the ellipsoid's normal there, exactly
//! as the biome module computes them ([`lat_lon`]).
//!
//! - Where water is: the fine tiles' fraction ([`water_tiles::fine::sample`]
//!   over the state map) at the fine level for the tile's vertex spacing,
//!   at every vertex of the `67 x 67` top grid. Presence is
//!   `round(255 f)`. A tile with no water at any of them is the empty
//!   sheet tile.
//! - The top, meters above the ellipsoid: at an ocean vertex the mean sea
//!   surface (coarse kind 2), at a lake or river vertex (any class above 1)
//!   the fine sample's surface, at a dry vertex the top of the nearest wet
//!   vertex of the grid ([`nearest`]: grid distance, ties to the lower row
//!   then the lower column), so the top stays level across a shore.
//! - Material ([`crate::optics`]): at ocean vertices from coarse kind 4, at
//!   lake and river vertices placeholders; a dry vertex takes the material
//!   of its nearest wet vertex.
//! - Rhythms ([`crate::tide`]): a tile with an ocean vertex carries 16; the
//!   terms at the stored vertices `(8p, 8q)` come from coarse kind 3, a
//!   stored vertex that is not ocean takes those of the nearest stored
//!   vertex that is (its own place when none is).
//! - Parent values: the same rules at the parent tile's vertices (the even
//!   vertices) with the parent's sampling levels; at level 0 the tile's
//!   own levels.
//!
//! Every step uses `+`, `-`, `*`, `/`, `sqrt`, `floor`, and the core
//! library's deterministic math, in a fixed order, so the bytes do not
//! depend on the machine or the thread count.

use std::collections::BTreeMap;
use std::f64::consts::{FRAC_PI_2, PI};

use gx_core::key::SurfaceKey;
use gx_core::matter::Compression;
use gx_core::sheet::{
    self, RhythmTerms, SheetTile, State, PARENT_RHYTHM_SIDE, PARENT_RHYTHM_STEP, PARENT_TOP_SIDE,
    PARENT_VERTICES, RHYTHM_SIDE, RHYTHM_STEP, TILE_VERTICES, TOP_SIDE,
};
use gx_core::surface::{ellipsoid_point, vertex_direction, TILE_QUADS};
use water_tiles::coarse::{
    optics as channel, tide_channel, TileKey, SEA_SURFACE, TIDES, WATER_OPTICS,
};
use water_tiles::fine::{self, class, FineKey, FineSample, FineTile, FINE_LEVELS};
use water_tiles::state::{StateMap, TileState};
use water_tiles::{bilinear, level_for, tiles_for_region, Grid, Tile, TileError};

use crate::geodesy::{atan2, A, B};
use crate::optics::{self, byte, ClarityCodes};
use crate::tide::{self, RHYTHMS, TABLE};

/// Widening of a tile's latitude and longitude box, radians, against
/// rounding in the vertex positions (about 6 mm on the ground).
pub const ANGLE_MARGIN: f64 = 1e-9;

/// Fine samples per coarse sample along a side: the fine grid's spacing is
/// 1/16 of the coarse grid's.
pub const FINE_PER_COARSE: u32 = 16;

/// The two grids the module reads: the fine grid and the coarse grid.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct Grids {
    /// The fine grid ([`Grid::FINE`] for the real data).
    pub fine: Grid,
    /// The coarse grid ([`Grid::WATER`] for the real data).
    pub coarse: Grid,
}

impl Grids {
    /// The grids of the real data.
    pub const REAL: Grids = Grids {
        fine: Grid::FINE,
        coarse: Grid::WATER,
    };

    /// The grids of a state map: its fine grid and the coarse grid of
    /// 1/16 as many rows and columns, or `None` when that is not a grid.
    pub fn of_states(states: &StateMap) -> Option<Grids> {
        let f = *states.grid();
        if !f.rows().is_multiple_of(FINE_PER_COARSE) {
            return None;
        }
        let coarse = Grid::new(f.rows() / FINE_PER_COARSE, f.cols() / FINE_PER_COARSE)?;
        Some(Grids { fine: f, coarse })
    }
}

/// The decoded source tiles of one request, over the state map of the
/// cut they come from.
pub struct Sources<'m> {
    /// The state map: the module's own ([`crate::states`]), or a
    /// directory's on the command line.
    pub states: &'m StateMap,
    /// The grids of [`Sources::states`].
    pub grids: Grids,
    /// The stored fine tiles, by id.
    pub fine: BTreeMap<u64, FineTile>,
    /// The coarse tiles, by id.
    pub coarse: BTreeMap<u64, Tile>,
}

impl<'m> Sources<'m> {
    /// Decodes the tiles passed to `gx_compile` over `states`. Fine tiles
    /// the map says are not stored are skipped undecoded.
    pub fn decode<'a>(
        states: &'m StateMap,
        tiles: impl Iterator<Item = (u64, &'a [u8])>,
    ) -> Result<Sources<'m>, String> {
        let grids = Grids::of_states(states)
            .ok_or_else(|| "the state map's grid has no coarse grid".to_string())?;
        let mut fine_tiles = BTreeMap::new();
        let mut coarse = BTreeMap::new();
        for (id, b) in tiles {
            if let Some(k) = FineKey::from_id(id) {
                if states.state_of(k) == TileState::Stored {
                    fine_tiles.insert(id, FineTile::decode_id(id, b).map_err(|e| e.to_string())?);
                }
            } else {
                coarse.insert(id, Tile::decode_id(id, b).map_err(|e| e.to_string())?);
            }
        }
        Ok(Sources {
            states,
            grids,
            fine: fine_tiles,
            coarse,
        })
    }
}

/// The vertex spacing of a tile of `level`, radians: a quarter turn over
/// `TILE_QUADS 2^level`.
pub fn spacing(level: u8) -> f64 {
    FRAC_PI_2 / (TILE_QUADS as f64 * (1u64 << level.min(62)) as f64)
}

/// The pyramid levels one vertex spacing reads.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct Levels {
    /// Fine level.
    pub fine: u8,
    /// Coarse kind 2 level.
    pub sea: u8,
    /// Coarse kind 4 level.
    pub optics: u8,
    /// Coarse kind 3 level, for the stored rhythm vertices (eight times
    /// the spacing).
    pub tides: u8,
}

impl Levels {
    /// The levels for vertex spacing `s` (radians).
    pub fn new(grids: &Grids, s: f64) -> Levels {
        Levels {
            fine: grids.fine.level_for(0, s),
            sea: level_for(&grids.coarse, &SEA_SURFACE, s),
            optics: level_for(&grids.coarse, &WATER_OPTICS, s),
            tides: level_for(&grids.coarse, &TIDES, RHYTHM_STEP as f64 * s),
        }
    }

    /// The levels of `key` and of its parent (the tile's own at level 0).
    pub fn of(grids: &Grids, key: &SurfaceKey) -> (Levels, Levels) {
        let s = spacing(key.level);
        let p = if key.level == 0 { s } else { 2.0 * s };
        (Levels::new(grids, s), Levels::new(grids, p))
    }
}

/// Geodetic latitude and longitude (radians) of the tile vertex `(i, j)`.
pub fn lat_lon(key: &SurfaceKey, i: i64, j: i64) -> (f64, f64) {
    let (_, n) = ellipsoid_point(vertex_direction(key, i, j), A, B);
    let lat = atan2(n[2], (n[0] * n[0] + n[1] * n[1]).sqrt());
    (lat, atan2(n[1], n[0]))
}

/// Whether the tile holds a pole: a polar face whose tile covers the
/// face's center.
pub fn holds_pole(key: &SurfaceKey) -> bool {
    if key.face < 4 {
        return false;
    }
    let half = 1u32 << key.level >> 1;
    let covers = |t: u32| key.level == 0 || t == half || t + 1 == half;
    covers(key.x) && covers(key.y)
}

/// The latitude and longitude box of every vertex the tile samples, the
/// border ring and the parent's ring (vertices `-2` to `66`) included
/// (radians, longitudes unwrapped from the first vertex's, so a box
/// across 180 degrees reaches past it). A tile holding a pole spans every
/// longitude.
pub fn bounds(key: &SurfaceKey) -> (f64, f64, f64, f64) {
    let last = TILE_QUADS as i64 + 2;
    let (lat0, lon0) = lat_lon(key, -2, -2);
    let (mut lat_lo, mut lat_hi, mut lon_lo, mut lon_hi) = (lat0, lat0, lon0, lon0);
    for j in -2..=last {
        for i in -2..=last {
            let (lat, mut lon) = lat_lon(key, i, j);
            if lon - lon0 > PI {
                lon -= 2.0 * PI;
            } else if lon - lon0 < -PI {
                lon += 2.0 * PI;
            }
            lat_lo = lat_lo.min(lat);
            lat_hi = lat_hi.max(lat);
            lon_lo = lon_lo.min(lon);
            lon_hi = lon_hi.max(lon);
        }
    }
    if holds_pole(key) {
        let (south, north) = if key.face == 4 {
            (lat_lo - ANGLE_MARGIN, FRAC_PI_2)
        } else {
            (-FRAC_PI_2, lat_hi + ANGLE_MARGIN)
        };
        return (south, north, -PI - 1.0, PI + 1.0);
    }
    (
        lat_lo - ANGLE_MARGIN,
        lat_hi + ANGLE_MARGIN,
        lon_lo - ANGLE_MARGIN,
        lon_hi + ANGLE_MARGIN,
    )
}

/// The uniform state of fine tile `(row, col)` of `level` as far as the
/// map tells: from the map on the levels it holds, and on coarser levels
/// the parent rule ([`TileState::parent`]) over the tile's descendants on
/// the coarsest level the map holds (a tile built only from all dry tiles
/// is all dry, though it is stored). Outside the grid: stored. A coarse
/// tile is not uniform: a tile over one is stored.
pub fn uniform_state(states: &StateMap, level: u8, row: u32, col: u32) -> TileState {
    let top = FINE_LEVELS - 1;
    if level <= top {
        return states.state(level, row, col);
    }
    let g = states.grid();
    let (rows, cols) = (g.tile_rows(top), g.tile_cols(top));
    let n = 1u32 << (level - top).min(31);
    let (r0, c0) = (row.saturating_mul(n), col.saturating_mul(n));
    if r0 >= rows || c0 >= cols {
        return TileState::Stored;
    }
    let mut first: Option<TileState> = None;
    for r in r0..r0.saturating_add(n).min(rows) {
        for c in c0..c0.saturating_add(n).min(cols) {
            let s = states.state(top, r, c);
            match first {
                _ if matches!(s, TileState::Stored | TileState::Coarse) => {
                    return TileState::Stored
                }
                None => first = Some(s),
                Some(f) if f != s => return TileState::Stored,
                Some(_) => {}
            }
        }
    }
    first.unwrap_or(TileState::Stored)
}

/// What the state map says of the fine tiles a surface key samples.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Region {
    /// The stored fine tiles of the tile's and the parent's fine levels,
    /// and the level 4 tiles coarse places among them read
    /// ([`fine::tiles_for_region`]), ascending and unique.
    pub fine: Vec<u64>,
    /// Whether any of those tiles may hold water: false when every one is
    /// all dry ([`uniform_state`]), and then the key is the empty sheet
    /// tile and reads nothing.
    pub wet: bool,
}

/// The [`Region`] of `key` on `states` (its grids `grids`).
pub fn region(grids: &Grids, states: &StateMap, key: &SurfaceKey) -> Region {
    let (la0, la1, lo0, lo1) = bounds(key);
    let (own, par) = Levels::of(grids, key);
    let mut ids = Vec::new();
    let mut wet = false;
    for level in [own.fine, par.fine] {
        for id in grids.fine.tiles_for_region(0, level, la0, la1, lo0, lo1) {
            let k = FineKey::from_grid_key(TileKey::from_id(id));
            wet |= uniform_state(states, k.level, k.row, k.col) != TileState::Dry;
        }
        ids.extend(fine::tiles_for_region(states, level, la0, la1, lo0, lo1));
    }
    ids.sort_unstable();
    ids.dedup();
    Region { fine: ids, wet }
}

/// The source tiles a surface key reads, ascending and unique, every one
/// of them stored according to `states`: nothing when the key's
/// [`Region`] is all dry; otherwise its stored fine tiles and the coarse
/// tiles of kinds 2, 3, and 4 the samples read. The map cannot tell a
/// stored fine tile with sea from one without, so a key that may have
/// water lists the coarse tiles. The caller checks the frame.
pub fn sources(grids: &Grids, states: &StateMap, key: &SurfaceKey) -> Vec<u64> {
    let r = region(grids, states, key);
    if !r.wet {
        return Vec::new();
    }
    let (la0, la1, lo0, lo1) = bounds(key);
    let (own, par) = Levels::of(grids, key);
    let mut ids = r.fine;
    let c = &grids.coarse;
    for (kind, level) in [
        (&SEA_SURFACE, own.sea),
        (&SEA_SURFACE, par.sea),
        (&WATER_OPTICS, own.optics),
        (&TIDES, own.tides),
        (&TIDES, par.tides),
    ] {
        ids.extend(tiles_for_region(c, kind, level, la0, la1, lo0, lo1));
    }
    ids.sort_unstable();
    ids.dedup();
    ids
}

/// For every cell of a `side x side` grid (row major), the index of the
/// nearest cell where `mask` is true, by squared grid distance, ties to
/// the lower row then the lower column; `None` when no cell is.
pub fn nearest(side: usize, mask: &[bool]) -> Option<Vec<usize>> {
    if !mask.iter().any(|&m| m) {
        return None;
    }
    // Per row, the nearest marked column to each column (ties lower).
    let mut row_best: Vec<Option<usize>> = vec![None; side * side];
    for r in 0..side {
        let row = &mask[r * side..(r + 1) * side];
        let mut left: Option<usize> = None;
        let mut lefts = vec![None; side];
        for c in 0..side {
            if row[c] {
                left = Some(c);
            }
            lefts[c] = left;
        }
        let mut right: Option<usize> = None;
        for c in (0..side).rev() {
            if row[c] {
                right = Some(c);
            }
            row_best[r * side + c] = match (lefts[c], right) {
                (Some(l), Some(rt)) => Some(if c - l <= rt - c { l } else { rt }),
                (l, rt) => l.or(rt),
            };
        }
    }
    let mut out = vec![0usize; side * side];
    for r0 in 0..side {
        for c0 in 0..side {
            let mut best = (usize::MAX, 0usize);
            for r in 0..side {
                if let Some(c) = row_best[r * side + c0] {
                    let (dr, dc) = (r.abs_diff(r0), c.abs_diff(c0));
                    let d = dr * dr + dc * dc;
                    if d < best.0 {
                        best = (d, r * side + c);
                    }
                }
            }
            out[r0 * side + c0] = best.1;
        }
    }
    Some(out)
}

/// The fine samples and places of a square grid of vertices.
struct Samples {
    side: usize,
    places: Vec<(f64, f64)>,
    fine: Vec<FineSample>,
    presence: Vec<u8>,
}

impl Samples {
    /// Vertices `(first + step a, first + step b)`, `a, b` in `0..side`.
    fn new(
        src: &Sources,
        key: &SurfaceKey,
        side: usize,
        first: i64,
        step: i64,
        level: u8,
    ) -> Result<Samples, TileError> {
        let mut places = Vec::with_capacity(side * side);
        let mut samples = Vec::with_capacity(side * side);
        for b in 0..side as i64 {
            for a in 0..side as i64 {
                let (lat, lon) = lat_lon(key, first + step * a, first + step * b);
                places.push((lat, lon));
                samples.push(fine::sample(level, lat, lon, &src.fine, src.states)?);
            }
        }
        let presence = samples.iter().map(|s| byte(s.fraction)).collect();
        Ok(Samples {
            side,
            places,
            fine: samples,
            presence,
        })
    }

    fn wet(&self, k: usize) -> bool {
        self.presence[k] > 0
    }

    fn ocean(&self, k: usize) -> bool {
        self.wet(k) && self.fine[k].class == class::OCEAN
    }

    /// The top at every vertex: wet ones from their own class, dry ones
    /// from the nearest wet one (0 when none is wet).
    fn tops(
        &self,
        src: &Sources,
        sea_level: u8,
    ) -> Result<(Vec<f32>, Option<Vec<usize>>), TileError> {
        let n = self.side * self.side;
        let mask: Vec<bool> = (0..n).map(|k| self.wet(k)).collect();
        let Some(near) = nearest(self.side, &mask) else {
            return Ok((vec![0.0; n], None));
        };
        let mut own = vec![0.0f64; n];
        for k in 0..n {
            if !mask[k] {
                continue;
            }
            own[k] = if self.ocean(k) {
                let (lat, lon) = self.places[k];
                bilinear(
                    &src.grids.coarse,
                    &SEA_SURFACE,
                    sea_level,
                    lat,
                    lon,
                    0,
                    &src.coarse,
                )?
            } else {
                self.fine[k].surface
            };
        }
        Ok((near.iter().map(|&s| own[s] as f32).collect(), Some(near)))
    }
}

/// The stored terms `(a, b)` of every rhythm at latitude `lat` and
/// longitude `lon` (radians), from coarse kind 3 on `level`.
pub fn tide_terms(
    grids: &Grids,
    coarse: &BTreeMap<u64, Tile>,
    level: u8,
    lat: f64,
    lon: f64,
) -> Result<[(f64, f64); RHYTHMS], TileError> {
    let eq = tide::equilibria();
    let mut out = [(0.0, 0.0); RHYTHMS];
    for (r, k) in TABLE.iter().enumerate() {
        let i = k.channel_index();
        let re = bilinear(
            &grids.coarse,
            &TIDES,
            level,
            lat,
            lon,
            tide_channel(i, false),
            coarse,
        )?;
        let qu = bilinear(
            &grids.coarse,
            &TIDES,
            level,
            lat,
            lon,
            tide_channel(i, true),
            coarse,
        )?;
        out[r] = tide::terms(re, qu, eq[r]);
    }
    Ok(out)
}

/// The rhythm terms at the stored vertices `(step p, step q)` of a grid
/// of samples whose vertex `(0, 0)` is sample `(offset, offset)` and whose
/// stored vertices are every `stride`-th sample.
fn rhythm_terms(
    src: &Sources,
    s: &Samples,
    side: usize,
    offset: usize,
    stride: usize,
    level: u8,
) -> Result<Vec<RhythmTerms>, TileError> {
    let at = |p: usize, q: usize| (offset + stride * q) * s.side + offset + stride * p;
    let mask: Vec<bool> = (0..side * side)
        .map(|k| s.ocean(at(k % side, k / side)))
        .collect();
    let near = nearest(side, &mask).unwrap_or_else(|| (0..side * side).collect());
    let mut cache: BTreeMap<usize, [(f64, f64); RHYTHMS]> = BTreeMap::new();
    let mut out: Vec<RhythmTerms> = (0..RHYTHMS)
        .map(|_| RhythmTerms {
            cos: Vec::with_capacity(side * side),
            sin: Vec::with_capacity(side * side),
        })
        .collect();
    for &from in &near {
        if let std::collections::btree_map::Entry::Vacant(e) = cache.entry(from) {
            let (lat, lon) = s.places[at(from % side, from / side)];
            e.insert(tide_terms(&src.grids, &src.coarse, level, lat, lon)?);
        }
        let t = &cache[&from];
        for (r, o) in out.iter_mut().enumerate() {
            o.cos.push(t[r].0 as f32);
            o.sin.push(t[r].1 as f32);
        }
    }
    Ok(out)
}

/// The sheet tile of `key` from `src`, or `None` when no vertex of the top
/// grid (border ring included) has water. The caller checks the frame.
pub fn tile(key: &SurfaceKey, src: &Sources) -> Result<Option<SheetTile>, TileError> {
    let (own, par) = Levels::of(&src.grids, key);
    let s = Samples::new(src, key, TOP_SIDE, -1, 1, own.fine)?;
    if s.presence.iter().all(|&p| p == 0) {
        return Ok(None);
    }
    let (top, near) = s.tops(src, own.sea)?;
    let near = near.expect("a wet vertex");
    let p = Samples::new(src, key, PARENT_TOP_SIDE, -2, 2, par.fine)?;
    let (parent_top, _) = p.tops(src, par.sea)?;

    // Material at the 65 x 65 vertices, from the nearest wet vertex.
    let codes = ClarityCodes::new();
    let fresh = (
        optics::FRESH_ALBEDO.map(byte),
        optics::FRESH_EXTINCTION.map(|k| codes.code(k)),
    );
    let mut cache: BTreeMap<usize, ([u8; 3], [u8; 3])> = BTreeMap::new();
    let (mut albedo, mut clarity, mut presence) = (Vec::new(), Vec::new(), Vec::new());
    let (mut wet, mut ocean) = (0usize, 0usize);
    for j in 0..TILE_VERTICES {
        for i in 0..TILE_VERTICES {
            let k = (j + 1) * TOP_SIDE + i + 1;
            presence.push(s.presence[k]);
            if s.wet(k) {
                wet += 1;
                ocean += usize::from(s.ocean(k));
            }
            let from = near[k];
            let m = if s.ocean(from) {
                if let Some(m) = cache.get(&from) {
                    *m
                } else {
                    let (lat, lon) = s.places[from];
                    let g = |ch| {
                        bilinear(
                            &src.grids.coarse,
                            &WATER_OPTICS,
                            own.optics,
                            lat,
                            lon,
                            ch,
                            &src.coarse,
                        )
                    };
                    let kd = g(channel::KD490)?;
                    let rrs = [
                        g(channel::RRS0)?,
                        g(channel::RRS0 + 1)?,
                        g(channel::RRS0 + 2)?,
                    ];
                    let m = (
                        optics::ocean_albedo(rrs).map(byte),
                        optics::ocean_extinction(kd).map(|k| codes.code(k)),
                    );
                    cache.insert(from, m);
                    m
                }
            } else {
                fresh
            };
            albedo.push(m.0);
            clarity.push(m.1);
        }
    }
    let mut parent_presence = Vec::with_capacity(PARENT_VERTICES * PARENT_VERTICES);
    for m in 0..PARENT_VERTICES {
        for k in 0..PARENT_VERTICES {
            parent_presence.push(p.presence[(m + 1) * PARENT_TOP_SIDE + k + 1]);
        }
    }
    let sea = 2 * ocean > wet;
    let has_ocean = (0..TOP_SIDE * TOP_SIDE).any(|k| s.ocean(k));
    let (rates, terms, parent_terms) = if has_ocean {
        (
            tide::rates(),
            rhythm_terms(src, &s, RHYTHM_SIDE, 1, RHYTHM_STEP, own.tides)?,
            rhythm_terms(
                src,
                &p,
                PARENT_RHYTHM_SIDE,
                1,
                PARENT_RHYTHM_STEP / 2,
                par.tides,
            )?,
        )
    } else {
        (Vec::new(), Vec::new(), Vec::new())
    };
    let n = TILE_VERTICES * TILE_VERTICES;
    Ok(Some(SheetTile {
        key: *key,
        state: State::Fluid,
        density: if sea {
            optics::SEA_DENSITY
        } else {
            optics::FRESH_DENSITY
        },
        refractive_index: if sea {
            optics::SEA_REFRACTIVE_INDEX
        } else {
            optics::FRESH_REFRACTIVE_INDEX
        },
        rhythm_rates: rates,
        top,
        parent_top,
        presence,
        parent_presence,
        albedo,
        clarity,
        roughness: vec![byte(optics::ROUGHNESS); n],
        temperature: vec![optics::TEMPERATURE; n],
        rhythm_terms: terms,
        parent_rhythm_terms: parent_terms,
    }))
}

/// The sheet tile bytes of `key`: [`tile`] encoded with zstd, or the empty
/// sheet tile.
pub fn encode(key: &SurfaceKey, src: &Sources<'_>) -> Result<Vec<u8>, TileError> {
    Ok(match tile(key, src)? {
        Some(t) => sheet::encode(&t, Compression::Zstd),
        None => sheet::encode_empty(key),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn nearest_breaks_ties_low() {
        // 3 x 3, marks at (0, 1) and (1, 0): the center is at distance 1
        // from both; the lower row wins.
        let mut m = vec![false; 9];
        m[1] = true;
        m[3] = true;
        let n = nearest(3, &m).unwrap();
        assert_eq!(n[4], 1);
        assert_eq!(n[0], 1);
        assert_eq!(n[8], 1);
        // Within a row, the lower column.
        let mut m = vec![false; 9];
        m[3] = true;
        m[5] = true;
        assert_eq!(nearest(3, &m).unwrap()[4], 3);
        assert!(nearest(3, &[false; 9]).is_none());
    }

    #[test]
    fn real_grids_match() {
        let g = Grids::of_states(&StateMap::uniform(&Grid::FINE, TileState::Dry)).unwrap();
        assert_eq!(g, Grids::REAL);
    }
}
