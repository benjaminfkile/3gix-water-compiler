//! Fine tiles: where water is on land and how high it stands.
//!
//! The fine tiles of `plan.md` (source tiles) and of the W2a brief items 1
//! to 3, on the terrain compiler's GLO-30 grid ([`Grid::FINE`]): 0.9375
//! arcseconds (15/16), 691200 rows by 1382400 columns, cell centered,
//! tiles of [`FINE_TILE_SIZE`] by [`FINE_TILE_SIZE`] samples, levels 0 to
//! 10, with the tile rows, columns, wrap, and pole rules of
//! [`crate::grid`]. A fine tile and a terrain compiler elevation tile with
//! the same level, row, and column cover the same samples.
//!
//! # Bytes
//!
//! One zstd frame at [`ZSTD_LEVEL`] of:
//!
//! | Offset | Size | Field |
//! |---|---|---|
//! | 0 | 4 | magic `3GWF` |
//! | 4 | 2 | version, `u16` LE, 2 |
//! | 6 | 1 | level |
//! | 7 | 1 | reserved, 0 |
//! | 8 | 4 | tile row, `u32` LE |
//! | 12 | 4 | tile column, `u32` LE |
//! | 16 | | four planar channels of 960 x 960 values, north row first, west column first, LE |
//!
//! | Channel | Type | Meaning |
//! |---|---|---|
//! | class | `u8` | the kind of water or ice that most of the sample's wet part is ([`class`]) |
//! | fraction | `u8` | `value / 255`: the share of the sample that is water or ice |
//! | surface | `i32` | height of the top of the water or ice above the WGS84 ellipsoid, millimeters; 0 where fraction is 0 and where class is ocean |
//! | depth | `u16` | thickness of the water or ice, steps of 0.1 m ([`DEPTH_STEP`]), saturating at 6553.5 m; 0 means not known |
//!
//! Version 2 (W3a brief item 1) differs from version 1 only in the depth
//! step, 0.1 m instead of 0.05 m, so ice up to 6.5 km thick fits. Version
//! 1 is no longer read or written.
//!
//! # Ids and states
//!
//! A fine tile's id is `(1 << 63) | (level << 48) | (row << 24) | col`
//! ([`FineKey::id`]), so fine and coarse ids never collide in one manifest.
//! A fine tile of levels 0 to [`FINE_LEVELS`]` - 1` is stored only when it
//! is neither all dry nor all ocean; levels [`FINE_LEVELS`] and up are
//! stored whole. The state map ([`crate::state`]) says which tiles are
//! stored and what the others hold. A tile in the coarse state
//! ([`TileState::Coarse`]) is not stored: what is there is what level
//! [`FINE_LEVELS`] says, and [`sample`] reads that level there.
//!
//! # Coarser levels
//!
//! Sample `(r, c)` of level `k > 0` is built from its four samples of level
//! `k - 1` ([`crate::grid`], values) by [`coarsen_samples`]: fraction is the
//! rounded mean of the four fractions; surface is the fraction-weighted
//! mean of the four whose class is not ocean (0 when there are none);
//! depth is the fraction-weighted mean of the four whose class is not
//! ocean and whose depth is known (not 0), 0 when there are none, and 1
//! where that mean of known depths rounds to 0, so a known depth never
//! turns into not known; class is the class with the largest summed fraction,
//! ties to the lower number. Where the rounded fraction is 0, class,
//! surface, and depth are 0 too. Integer arithmetic, rounding half away
//! from zero.
//!
//! # Sampling
//!
//! [`sample`] uses only `+`, `-`, `*`, `/`, and `floor`, so it gives the
//! same bits natively and in WebAssembly.

use core::fmt;

use crate::coarse::{decompress_max, TileError, TileKey, MAX_INDEX, ZSTD_LEVEL};
use crate::grid::Grid;
use crate::state::{StateMap, TileState};

/// The four magic bytes of a fine tile: `3GWF` in ASCII.
pub const MAGIC: [u8; 4] = *b"3GWF";

/// The fine tile version this crate reads and writes.
pub const VERSION: u16 = 2;

/// Length of the header in bytes.
pub const HEADER_LEN: usize = 16;

/// Samples along each edge of a fine tile.
pub const FINE_TILE_SIZE: u32 = 960;

/// Samples in one fine tile.
pub const FINE_TILE_SAMPLES: usize = (FINE_TILE_SIZE * FINE_TILE_SIZE) as usize;

/// Bytes of a fine tile before compression: header and four channels.
pub const RAW_LEN: usize = HEADER_LEN + FINE_TILE_SAMPLES * (1 + 1 + 4 + 2);

/// The levels that hold only tiles with water or ice (`0` to
/// `FINE_LEVELS - 1`); every coarser level covers the globe.
pub const FINE_LEVELS: u8 = 4;

/// The bit set in every fine tile id.
pub const FINE_BIT: u64 = 1 << 63;

/// Meters per step of the depth channel.
pub const DEPTH_STEP: f64 = 0.1;

/// Meters per step of the surface channel.
pub const SURFACE_STEP: f64 = 0.001;

/// The values of the class channel.
pub mod class {
    /// No water or ice.
    pub const NONE: u8 = 0;
    /// Ocean: the sea's height comes from coarse kind 2.
    pub const OCEAN: u8 = 1;
    /// Lake.
    pub const LAKE: u8 = 2;
    /// River.
    pub const RIVER: u8 = 3;
    /// Stream.
    pub const STREAM: u8 = 4;
    /// Land ice.
    pub const LAND_ICE: u8 = 5;
    /// Floating ice.
    pub const FLOATING_ICE: u8 = 6;
    /// Classes there are.
    pub const COUNT: usize = 7;
}

/// The fine grid ([`Grid::FINE`]).
pub const GRID: Grid = Grid::FINE;

/// A fine tile's place in the fine pyramid.
#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct FineKey {
    /// The level, 0 finest.
    pub level: u8,
    /// The tile row, from the north.
    pub row: u32,
    /// The tile column, from 180 degrees west.
    pub col: u32,
}

impl FineKey {
    /// The tile id, `(1 << 63) | (level << 48) | (row << 24) | col`.
    pub const fn id(&self) -> u64 {
        FINE_BIT
            | ((self.level as u64) << 48)
            | (((self.row & MAX_INDEX) as u64) << 24)
            | ((self.col & MAX_INDEX) as u64)
    }

    /// The key of a fine tile id, or `None` unless bit 63 is set and bits
    /// 56 to 62 are clear.
    pub const fn from_id(id: u64) -> Option<FineKey> {
        if id >> 56 != 0x80 {
            return None;
        }
        Some(FineKey {
            level: (id >> 48) as u8,
            row: ((id >> 24) as u32) & MAX_INDEX,
            col: (id as u32) & MAX_INDEX,
        })
    }

    /// The key of the coarse grid geometry's key with the same level, row,
    /// and column (the kind is dropped).
    pub const fn from_grid_key(k: TileKey) -> FineKey {
        FineKey {
            level: k.level,
            row: k.row,
            col: k.col,
        }
    }
}

impl fmt::Display for FineKey {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "fine {}/{}/{}", self.level, self.row, self.col)
    }
}

/// One sample's stored values.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq)]
pub struct Stored {
    /// Class ([`class`]).
    pub class: u8,
    /// Fraction, `value / 255`.
    pub fraction: u8,
    /// Surface height, millimeters.
    pub surface: i32,
    /// Depth, steps of [`DEPTH_STEP`].
    pub depth: u16,
}

impl Stored {
    /// Open ocean: class 1, fraction 255.
    pub const OCEAN: Stored = Stored {
        class: class::OCEAN,
        fraction: 255,
        surface: 0,
        depth: 0,
    };
}

/// A decoded fine tile.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct FineTile {
    /// Its place.
    pub key: FineKey,
    /// Class per sample.
    pub class: Vec<u8>,
    /// Fraction per sample.
    pub fraction: Vec<u8>,
    /// Surface per sample, millimeters.
    pub surface: Vec<i32>,
    /// Depth per sample, steps of [`DEPTH_STEP`].
    pub depth: Vec<u16>,
}

impl FineTile {
    /// A tile whose every sample is `s`.
    pub fn filled(key: FineKey, s: Stored) -> FineTile {
        FineTile {
            key,
            class: vec![s.class; FINE_TILE_SAMPLES],
            fraction: vec![s.fraction; FINE_TILE_SAMPLES],
            surface: vec![s.surface; FINE_TILE_SAMPLES],
            depth: vec![s.depth; FINE_TILE_SAMPLES],
        }
    }

    /// A tile from one value per sample, north row first.
    pub fn from_samples(key: FineKey, samples: &[Stored]) -> FineTile {
        assert_eq!(samples.len(), FINE_TILE_SAMPLES, "a fine tile's samples");
        FineTile {
            key,
            class: samples.iter().map(|s| s.class).collect(),
            fraction: samples.iter().map(|s| s.fraction).collect(),
            surface: samples.iter().map(|s| s.surface).collect(),
            depth: samples.iter().map(|s| s.depth).collect(),
        }
    }

    /// The tile id.
    pub fn id(&self) -> u64 {
        self.key.id()
    }

    /// Sample `i` (`row * 960 + col`).
    pub fn get(&self, i: usize) -> Stored {
        Stored {
            class: self.class[i],
            fraction: self.fraction[i],
            surface: self.surface[i],
            depth: self.depth[i],
        }
    }

    /// Whether some sample has a fraction above 0.
    pub fn has_water(&self) -> bool {
        self.fraction.iter().any(|&f| f > 0)
    }

    /// The tile's state ([`crate::state`]): [`TileState::Dry`] when every
    /// sample is `Stored::default()`, [`TileState::Ocean`] when every sample
    /// is [`Stored::OCEAN`], else [`TileState::Stored`].
    pub fn state(&self) -> TileState {
        let all = |s: Stored| {
            self.class.iter().all(|&v| v == s.class)
                && self.fraction.iter().all(|&v| v == s.fraction)
                && self.surface.iter().all(|&v| v == s.surface)
                && self.depth.iter().all(|&v| v == s.depth)
        };
        if all(Stored::default()) {
            TileState::Dry
        } else if all(Stored::OCEAN) {
            TileState::Ocean
        } else {
            TileState::Stored
        }
    }

    /// The bytes before compression (module documentation).
    pub fn raw_bytes(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(RAW_LEN);
        out.extend_from_slice(&MAGIC);
        out.extend_from_slice(&VERSION.to_le_bytes());
        out.push(self.key.level);
        out.push(0);
        out.extend_from_slice(&self.key.row.to_le_bytes());
        out.extend_from_slice(&self.key.col.to_le_bytes());
        out.extend_from_slice(&self.class);
        out.extend_from_slice(&self.fraction);
        for v in &self.surface {
            out.extend_from_slice(&v.to_le_bytes());
        }
        for v in &self.depth {
            out.extend_from_slice(&v.to_le_bytes());
        }
        assert_eq!(out.len(), RAW_LEN, "every channel holds one value a sample");
        out
    }

    /// The tile bytes the hub stores: [`FineTile::raw_bytes`] as one zstd
    /// frame at [`ZSTD_LEVEL`].
    pub fn encode(&self) -> Vec<u8> {
        zstd::bulk::compress(&self.raw_bytes(), ZSTD_LEVEL)
            .expect("in-memory zstd compression of a bounded block does not fail")
    }

    /// Decodes tile bytes: exactly one zstd frame, the magic, the version,
    /// a reserved 0, and exactly [`RAW_LEN`] bytes.
    pub fn decode(bytes: &[u8]) -> Result<FineTile, TileError> {
        let raw = decompress_max(bytes, RAW_LEN)?;
        if raw.len() != RAW_LEN {
            return Err(TileError::Compression(format!(
                "zstd frame decompresses to {} bytes, a fine tile is {RAW_LEN}",
                raw.len()
            )));
        }
        let magic: [u8; 4] = raw[0..4].try_into().expect("4 bytes");
        if magic != MAGIC {
            return Err(TileError::BadMagic(magic));
        }
        let version = u16::from_le_bytes([raw[4], raw[5]]);
        if version != VERSION || raw[7] != 0 {
            return Err(TileError::BadVersion(version));
        }
        let key = FineKey {
            level: raw[6],
            row: u32::from_le_bytes(raw[8..12].try_into().expect("4 bytes")),
            col: u32::from_le_bytes(raw[12..16].try_into().expect("4 bytes")),
        };
        let n = FINE_TILE_SAMPLES;
        let mut at = HEADER_LEN;
        let class = raw[at..at + n].to_vec();
        at += n;
        let fraction = raw[at..at + n].to_vec();
        at += n;
        let surface = raw[at..at + 4 * n]
            .as_chunks::<4>()
            .0
            .iter()
            .map(|b| i32::from_le_bytes(*b))
            .collect();
        at += 4 * n;
        let depth = raw[at..at + 2 * n]
            .as_chunks::<2>()
            .0
            .iter()
            .map(|b| u16::from_le_bytes(*b))
            .collect();
        Ok(FineTile {
            key,
            class,
            fraction,
            surface,
            depth,
        })
    }

    /// Decodes tile bytes and checks the header names the tile with `id`.
    pub fn decode_id(id: u64, bytes: &[u8]) -> Result<FineTile, TileError> {
        let t = FineTile::decode(bytes)?;
        if t.id() != id {
            return Err(TileError::Missing(id));
        }
        Ok(t)
    }
}

/// `num / den` rounded half away from zero; `den > 0`.
fn div_round(num: i64, den: i64) -> i64 {
    if num >= 0 {
        (2 * num + den) / (2 * den)
    } else {
        -((-2 * num + den) / (2 * den))
    }
}

/// One coarser sample from its four finer samples (module documentation,
/// coarser levels).
pub fn coarsen_samples(four: [Stored; 4]) -> Stored {
    let fsum: u32 = four.iter().map(|s| u32::from(s.fraction)).sum();
    let fraction = ((fsum + 2) / 4) as u8;
    if fraction == 0 {
        return Stored::default();
    }
    let mut by_class = [0u32; class::COUNT];
    let (mut den, mut surf, mut dden, mut depth) = (0i64, 0i64, 0i64, 0i64);
    for s in &four {
        if (s.class as usize) < class::COUNT {
            by_class[s.class as usize] += u32::from(s.fraction);
        }
        if s.class != class::OCEAN {
            let w = i64::from(s.fraction);
            den += w;
            surf += w * i64::from(s.surface);
            if s.depth != 0 {
                dden += w;
                depth += w * i64::from(s.depth);
            }
        }
    }
    let mut best = 0usize;
    for (k, &v) in by_class.iter().enumerate() {
        if v > by_class[best] {
            best = k;
        }
    }
    let surface = if den == 0 {
        0
    } else {
        div_round(surf, den) as i32
    };
    // Depth 0 is not known: a mean of known depths is at least 1.
    let depth = if dden == 0 {
        0
    } else {
        div_round(depth, dden).max(1) as u16
    };
    Stored {
        class: best as u8,
        fraction,
        surface,
        depth,
    }
}

/// Tile `key` (level 1 or above) from its four children of the level
/// below, `children[2 i + j]` being child `(2 row + i, 2 col + j)`, all
/// inside the globe (no wrap or clamp applies: every level below the top
/// has whole tiles around the globe and rows of whole tiles below level 5).
pub fn coarsen_tile(key: FineKey, children: [&FineTile; 4]) -> FineTile {
    let n = FINE_TILE_SIZE as usize;
    let half = n / 2;
    let mut out = Vec::with_capacity(FINE_TILE_SAMPLES);
    for i in 0..n {
        for j in 0..n {
            let child = children[(i / half) * 2 + j / half];
            let (ci, cj) = (2 * (i % half), 2 * (j % half));
            out.push(coarsen_samples([
                child.get(ci * n + cj),
                child.get(ci * n + cj + 1),
                child.get((ci + 1) * n + cj),
                child.get((ci + 1) * n + cj + 1),
            ]));
        }
    }
    FineTile::from_samples(key, &out)
}

/// Where a sampler gets fine tiles from.
pub trait FineSource {
    /// The tile with this id, or `None` if the caller did not supply it.
    fn fine(&self, id: u64) -> Option<&FineTile>;
}

impl FineSource for std::collections::BTreeMap<u64, FineTile> {
    fn fine(&self, id: u64) -> Option<&FineTile> {
        self.get(&id)
    }
}

impl FineSource for [FineTile] {
    fn fine(&self, id: u64) -> Option<&FineTile> {
        self.iter().find(|t| t.id() == id)
    }
}

/// Water at one point, in SI units.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct FineSample {
    /// The share of the point that is water or ice, 0 to 1.
    pub fraction: f64,
    /// Class ([`class`]).
    pub class: u8,
    /// Height of the top above the ellipsoid, meters (0 for ocean and dry).
    pub surface: f64,
    /// Thickness, meters (0 when not known).
    pub depth: f64,
}

/// The value every sample of a tile in state `s` has, or `None` for a
/// stored tile and for a coarse one (whose values are those of level
/// [`FINE_LEVELS`]).
pub fn uniform_sample(s: TileState) -> Option<Stored> {
    match s {
        TileState::Dry => Some(Stored::default()),
        TileState::Ocean => Some(Stored::OCEAN),
        TileState::Stored | TileState::Coarse => None,
    }
}

/// The stored sample at lattice index `(r, c)` of `level` of the state
/// map's grid, after wrapping and clamping: the uniform value in an all dry
/// or all ocean tile, the supplied tile's sample in a stored one, an error
/// where a stored tile was not supplied. In a coarse tile it is the sample
/// of level [`FINE_LEVELS`] that holds the lattice sample (the level
/// [`FINE_LEVELS`] tile must be supplied).
pub fn stored_at<S: FineSource + ?Sized>(
    tiles: &S,
    states: &StateMap,
    level: u8,
    r: i64,
    c: i64,
) -> Result<Stored, TileError> {
    let grid = states.grid();
    let (r, c) = (grid.lattice_row(level, r), grid.lattice_col(level, c));
    let (key, index) = grid.locate(0, level, r, c);
    let key = FineKey::from_grid_key(key);
    let state = states.state_of(key);
    if let Some(s) = uniform_sample(state) {
        return Ok(s);
    }
    let (key, index) = if state == TileState::Coarse && level < FINE_LEVELS {
        let d = FINE_LEVELS - level;
        let (k, i) = grid.locate(0, FINE_LEVELS, r >> d, c >> d);
        (FineKey::from_grid_key(k), i)
    } else {
        (key, index)
    };
    match tiles.fine(key.id()) {
        Some(t) => Ok(t.get(index)),
        None => Err(TileError::Missing(key.id())),
    }
}

/// The state of the fine tile of `level` that holds the point at lattice
/// position `(y, x)` (its nearest sample).
fn state_at(states: &StateMap, level: u8, y: f64, x: f64) -> TileState {
    let grid = states.grid();
    let r = grid.lattice_row(level, (y + 0.5).floor() as i64);
    let c = grid.lattice_col(level, (x + 0.5).floor() as i64);
    states.state_of(FineKey::from_grid_key(grid.locate(0, level, r, c).0))
}

/// Water at latitude `lat` and longitude `lon` (radians) on `level`
/// (W2a brief item 3): fraction bilinear over the four nearest sample
/// centers; surface bilinear weighted by fraction over the samples that
/// are not ocean (0 when there are none); depth the same over those of
/// them whose depth is known (0 when none is); class of the nearest of
/// the four with a fraction above 0, else 0. On the grid of `states`
/// (W2a2 brief item 2): a sample in an all dry or all ocean tile reads its
/// uniform value, one in a stored tile reads the tile the caller supplied
/// (an error if it did not). At a place in a coarse tile (the tile of
/// `level` holding the nearest sample; W3a brief item 2) on a level below
/// [`FINE_LEVELS`], the result is that of level [`FINE_LEVELS`] there.
pub fn sample<S: FineSource + ?Sized>(
    level: u8,
    lat: f64,
    lon: f64,
    tiles: &S,
    states: &StateMap,
) -> Result<FineSample, TileError> {
    let p = states.grid().position(level, lat, lon);
    if level < FINE_LEVELS && state_at(states, level, p.y, p.x) == TileState::Coarse {
        return sample(FINE_LEVELS, lat, lon, tiles, states);
    }
    let (fy, fx) = (p.y.floor(), p.x.floor());
    let (ty, tx) = (p.y - fy, p.x - fx);
    let (r0, c0) = (fy as i64, fx as i64);
    let wy = [1.0 - ty, ty];
    let wx = [1.0 - tx, tx];
    let (mut fraction, mut den, mut surf) = (0.0f64, 0.0f64, 0.0f64);
    let (mut dden, mut depth) = (0.0f64, 0.0f64);
    let mut nearest: Option<(f64, u8)> = None;
    for (i, &y) in wy.iter().enumerate() {
        for (j, &x) in wx.iter().enumerate() {
            let s = stored_at(tiles, states, level, r0 + i as i64, c0 + j as i64)?;
            let f = f64::from(s.fraction) / 255.0;
            let w = y * x;
            fraction += w * f;
            if s.class != class::OCEAN {
                let wf = w * f;
                den += wf;
                surf += wf * f64::from(s.surface);
                if s.depth != 0 {
                    dden += wf;
                    depth += wf * f64::from(s.depth);
                }
            }
            if s.fraction > 0 {
                let (dy, dx) = (1.0 - y, 1.0 - x);
                let d = dy * dy + dx * dx;
                if nearest.is_none_or(|(best, _)| d < best) {
                    nearest = Some((d, s.class));
                }
            }
        }
    }
    let surface = if den > 0.0 {
        surf / den * SURFACE_STEP
    } else {
        0.0
    };
    let depth = if dden > 0.0 {
        depth / dden * DEPTH_STEP
    } else {
        0.0
    };
    Ok(FineSample {
        fraction,
        class: nearest.map_or(class::NONE, |(_, c)| c),
        surface,
        depth,
    })
}

/// The sources [`sample`] may read anywhere on `level` in the box from
/// `lat_min` to `lat_max` and `lon_min` to `lon_max` (radians), on the grid
/// of `states`: the ids of the stored fine tiles, ascending and unique. A
/// tile that is all dry or all ocean is read from the map, so it is not
/// listed; the map itself is not a source tile and is not listed either.
/// Where the box meets a coarse tile, the level [`FINE_LEVELS`] tiles of
/// the box are listed instead of it, each once.
pub fn tiles_for_region(
    states: &StateMap,
    level: u8,
    lat_min: f64,
    lat_max: f64,
    lon_min: f64,
    lon_max: f64,
) -> Vec<u64> {
    let grid = states.grid();
    let mut coarse = false;
    let mut ids: Vec<u64> = Vec::new();
    for id in grid.tiles_for_region(0, level, lat_min, lat_max, lon_min, lon_max) {
        let k = FineKey::from_grid_key(TileKey::from_id(id));
        match states.state_of(k) {
            TileState::Stored => ids.push(k.id()),
            TileState::Coarse => coarse = true,
            TileState::Dry | TileState::Ocean => {}
        }
    }
    if coarse && level < FINE_LEVELS {
        ids.extend(
            grid.tiles_for_region(0, FINE_LEVELS, lat_min, lat_max, lon_min, lon_max)
                .into_iter()
                .map(|id| FineKey::from_grid_key(TileKey::from_id(id)).id()),
        );
    }
    ids.sort_unstable();
    ids.dedup();
    ids
}

/// The coarsest fine level whose spacing is no larger than `spacing`
/// (radians), level 0 for anything finer than level 0's.
pub fn level_for(spacing: f64) -> u8 {
    GRID.level_for(0, spacing)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn grid_matches_the_terrain_glo30_grid() {
        // The terrain compiler's Grid::GLO30 (terrain-tiles grid.rs):
        // 691200 x 1382400, tiles of 960, top level 10; a level k tile
        // (row, col) covers lattice rows row * 960 * 2^k .. and the sample
        // (r, c) of level 0 is centered on 90 - (r + 1/2) 180 / 691200
        // degrees, -180 + (c + 1/2) 180 / 691200 degrees.
        assert_eq!(
            (GRID.rows(), GRID.cols(), GRID.tile_size()),
            (691_200, 1_382_400, 960)
        );
        assert_eq!(GRID.top_level(), 10);
        assert_eq!((GRID.tile_rows(0), GRID.tile_cols(0)), (720, 1440));
        assert_eq!((GRID.tile_rows(4), GRID.tile_cols(4)), (45, 90));
        assert_eq!((GRID.tile_rows(10), GRID.tile_cols(10)), (1, 2));
        let s = 180.0 / 691_200.0;
        for level in GRID.levels() {
            let (r, c) = (12_345u32 >> level, 54_321u32 >> level);
            let (lat, lon) = GRID.center(level, r, c);
            let k = f64::from(1u32 << level);
            let want_lat = 90.0 - (f64::from(r) + 0.5) * s * k;
            let want_lon = -180.0 + (f64::from(c) + 0.5) * s * k;
            assert!((lat.to_degrees() - want_lat).abs() < 1e-9);
            assert!((lon.to_degrees() - want_lon).abs() < 1e-9);
            let (key, index) = GRID.locate(0, level, r, c);
            assert_eq!((key.row, key.col), (r / 960, c / 960));
            assert_eq!(index, (r % 960) as usize * 960 + (c % 960) as usize);
        }
        assert_eq!(GRID.data_rows(10), 675);
        assert_eq!(GRID.wrap_cols(10), 1350);
    }

    #[test]
    fn ids() {
        let k = FineKey {
            level: 3,
            row: 7,
            col: 9,
        };
        assert_eq!(k.id(), (1 << 63) | (3 << 48) | (7 << 24) | 9);
        assert_eq!(FineKey::from_id(k.id()), Some(k));
        assert_eq!(FineKey::from_id(k.id() & !FINE_BIT), None);
    }

    #[test]
    fn round_trip() {
        let key = FineKey {
            level: 2,
            row: 5,
            col: 6,
        };
        let samples: Vec<Stored> = (0..FINE_TILE_SAMPLES)
            .map(|i| Stored {
                class: (i % 7) as u8,
                fraction: (i % 256) as u8,
                surface: (i as i32 - 400_000) * 3,
                depth: (i % 65_536) as u16,
            })
            .collect();
        let t = FineTile::from_samples(key, &samples);
        let bytes = t.encode();
        assert_eq!(bytes, t.encode());
        assert_eq!(FineTile::decode_id(key.id(), &bytes).unwrap(), t);
        assert!(FineTile::decode_id(key.id() + 1, &bytes).is_err());
        let mut raw = t.raw_bytes();
        raw[0] = b'X';
        let bad = zstd::bulk::compress(&raw, ZSTD_LEVEL).unwrap();
        assert!(FineTile::decode(&bad).is_err());
    }

    #[test]
    fn coarsen_rules() {
        let s = |class, fraction, surface, depth| Stored {
            class,
            fraction,
            surface,
            depth,
        };
        // Ocean never pulls a lake's height down; ties to the lower class.
        let c = coarsen_samples([
            s(1, 255, 0, 0),
            s(2, 255, 1000, 10),
            s(0, 0, 0, 0),
            s(2, 1, -7000, 0),
        ]);
        assert_eq!(c.fraction, 128);
        assert_eq!(c.class, 2);
        // (255 * 1000 - 7000) / 256 = 968.75
        assert_eq!(c.surface, 969);
        assert_eq!(c.depth, 10);
        let t = coarsen_samples([s(3, 10, 5, 0), s(2, 10, 5, 0), s(0, 0, 0, 0), s(0, 0, 0, 0)]);
        assert_eq!((t.class, t.fraction, t.surface), (2, 5, 5));
        let n = coarsen_samples([s(2, 1, -1, 0), s(2, 1, -2, 0), s(0, 0, 0, 0), s(0, 0, 0, 0)]);
        assert_eq!(n.surface, -2);
        // A rounded fraction of 0 is dry: class, surface, and depth 0.
        let d = coarsen_samples([s(2, 1, 900, 3), s(0, 0, 0, 0), s(0, 0, 0, 0), s(0, 0, 0, 0)]);
        assert_eq!(d, Stored::default());
        let z = coarsen_samples([Stored::default(); 4]);
        assert_eq!(z, Stored::default());
        // A known depth beside unknown ones keeps its value.
        let k = coarsen_samples([
            s(2, 255, 5, 40),
            s(2, 255, 5, 0),
            s(3, 100, 5, 0),
            s(0, 0, 0, 0),
        ]);
        assert_eq!(k.depth, 40);
        // (255 * 30 + 100 * 10) / 355 = 24.37
        let m = coarsen_samples([
            s(2, 255, 5, 30),
            s(3, 100, 5, 10),
            s(2, 255, 5, 0),
            s(1, 255, 0, 900),
        ]);
        assert_eq!(m.depth, 24);
        // All unknown: 0.
        let u = coarsen_samples([
            s(2, 255, 5, 0),
            s(3, 255, 5, 0),
            s(0, 0, 0, 0),
            s(0, 0, 0, 0),
        ]);
        assert_eq!(u.depth, 0);
        // The least known depth stays known.
        let one = coarsen_samples([
            s(2, 255, 5, 1),
            s(2, 255, 5, 0),
            s(0, 0, 0, 0),
            s(0, 0, 0, 0),
        ]);
        assert_eq!(one.depth, 1);
    }

    /// A level 0 tile at (300, 700): columns below 400 lake at 312.5 m,
    /// 400 to 599 land, 600 and up ocean. The state map has it stored, the
    /// tile west of it all dry, the tile east of it all ocean, and the rest
    /// all dry.
    fn shore() -> (std::collections::BTreeMap<u64, FineTile>, StateMap, FineKey) {
        let key = FineKey {
            level: 0,
            row: 300,
            col: 700,
        };
        let samples: Vec<Stored> = (0..FINE_TILE_SAMPLES)
            .map(|i| match i % 960 {
                c if c < 400 => Stored {
                    class: class::LAKE,
                    fraction: 255,
                    surface: 312_500,
                    depth: 40,
                },
                c if c < 600 => Stored::default(),
                _ => Stored::OCEAN,
            })
            .collect();
        let t = FineTile::from_samples(key, &samples);
        let (rows, cols) = (GRID.tile_rows(0), GRID.tile_cols(0));
        let mut states = vec![TileState::Dry; rows as usize * cols as usize];
        states[300 * cols as usize + 700] = TileState::Stored;
        states[300 * cols as usize + 701] = TileState::Ocean;
        let m = StateMap::new(rows, cols, states).unwrap();
        (std::collections::BTreeMap::from([(t.id(), t)]), m, key)
    }

    fn at(r: f64, c: f64) -> (f64, f64) {
        // Lattice coordinates of level 0 to radians.
        let s = GRID.spacing(0);
        (
            core::f64::consts::FRAC_PI_2 - (r + 0.5) * s,
            -core::f64::consts::PI + (c + 0.5) * s,
        )
    }

    #[test]
    fn lake_shore_keeps_the_lake_height() {
        let (tiles, p, _) = shore();
        let r = 300.0 * 960.0 + 100.0;
        let c0 = 700.0 * 960.0;
        // From inside the lake up to the last wet sample: the height stays.
        for k in 0..=10 {
            let (lat, lon) = at(r + 0.3, c0 + 398.0 + 0.1 * f64::from(k));
            let s = sample(0, lat, lon, &tiles, &p).unwrap();
            assert!((s.surface - 312.5).abs() < 1e-9, "{k}: {s:?}");
            assert!((s.depth - 4.0).abs() < 1e-9);
            assert_eq!(s.class, class::LAKE);
        }
        // Halfway between the last wet and the first dry sample.
        let (lat, lon) = at(r, c0 + 399.5);
        let s = sample(0, lat, lon, &tiles, &p).unwrap();
        assert!((s.fraction - 0.5).abs() < 1e-12);
        assert!((s.surface - 312.5).abs() < 1e-9);
        // On dry land.
        let (lat, lon) = at(r, c0 + 500.0);
        let s = sample(0, lat, lon, &tiles, &p).unwrap();
        assert_eq!((s.fraction, s.class, s.surface), (0.0, class::NONE, 0.0));
        // At the coast the class is the ocean's and the surface stays 0.
        let (lat, lon) = at(r, c0 + 599.75);
        let s = sample(0, lat, lon, &tiles, &p).unwrap();
        assert_eq!(s.class, class::OCEAN);
        assert!((s.fraction - 0.75).abs() < 1e-12);
        assert_eq!(s.surface, 0.0);
    }

    #[test]
    fn edges_with_uniform_tiles() {
        let (tiles, m, _) = shore();
        let r = 300.0 * 960.0 + 100.0;
        // Between the stored tile's last ocean sample and the all ocean
        // tile's first: all ocean, the surface 0.
        let (lat, lon) = at(r, 701.0 * 960.0 - 0.5);
        let s = sample(0, lat, lon, &tiles, &m).unwrap();
        assert_eq!((s.fraction, s.class, s.surface), (1.0, class::OCEAN, 0.0));
        // Inside the all ocean tile.
        let (lat, lon) = at(r, 701.0 * 960.0 + 3.25);
        let s = sample(0, lat, lon, &tiles, &m).unwrap();
        assert_eq!((s.fraction, s.class, s.surface), (1.0, class::OCEAN, 0.0));
        // Between the all dry tile's last sample and the stored tile's
        // first, a lake sample: half wet, the lake's height kept.
        let (lat, lon) = at(r, 700.0 * 960.0 - 0.5);
        let s = sample(0, lat, lon, &tiles, &m).unwrap();
        assert!((s.fraction - 0.5).abs() < 1e-9, "{s:?}");
        assert_eq!(s.class, class::LAKE);
        assert!((s.surface - 312.5).abs() < 1e-9);
        assert!((s.depth - 4.0).abs() < 1e-9);
        // A quarter of the way: a quarter wet.
        let (lat, lon) = at(r, 700.0 * 960.0 - 0.75);
        let s = sample(0, lat, lon, &tiles, &m).unwrap();
        assert!((s.fraction - 0.25).abs() < 1e-9);
        assert!((s.surface - 312.5).abs() < 1e-9);
    }

    #[test]
    fn missing_tiles_follow_the_state_map() {
        let (tiles, m, key) = shore();
        // An all dry tile reads as no water without being supplied.
        let (lat, lon) = at(10.0 * 960.0, 10.0 * 960.0);
        let s = sample(0, lat, lon, &tiles, &m).unwrap();
        assert_eq!(s.fraction, 0.0);
        // A stored tile the caller did not supply is an error.
        let empty = std::collections::BTreeMap::new();
        let (lat, lon) = at(300.0 * 960.0 + 5.0, 700.0 * 960.0 + 5.0);
        assert_eq!(
            sample(0, lat, lon, &empty, &m),
            Err(TileError::Missing(key.id()))
        );
        // Levels 4 and up are always stored.
        assert!(sample(4, lat, lon, &empty, &m).is_err());
        // Region listing names only stored tiles.
        let d = 1e-6;
        let ids = tiles_for_region(&m, 0, lat - d, lat + d, lon - d, lon + d);
        assert_eq!(ids, vec![key.id()]);
        let (lat, lon) = at(300.0 * 960.0 + 5.0, 701.0 * 960.0 + 5.0);
        let ids = tiles_for_region(&m, 0, lat - d, lat + d, lon - d, lon + d);
        assert!(ids.is_empty());
        let ids = tiles_for_region(&m, 1, lat - d, lat + d, lon - d, lon + d);
        assert_eq!(ids.len(), 1);
        assert_eq!(level_for(GRID.spacing(3) * 1.5), 3);
    }

    #[test]
    fn tile_states() {
        let key = FineKey {
            level: 0,
            row: 1,
            col: 2,
        };
        assert_eq!(
            FineTile::filled(key, Stored::default()).state(),
            TileState::Dry
        );
        assert_eq!(
            FineTile::filled(key, Stored::OCEAN).state(),
            TileState::Ocean
        );
        let mut t = FineTile::filled(key, Stored::OCEAN);
        t.depth[7] = 1;
        assert_eq!(t.state(), TileState::Stored);
    }

    #[test]
    fn depth_holds_ice_and_weighs_only_known_depths() {
        // 4800 m round trips in version 2 (version 1 saturated at 3276 m).
        let key = FineKey {
            level: 0,
            row: 300,
            col: 700,
        };
        let d = (4800.0 / DEPTH_STEP).round() as u16;
        assert_eq!(d, 48_000);
        let t = FineTile::filled(
            key,
            Stored {
                class: class::LAND_ICE,
                fraction: 255,
                surface: 2_000_000,
                depth: d,
            },
        );
        let back = FineTile::decode(&t.encode()).unwrap();
        assert!((f64::from(back.depth[5]) * DEPTH_STEP - 4800.0).abs() < 1e-9);
        let mut raw = t.raw_bytes();
        raw[4] = 1;
        let old = zstd::bulk::compress(&raw, ZSTD_LEVEL).unwrap();
        assert_eq!(FineTile::decode(&old), Err(TileError::BadVersion(1)));
        // Halfway between a known depth of 4 m and an unknown one: 4 m,
        // not 2 m.
        let (mut tiles, m, _) = shore();
        let lake = tiles.get_mut(&key.id()).unwrap();
        for i in 0..960 {
            lake.depth[i * 960 + 101] = 0;
        }
        let r = 300.0 * 960.0 + 100.0;
        let (lat, lon) = at(r, 700.0 * 960.0 + 100.5);
        let s = sample(0, lat, lon, &tiles, &m).unwrap();
        assert!((s.depth - 4.0).abs() < 1e-9, "{s:?}");
        let (lat, lon) = at(r, 700.0 * 960.0 + 101.0);
        let s = sample(0, lat, lon, &tiles, &m).unwrap();
        assert_eq!(s.depth, 0.0);
    }

    /// The shore of [`shore`] beside a coarse place: every level 0 tile of
    /// the level 4 tile (19, 44) (level 0 rows 304 to 319, columns 704 to
    /// 719) is coarse, and that level 4 tile is supplied: land ice whose
    /// top rises eastward, 4800 m thick.
    fn shore_and_ice() -> (std::collections::BTreeMap<u64, FineTile>, StateMap, FineKey) {
        let (mut tiles, _, _) = shore();
        let (rows, cols) = (GRID.tile_rows(0), GRID.tile_cols(0));
        let mut states = vec![TileState::Dry; rows as usize * cols as usize];
        states[300 * cols as usize + 700] = TileState::Stored;
        states[300 * cols as usize + 701] = TileState::Ocean;
        for r in 304..320 {
            for c in 704..720 {
                states[r * cols as usize + c] = TileState::Coarse;
            }
        }
        let m = StateMap::new(rows, cols, states).unwrap();
        let ice = FineKey {
            level: 4,
            row: 19,
            col: 44,
        };
        let samples: Vec<Stored> = (0..FINE_TILE_SAMPLES)
            .map(|i| Stored {
                class: class::LAND_ICE,
                fraction: 255,
                surface: 1_000_000 + 7 * (i % 960) as i32 + 3 * (i / 960) as i32,
                depth: 48_000 - (i % 960) as u16,
            })
            .collect();
        let t = FineTile::from_samples(ice, &samples);
        tiles.insert(t.id(), t);
        (tiles, m, ice)
    }

    #[test]
    fn coarse_places_read_level_4() {
        let (tiles, m, ice) = shore_and_ice();
        assert_eq!(m.state(0, 310, 710), TileState::Coarse);
        assert_eq!(m.state(3, 38, 88), TileState::Coarse);
        for (r, c) in [(310.3, 710.2), (305.0, 705.9), (318.7, 717.25)] {
            let (lat, lon) = at(r * 960.0, c * 960.0);
            let want = sample(4, lat, lon, &tiles, &m).unwrap();
            assert_eq!(want.class, class::LAND_ICE);
            assert!(want.depth > 4700.0);
            for level in 0..4 {
                assert_eq!(sample(level, lat, lon, &tiles, &m).unwrap(), want);
            }
            // Without the level 4 tile: an error.
            let mut without = tiles.clone();
            without.remove(&ice.id());
            assert_eq!(
                sample(0, lat, lon, &without, &m),
                Err(TileError::Missing(ice.id()))
            );
        }
        // A stored place is read as before.
        let (lat, lon) = at(300.0 * 960.0 + 100.0, 700.0 * 960.0 + 50.0);
        assert_eq!(sample(0, lat, lon, &tiles, &m).unwrap().class, class::LAKE);
    }

    #[test]
    fn region_lists_level_4_for_coarse_places() {
        let (_, m, ice) = shore_and_ice();
        let d = 1e-6;
        // Inside the coarse place: only the level 4 tile, on every level
        // below 4.
        let (lat, lon) = at(310.0 * 960.0, 710.0 * 960.0);
        for level in 0..4 {
            let ids = tiles_for_region(&m, level, lat - d, lat + d, lon - d, lon + d);
            assert_eq!(ids, vec![ice.id()], "{level}");
        }
        // Over the stored tile and the coarse place: both, each once,
        // ascending.
        let (la0, lo0) = at(300.0 * 960.0 + 5.0, 700.0 * 960.0 + 5.0);
        let (la1, lo1) = at(306.0 * 960.0, 706.0 * 960.0);
        let ids = tiles_for_region(&m, 0, la1, la0, lo0, lo1);
        assert!(ids.contains(&ice.id()));
        assert!(ids.contains(
            &FineKey {
                level: 0,
                row: 300,
                col: 700
            }
            .id()
        ));
        assert!(ids.windows(2).all(|w| w[0] < w[1]));
        assert!(ids
            .iter()
            .all(|&id| m.state_of(FineKey::from_id(id).unwrap()) == TileState::Stored));
        // Over neither: nothing.
        let (lat, lon) = at(200.0 * 960.0, 200.0 * 960.0);
        assert!(tiles_for_region(&m, 0, lat - d, lat + d, lon - d, lon + d).is_empty());
    }
}
