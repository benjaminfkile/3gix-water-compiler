//! Sheet tiles of the frame for layer `ice` (W7 brief item 2,
//! `matter-format.md` section 13, `plan.md` layers and rhythms).
//!
//! The vertices, their places, the fine samples, the nearest fill of the
//! top where there is no ice, the parent values, the border ring, and the
//! stored rhythm vertices are the water module's
//! ([`water_module::sheet`]); only what is present and its values differ.
//!
//! - Land ice and floating ice (fine class 5 or 6): presence
//!   `round(255 f)` as the water module's, top the sample's `surface`.
//!   Floating ice carries the tide's terms at the vertex, unchanged (the
//!   shelf rises and falls with the sea under it); land ice no terms.
//! - Sea ice (fine class ocean where coarse kind 5 is valid and the fitted
//!   amount `g` is positive at some time of the year, [`SeaIce::peak`]):
//!   presence `round(255 f)`, top the mean sea surface (coarse kind 2)
//!   plus [`FREEBOARD`] times the mean amount. Rhythms: the tide's terms
//!   plus [`FREEBOARD`] times the yearly and half yearly terms of `g` on
//!   the rhythms `SA` and `SSA`, whose rates are the ones the sea ice terms
//!   were fitted with (`water_tiles::coarse::sea_ice`). Where `g` is below
//!   0 the top falls below the water's top and the sheet has no matter
//!   there (`matter-format.md` 13.1): the ice comes and goes with the year
//!   in one tile.
//! - Anywhere else nothing is present. At sea the top is still the sea
//!   ice's (the mean sea surface plus [`FREEBOARD`] times the mean amount,
//!   at or under the water's top), so the top is one surface over the sea
//!   at every level; elsewhere it continues the nearest present vertex's.
//! - A stored rhythm vertex where nothing is present takes the terms of
//!   the nearest one that carries them (floating ice or sea ice), or none
//!   when no stored vertex of the grid does.
//! - Material: constants ([`ICE_ALBEDO`], [`SEA_ICE_ALBEDO`],
//!   [`ROUGHNESS`], [`EXTINCTION`], [`TEMPERATURE`]), estimates until
//!   measured ones are cut. A vertex where nothing is present takes the
//!   material of its nearest present vertex. Sea ice takes
//!   [`sea_ice_extinction`]: what its sheet lets through follows how much
//!   of the sea the ice covers, so open pack shows the water through it
//!   and close pack is white.
//!
//! Every step uses `+`, `-`, `*`, `/`, `sqrt`, `floor`, and the core
//! library's deterministic math, in a fixed order.

use gx_core::key::SurfaceKey;
use gx_core::matter::Compression;
use gx_core::sheet::{
    self, SheetTile, State, PARENT_RHYTHM_SIDE, PARENT_RHYTHM_STEP, PARENT_TOP_SIDE,
    PARENT_VERTICES, RHYTHM_SIDE, RHYTHM_STEP, TILE_VERTICES, TOP_SIDE,
};
use water_module::optics::{albedo16, byte, ClarityCodes};
use water_module::sheet::{
    region, spacing, stored_terms, tide_terms, Grids, Levels, Samples, Sources,
};
use water_module::tide::{self, RHYTHMS};
use water_tiles::coarse::{sea_ice as channel, SEA_ICE, SEA_SURFACE, TIDES};
use water_tiles::fine::{class, FineSample};
use water_tiles::state::StateMap;
use water_tiles::{bilinear, level_for, tiles_for_region, TileError};

pub use water_module::sheet::bounds;

/// Density of ice, kg/m^3.
pub const DENSITY: f32 = 917.0;

/// Refractive index of ice.
pub const REFRACTIVE_INDEX: f32 = 1.31;

/// The share of floating ice that stands above the water (freeboard over
/// thickness): an estimate for sea ice with little snow.
pub const FREEBOARD: f64 = 0.1;

/// Albedo of land ice and floating ice in the three bands, longest
/// wavelength first: snow on ice. An estimate, not measured.
pub const ICE_ALBEDO: [f64; 3] = [0.80, 0.82, 0.84];

/// Albedo of sea ice in the three bands, longest wavelength first: ice
/// under snow. An estimate, not measured. What shows at a place is this
/// and the water under it, by how much of the sea the ice covers there
/// ([`sea_ice_extinction`]).
pub const SEA_ICE_ALBEDO: [f64; 3] = [0.75, 0.78, 0.80];

/// Roughness of every ice. An estimate.
pub const ROUGHNESS: f64 = 0.6;

/// Extinction in every band, per meter: snow and bubbly ice hide what is
/// below within centimeters. An estimate.
pub const EXTINCTION: f64 = 20.0;

/// The thickness the tiler's estimate gives sea ice at full cover, meters,
/// north and south of the equator (`water_tiler::sea_ice`, `H`): the
/// signed amount of coarse kind 5 is `H (C - 0.15) / 0.85` for a share `C`
/// of the sea covered.
pub const FULL_COVER: [f64; 2] = [2.0, 1.0];

/// The share of the light that crosses sea ice at full cover.
pub const FULL_COVER_TRANSMITTANCE: f64 = 0.1;

/// Extinction of sea ice in every band, per meter of its sheet, at
/// latitude `lat` (radians; the north's from the equator up).
///
/// Sea ice is drawn as one sheet whose thickness is [`FREEBOARD`] times
/// the signed amount, so it is thin where the ice covers little of the sea
/// and `FREEBOARD H` thick at full cover. Real pack ice of a given cover is
/// floes with open water between them: seen from far off, the more of the
/// sea is covered, the less of the water shows. The extinction makes the
/// sheet do the same: [`FULL_COVER_TRANSMITTANCE`] of the light crosses it
/// at full cover, `-ln(0.1) / (FREEBOARD H)` per meter, and more where the
/// cover is less, down to none at the ice's edge. An estimate of how pack
/// ice looks from far off, not a measurement of ice.
pub fn sea_ice_extinction(lat: f64) -> f64 {
    let h = FULL_COVER[usize::from(lat < 0.0)];
    core::f64::consts::LN_10 / (FREEBOARD * h)
}

/// Radiating temperature, kelvin. An estimate.
pub const TEMPERATURE: f32 = 260.0;

/// The pyramid levels one vertex spacing reads.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct IceLevels {
    /// The water module's levels (fine, sea surface, tides).
    pub water: Levels,
    /// Coarse kind 5 level at the vertices.
    pub ice: u8,
    /// Coarse kind 5 level for the stored rhythm vertices (eight times the
    /// spacing).
    pub ice_terms: u8,
}

impl IceLevels {
    /// The levels for vertex spacing `s` (radians).
    pub fn new(grids: &Grids, s: f64) -> IceLevels {
        IceLevels {
            water: Levels::new(grids, s),
            ice: level_for(&grids.coarse, &SEA_ICE, s),
            ice_terms: level_for(&grids.coarse, &SEA_ICE, RHYTHM_STEP as f64 * s),
        }
    }

    /// The levels of `key` and of its parent (the tile's own at level 0).
    pub fn of(grids: &Grids, key: &SurfaceKey) -> (IceLevels, IceLevels) {
        let s = spacing(key.level);
        let p = if key.level == 0 { s } else { 2.0 * s };
        (IceLevels::new(grids, s), IceLevels::new(grids, p))
    }
}

/// The yearly terms of the signed sea ice amount at a place, meters
/// (coarse kind 5): `g(t) = mean + a1 cos(w1 t) + b1 sin(w1 t) + a2 cos(w2
/// t) + b2 sin(w2 t)`, `t` Unix seconds.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct SeaIce {
    /// The mean.
    pub mean: f64,
    /// Cosine term of the yearly rhythm.
    pub a1: f64,
    /// Sine term of the yearly rhythm.
    pub b1: f64,
    /// Cosine term of the half yearly rhythm.
    pub a2: f64,
    /// Sine term of the half yearly rhythm.
    pub b2: f64,
}

impl SeaIce {
    /// The terms at latitude `lat` and longitude `lon` (radians) on
    /// `level`, or `None` where the tile is not valid there (the bilinear
    /// valid value below one half).
    pub fn at(src: &Sources, level: u8, lat: f64, lon: f64) -> Result<Option<SeaIce>, TileError> {
        let g = |ch| {
            bilinear(
                &src.grids.coarse,
                &SEA_ICE,
                level,
                lat,
                lon,
                ch,
                &src.coarse,
            )
        };
        if g(channel::VALID)? < 0.5 {
            return Ok(None);
        }
        Ok(Some(SeaIce {
            mean: g(channel::MEAN)?,
            a1: g(channel::A1)?,
            b1: g(channel::B1)?,
            a2: g(channel::A2)?,
            b2: g(channel::B2)?,
        }))
    }

    /// The most `g` reaches in the year, at most: `mean + sqrt(a1^2 +
    /// b1^2) + sqrt(a2^2 + b2^2)`. Sea ice is present where it is above 0.
    pub fn peak(&self) -> f64 {
        water_tiles::sea_ice_limits::peak(self.mean, self.a1, self.b1, self.a2, self.b2)
    }
}

/// The source tiles a surface key reads, ascending and unique: nothing
/// when the water module's [`region`] of the key is all dry; otherwise its
/// stored fine tiles and the coarse tiles of kinds 2, 3, and 5 the samples
/// read. The caller checks the frame.
pub fn sources(grids: &Grids, states: &StateMap, key: &SurfaceKey) -> Vec<u64> {
    let r = region(grids, states, key);
    if !r.wet {
        return Vec::new();
    }
    let (la0, la1, lo0, lo1) = bounds(key);
    let (own, par) = IceLevels::of(grids, key);
    let mut ids = r.fine;
    let c = &grids.coarse;
    for (kind, level) in [
        (&SEA_SURFACE, own.water.sea),
        (&SEA_SURFACE, par.water.sea),
        (&TIDES, own.water.tides),
        (&TIDES, par.water.tides),
        (&SEA_ICE, own.ice),
        (&SEA_ICE, par.ice),
        (&SEA_ICE, own.ice_terms),
        (&SEA_ICE, par.ice_terms),
    ] {
        ids.extend(tiles_for_region(c, kind, level, la0, la1, lo0, lo1));
    }
    ids.sort_unstable();
    ids.dedup();
    ids
}

/// Whether fine class `c` is ice of the fine tiles (land or floating).
fn is_ice(c: u8) -> bool {
    c == class::LAND_ICE || c == class::FLOATING_ICE
}

/// The ice's samples of a grid of vertices (`grid` is `(side, first,
/// step)`): presence of land and floating ice, and of sea ice.
fn samples(
    src: &Sources,
    key: &SurfaceKey,
    grid: (usize, i64, i64),
    levels: &IceLevels,
) -> Result<Samples, TileError> {
    Samples::read(src, key, grid, levels.water.fine, |(lat, lon), f| {
        Ok(if is_ice(f.class) {
            byte(f.fraction)
        } else if f.class == class::OCEAN && f.fraction > 0.0 {
            match SeaIce::at(src, levels.ice, lat, lon)? {
                Some(t) if t.peak() > 0.0 => byte(f.fraction),
                _ => 0,
            }
        } else {
            0
        })
    })
}

/// The top of present vertex `k`: the ice's surface on land and floating
/// ice, the mean sea surface plus [`FREEBOARD`] times the mean amount on
/// sea ice.
fn own_top(src: &Sources, s: &Samples, levels: &IceLevels, k: usize) -> Result<f64, TileError> {
    let f: &FineSample = &s.fine[k];
    if is_ice(f.class) {
        return Ok(f.surface);
    }
    let (lat, lon) = s.places[k];
    let sea = bilinear(
        &src.grids.coarse,
        &SEA_SURFACE,
        levels.water.sea,
        lat,
        lon,
        0,
        &src.coarse,
    )?;
    let mean = SeaIce::at(src, levels.ice, lat, lon)?.map_or(0.0, |t| t.mean);
    Ok(sea + FREEBOARD * mean)
}

/// The top at every vertex of `s`, and the nearest present vertex of each
/// (`None` when none is present): a present vertex has [`own_top`]; a
/// vertex at sea without ice has the sea ice's own rule there too, the mean
/// sea surface plus [`FREEBOARD`] times the mean amount, which lies at or
/// under the water's top; any other continues the nearest present
/// vertex's. So the top is one surface over the sea at every level,
/// whether or not a vertex has ice: a tile drawn between its own top and
/// its parent's stays on the right side of the water (continued from the
/// nearest ice instead, it lay as far off the water as the mean sea
/// surface differs between the two places, and the ice dipped under the
/// water in spots).
fn tops(
    src: &Sources,
    s: &Samples,
    levels: &IceLevels,
) -> Result<(Vec<f32>, Option<Vec<usize>>), TileError> {
    let (mut top, near) = s.fill(|k| own_top(src, s, levels, k))?;
    if near.is_some() {
        for (k, t) in top.iter_mut().enumerate() {
            let f = &s.fine[k];
            if s.presence[k] == 0 && f.class == class::OCEAN && f.fraction > 0.0 {
                *t = sea_top(src, s, levels, k)? as f32;
            }
        }
    }
    Ok((top, near))
}

/// The sea ice's top at vertex `k` whether or not it has ice: the mean
/// sea surface (coarse kind 2) plus [`FREEBOARD`] times the mean amount
/// (coarse kind 5, bilinear, 0 where the kind has no sample).
fn sea_top(src: &Sources, s: &Samples, levels: &IceLevels, k: usize) -> Result<f64, TileError> {
    let (lat, lon) = s.places[k];
    let c = &src.grids.coarse;
    let sea = bilinear(c, &SEA_SURFACE, levels.water.sea, lat, lon, 0, &src.coarse)?;
    let mean = bilinear(
        c,
        &SEA_ICE,
        levels.ice,
        lat,
        lon,
        channel::MEAN,
        &src.coarse,
    )?;
    Ok(sea + FREEBOARD * mean)
}

/// The rhythm terms of the stored vertices of `s` (`grid` is `(side,
/// offset, stride)`): carried by floating ice and sea ice, none on land
/// ice ([`stored_terms`]).
fn rhythm_terms(
    src: &Sources,
    s: &Samples,
    grid: (usize, usize, usize),
    levels: &IceLevels,
) -> Result<Vec<sheet::RhythmTerms>, TileError> {
    stored_terms(
        s,
        grid,
        |k| s.is(k, class::FLOATING_ICE) || s.is(k, class::OCEAN),
        |k| s.is(k, class::LAND_ICE),
        false,
        |k| terms_at(src, s, levels, k),
    )
}

/// The terms at present sample `k` that carries them: the tide's, plus on
/// sea ice [`FREEBOARD`] times the yearly terms on `SA` and `SSA`.
fn terms_at(
    src: &Sources,
    s: &Samples,
    levels: &IceLevels,
    k: usize,
) -> Result<[(f64, f64); RHYTHMS], TileError> {
    let (lat, lon) = s.places[k];
    let mut t = tide_terms(&src.grids, &src.coarse, levels.water.tides, lat, lon)?;
    if s.fine[k].class == class::OCEAN {
        if let Some(g) = SeaIce::at(src, levels.ice_terms, lat, lon)? {
            t[YEARLY].0 += FREEBOARD * g.a1;
            t[YEARLY].1 += FREEBOARD * g.b1;
            t[HALF_YEARLY].0 += FREEBOARD * g.a2;
            t[HALF_YEARLY].1 += FREEBOARD * g.b2;
        }
    }
    Ok(t)
}

/// The rhythm of the tide table that is the yearly one (`SA`).
pub const YEARLY: usize = 0;

/// The rhythm of the tide table that is the half yearly one (`SSA`).
pub const HALF_YEARLY: usize = 1;

/// The sheet tile of `key` from `src`, or `None` when no vertex of the top
/// grid (border ring included) has ice. The caller checks the frame.
pub fn tile(key: &SurfaceKey, src: &Sources) -> Result<Option<SheetTile>, TileError> {
    let (own, par) = IceLevels::of(&src.grids, key);
    let s = samples(src, key, (TOP_SIDE, -1, 1), &own)?;
    if s.presence.iter().all(|&p| p == 0) {
        return Ok(None);
    }
    let (top, near) = tops(src, &s, &own)?;
    let near = near.expect("a present vertex");
    let p = samples(src, key, (PARENT_TOP_SIDE, -2, 2), &par)?;
    let (parent_top, _) = tops(src, &p, &par)?;

    let codes = ClarityCodes::new();
    let land_clarity = codes.code(EXTINCTION);
    debug_assert!((FULL_COVER_TRANSMITTANCE - 0.1).abs() < 1e-12, "ln 10");
    let (land, sea) = (ICE_ALBEDO.map(albedo16), SEA_ICE_ALBEDO.map(albedo16));
    let (mut albedo, mut presence, mut clarity) = (Vec::new(), Vec::new(), Vec::new());
    for j in 0..TILE_VERTICES {
        for i in 0..TILE_VERTICES {
            let k = (j + 1) * TOP_SIDE + i + 1;
            presence.push(s.presence[k]);
            let (a, c) = if s.fine[near[k]].class == class::OCEAN {
                (sea, codes.code(sea_ice_extinction(s.places[near[k]].0)))
            } else {
                (land, land_clarity)
            };
            albedo.push(a);
            clarity.push([c; 3]);
        }
    }
    let mut parent_presence = Vec::with_capacity(PARENT_VERTICES * PARENT_VERTICES);
    for m in 0..PARENT_VERTICES {
        for k in 0..PARENT_VERTICES {
            parent_presence.push(p.presence[(m + 1) * PARENT_TOP_SIDE + k + 1]);
        }
    }
    let moves =
        (0..TOP_SIDE * TOP_SIDE).any(|k| s.is(k, class::FLOATING_ICE) || s.is(k, class::OCEAN));
    let (rates, terms, parent_terms) = if moves {
        (
            tide::rates(),
            rhythm_terms(src, &s, (RHYTHM_SIDE, 1, RHYTHM_STEP), &own)?,
            rhythm_terms(
                src,
                &p,
                (PARENT_RHYTHM_SIDE, 1, PARENT_RHYTHM_STEP / 2),
                &par,
            )?,
        )
    } else {
        (Vec::new(), Vec::new(), Vec::new())
    };
    let n = TILE_VERTICES * TILE_VERTICES;
    debug_assert_eq!(clarity.len(), n);
    Ok(Some(SheetTile {
        key: *key,
        state: State::Solid,
        density: DENSITY,
        refractive_index: REFRACTIVE_INDEX,
        rhythm_rates: rates,
        top,
        parent_top,
        presence,
        parent_presence,
        albedo,
        clarity,
        roughness: vec![byte(ROUGHNESS); n],
        temperature: vec![TEMPERATURE; n],
        rhythm_terms: terms,
        parent_rhythm_terms: parent_terms,
    }))
}

/// The sheet tile bytes of `key`: [`tile`] encoded with zstd as a tile of
/// version 3 (16 bit albedo, `matter-format.md` section 13.3), or the empty
/// sheet tile.
pub fn encode(key: &SurfaceKey, src: &Sources<'_>) -> Result<Vec<u8>, TileError> {
    Ok(match tile(key, src)? {
        Some(t) => sheet::encode_v3(&t, Compression::Zstd),
        None => sheet::encode_empty(key),
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn the_yearly_rhythms_are_the_sea_ice_rates() {
        let t = &tide::TABLE;
        assert_eq!(t[YEARLY].name, "SA");
        assert_eq!(t[HALF_YEARLY].name, "SSA");
        assert_eq!(t[YEARLY].degrees_per_hour, channel::W1_DEGREES_PER_HOUR);
        assert_eq!(
            t[HALF_YEARLY].degrees_per_hour,
            channel::W2_DEGREES_PER_HOUR
        );
    }

    #[test]
    fn peak_is_the_most_of_the_year() {
        let t = SeaIce {
            mean: -0.5,
            a1: 0.3,
            b1: 0.4,
            a2: 0.0,
            b2: 0.1,
        };
        assert!((t.peak() - 0.1).abs() < 1e-12);
    }
}
