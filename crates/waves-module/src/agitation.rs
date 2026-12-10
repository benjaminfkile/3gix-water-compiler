//! One surface key's agitation from the month's wave tiles (W8 brief item
//! 3, `matter-format.md` section 12.3, `rendering.md` section 7 item 13).
//!
//! - The month of span `s` is `s mod 12`, 0 January ([`month`]); its kind
//!   is `16 + month` ([`kind`]), read at the level the water module's rule
//!   picks for a coarse kind: the coarsest level of the kind's pyramid
//!   whose spacing is no larger than the tile's vertex spacing
//!   ([`level`]).
//! - [`sample`]: at a vertex's latitude and longitude, bilinear between
//!   the four lattice samples around it over those that are valid, the
//!   weights scaled to sum to 1; not valid where none is.
//! - Per vertex `(i, j)`, `i, j` in 0 to 64 ([`tile`]): coverage 255 where
//!   the sample is valid and 0 elsewhere; agitation height the code of the
//!   root mean square height, significant height / 4 ([`height_code`]);
//!   agitation length the code of the deep water wave length `g T^2 / (2
//!   pi)` of the period `T` ([`length_code`], [`G`]); agitation direction
//!   the horizontal vector `east, north` in frame axes
//!   ([`surface_geo::vertex::east_north`]) scaled to `i8`
//!   ([`direction`]). Where the sample is not valid, every agitation value
//!   is 0. Albedo, roughness, and every parent value are 0: stored, not
//!   composited (AGITATION_ONLY).
//! - No waves under sea ice ([`calm`]): where the ice module puts sea ice
//!   at some moment of the span's month (coarse kind 5 valid there and
//!   its fitted amount above 0 at one of [`ICE_MOMENTS`] evenly spaced
//!   moments from the month's start to its end), the agitation height is
//!   0 and the rest as elsewhere, so the top under the ice lies still.
//!   Kind 5 is read on the level the ice module reads it for the tile's
//!   presence, and only for a key whose box does not lie wholly between
//!   the sea ice limits ([`ice_module::limits`]).
//! - A key with no valid vertex has no tile: the module answers the empty
//!   overlay tile.
//!
//! Every step uses `+`, `-`, `*`, `/`, `sqrt`, `floor`, and the core
//! library's deterministic math in a fixed order, so the bytes do not
//! depend on the machine.

use std::collections::BTreeMap;
use std::f64::consts::PI;

use gx_core::detmath;
use gx_core::key::SurfaceKey;
use gx_core::overlay::{
    agitation_height, agitation_length, AgitationChannels, OverlayTile, PARENT_COUNT,
    TILE_VERTICES, VERTEX_COUNT,
};
use gx_core::surface::TILE_QUADS;
use surface_geo::vertex::{bounds_of, east_north, lat_lon, spacing};
use water_tiles::coarse::{sea_ice, waves, Kind, SEA_ICE, VALID, WAVES};
use water_tiles::sample::value_at;
use water_tiles::sea_ice_limits::SeaIceLimits;
use water_tiles::{bilinear, level_for, tiles_for_region, Grid, Tile, TileError};

/// Standard gravity, meters per second squared: the `g` of the deep water
/// wave length.
pub const G: f64 = 9.80665;

/// Months in a year: spans per year.
pub const MONTHS: u64 = 12;

/// The month of span `span_index`, 0 January to 11 December.
pub fn month(span_index: u64) -> usize {
    (span_index % MONTHS) as usize
}

/// The wave kind span `span_index` reads: kind `16 + month`.
pub fn kind(span_index: u64) -> &'static Kind {
    &WAVES[month(span_index)]
}

/// The level of `kind`'s pyramid on `grid` the vertices of a tile of
/// `key`'s level read.
pub fn level(grid: &Grid, kind: &Kind, key: &SurfaceKey) -> u8 {
    level_for(grid, kind, spacing(key.level))
}

/// The latitude and longitude box of the tile's vertices `0` to `64`.
pub fn region(key: &SurfaceKey) -> (f64, f64, f64, f64) {
    bounds_of(key, 0, TILE_QUADS as i64)
}

/// The length of a span, seconds: a twelfth of a mean year (the layer's
/// `spanSeconds`).
pub const SPAN_SECONDS: f64 = 2_629_746.0;

/// Moments of a span the sea ice is looked at, the first at its start and
/// the last at its end ([`calm`]).
pub const ICE_MOMENTS: u32 = 9;

/// Whether the vertices of `key` may lie under sea ice by `limits`: its
/// box ([`region`]) does not lie wholly between them.
pub fn may_hold_ice(limits: &SeaIceLimits, key: &SurfaceKey) -> bool {
    let (la0, la1, _, _) = region(key);
    !limits.holds(la0, la1)
}

/// The level of coarse kind 5 the vertices of a tile of `key`'s level
/// read: the ice module's for the tile's presence.
pub fn ice_level(grid: &Grid, key: &SurfaceKey) -> u8 {
    level_for(grid, &SEA_ICE, spacing(key.level))
}

/// The tiles the vertices of `key` read, ascending: those of the month's
/// kind, and those of coarse kind 5 when the key may lie under sea ice by
/// `limits` ([`may_hold_ice`]).
pub fn sources(grid: &Grid, limits: &SeaIceLimits, span_index: u64, key: &SurfaceKey) -> Vec<u64> {
    let k = kind(span_index);
    let (la0, la1, lo0, lo1) = region(key);
    let mut ids = tiles_for_region(grid, k, level(grid, k, key), la0, la1, lo0, lo1);
    if may_hold_ice(limits, key) {
        let lv = ice_level(grid, key);
        ids.extend(tiles_for_region(grid, &SEA_ICE, lv, la0, la1, lo0, lo1));
        ids.sort_unstable();
        ids.dedup();
    }
    ids
}

/// Whether the sea at latitude `lat` and longitude `lon` (radians) lies
/// under sea ice at some moment of span `span_index`, by coarse kind 5 on
/// `level` (module documentation): the kind is valid there (the bilinear
/// valid value at least one half, the ice module's rule) and its fitted
/// amount `mean + a1 cos(w1 t) + b1 sin(w1 t) + a2 cos(w2 t) + b2 sin(w2
/// t)`, `t` Unix seconds, is above 0 at one of the [`ICE_MOMENTS`]
/// moments.
pub fn calm(
    grid: &Grid,
    level: u8,
    lat: f64,
    lon: f64,
    span_index: u64,
    tiles: &BTreeMap<u64, Tile>,
) -> Result<bool, TileError> {
    let g = |ch| bilinear(grid, &SEA_ICE, level, lat, lon, ch, tiles);
    if g(sea_ice::VALID)? < 0.5 {
        return Ok(false);
    }
    let (mean, a1, b1) = (g(sea_ice::MEAN)?, g(sea_ice::A1)?, g(sea_ice::B1)?);
    let (a2, b2) = (g(sea_ice::A2)?, g(sea_ice::B2)?);
    let w1 = sea_ice::radians_per_second(sea_ice::W1_DEGREES_PER_HOUR);
    let w2 = sea_ice::radians_per_second(sea_ice::W2_DEGREES_PER_HOUR);
    let start = span_index as f64 * SPAN_SECONDS;
    for n in 0..ICE_MOMENTS {
        let t = start + SPAN_SECONDS * f64::from(n) / f64::from(ICE_MOMENTS - 1);
        let (x1, x2) = (w1 * t, w2 * t);
        let amount = mean
            + a1 * detmath::cos(x1)
            + b1 * detmath::sin(x1)
            + a2 * detmath::cos(x2)
            + b2 * detmath::sin(x2);
        if amount > 0.0 {
            return Ok(true);
        }
    }
    Ok(false)
}

/// Decodes the tiles passed to `gx_compile`, by id.
pub fn decode<'a>(
    tiles: impl Iterator<Item = (u64, &'a [u8])>,
) -> Result<BTreeMap<u64, Tile>, String> {
    let mut out = BTreeMap::new();
    for (id, b) in tiles {
        out.insert(id, Tile::decode_id(id, b).map_err(|e| e.to_string())?);
    }
    Ok(out)
}

/// The wave values at latitude `lat` and longitude `lon` (radians) on
/// `level` of `kind`: significant height (m), period (s), east and north,
/// bilinear over the valid lattice samples around it, or `None` where none
/// is (module documentation).
pub fn sample(
    grid: &Grid,
    kind: &Kind,
    level: u8,
    lat: f64,
    lon: f64,
    tiles: &BTreeMap<u64, Tile>,
) -> Result<Option<[f64; 4]>, TileError> {
    let p = grid.position(level, lat, lon);
    let (fy, fx) = (p.y.floor(), p.x.floor());
    let (ty, tx) = (p.y - fy, p.x - fx);
    let (r0, c0) = (fy as i64, fx as i64);
    let mut w_sum = 0.0f64;
    let mut acc = [0.0f64; 4];
    for (i, wy) in [(0i64, 1.0 - ty), (1, ty)] {
        for (j, wx) in [(0i64, 1.0 - tx), (1, tx)] {
            let w = wy * wx;
            if w <= 0.0 {
                continue;
            }
            let (r, c) = (r0 + i, c0 + j);
            if value_at(grid, kind, tiles, level, r, c, waves::VALID)? != VALID {
                continue;
            }
            w_sum += w;
            for (ch, a) in acc.iter_mut().enumerate() {
                *a += w * f64::from(value_at(grid, kind, tiles, level, r, c, ch)?);
            }
        }
    }
    if w_sum <= 0.0 {
        return Ok(None);
    }
    let mut out = [0.0f64; 4];
    for (ch, o) in out.iter_mut().enumerate() {
        *o = acc[ch] / w_sum * kind.channels[ch].step;
    }
    Ok(Some(out))
}

/// The code `1..=255` whose value under `decode` is nearest `x` (ties to
/// the lower code), `decode` increasing.
fn nearest_code(x: f64, decode: impl Fn(u8) -> f32) -> u8 {
    let (mut lo, mut hi) = (1u8, 255u8);
    // The first code whose value is at least x, by bisection.
    while lo < hi {
        let mid = lo + (hi - lo) / 2;
        if f64::from(decode(mid)) < x {
            lo = mid + 1;
        } else {
            hi = mid;
        }
    }
    if lo > 1 && x - f64::from(decode(lo - 1)) <= f64::from(decode(lo)) - x {
        lo - 1
    } else {
        lo
    }
}

/// The agitation height code (section 12.3) of a root mean square height
/// `h` meters: the nearest code, 0 below the smallest code's height (and
/// for a value that is not a number).
pub fn height_code(h: f64) -> u8 {
    if h.is_nan() || h < f64::from(agitation_height(1)) {
        return 0;
    }
    nearest_code(h, agitation_height)
}

/// The agitation length code (section 12.3) of a length `l` meters: the
/// nearest code, at least 1.
pub fn length_code(l: f64) -> u8 {
    if l.is_nan() {
        return 1;
    }
    nearest_code(l, agitation_length)
}

/// The deep water wave length of period `t` seconds, meters: `g T^2 / (2
/// pi)`.
pub fn wave_length(t: f64) -> f64 {
    G * t * t / (2.0 * PI)
}

/// One part of a direction as `i8`: `127 x` rounded half away from zero,
/// clamped to `-127..=127`.
fn part(x: f64) -> i8 {
    let s = 127.0 * x;
    let r = if s >= 0.0 {
        (s + 0.5).floor()
    } else {
        -((-s + 0.5).floor())
    };
    r.clamp(-127.0, 127.0) as i8
}

/// The direction of travel `east`, `north` (parts of a vector of length at
/// most 1) at the tile vertex `(i, j)`, in frame axes, scaled to `i8`.
pub fn direction(key: &SurfaceKey, i: i64, j: i64, east: f64, north: f64) -> [i8; 3] {
    let (e, n) = east_north(key, i, j);
    [
        part(east * e[0] + north * n[0]),
        part(east * e[1] + north * n[1]),
        part(east * e[2] + north * n[2]),
    ]
}

/// The overlay tile of `key` in span `span_index` from the month's
/// `tiles` on `grid` and, where the key may lie under sea ice by `limits`,
/// those of coarse kind 5, or `None` when no vertex has a value (module
/// documentation).
pub fn tile(
    grid: &Grid,
    limits: &SeaIceLimits,
    span_index: u64,
    key: &SurfaceKey,
    tiles: &BTreeMap<u64, Tile>,
) -> Result<Option<OverlayTile>, TileError> {
    let k = kind(span_index);
    let lv = level(grid, k, key);
    let ice = may_hold_ice(limits, key).then(|| ice_level(grid, key));
    let mut coverage = vec![0u8; VERTEX_COUNT];
    let mut height = vec![0u8; VERTEX_COUNT];
    let mut length = vec![0u8; VERTEX_COUNT];
    let mut dir = vec![[0i8; 3]; VERTEX_COUNT];
    let mut any = false;
    for j in 0..TILE_VERTICES {
        for i in 0..TILE_VERTICES {
            let (ii, jj) = (i as i64, j as i64);
            let (lat, lon) = lat_lon(key, ii, jj);
            let Some([swh, period, east, north]) = sample(grid, k, lv, lat, lon, tiles)? else {
                continue;
            };
            let n = j * TILE_VERTICES + i;
            any = true;
            coverage[n] = 255;
            let still = match ice {
                Some(level) => calm(grid, level, lat, lon, span_index, tiles)?,
                None => false,
            };
            height[n] = if still { 0 } else { height_code(swh / 4.0) };
            length[n] = length_code(wave_length(period));
            dir[n] = direction(key, ii, jj, east, north);
        }
    }
    if !any {
        return Ok(None);
    }
    Ok(Some(OverlayTile {
        key: *key,
        coverage,
        albedo: vec![[0; 3]; VERTEX_COUNT],
        roughness: vec![0; VERTEX_COUNT],
        parent_coverage: vec![0; PARENT_COUNT],
        parent_albedo: vec![[0; 3]; PARENT_COUNT],
        parent_roughness: vec![0; PARENT_COUNT],
        agitation: Some(Box::new(AgitationChannels {
            only: true,
            height,
            length,
            direction: dir,
        })),
    }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn months_repeat_every_twelve_spans() {
        assert_eq!(month(0), 0);
        assert_eq!(month(11), 11);
        assert_eq!(month(12), 0);
        assert_eq!(month(25), 1);
        assert_eq!(kind(25).id, 17);
        assert_eq!(kind(u64::MAX).id, 16 + (u64::MAX % 12) as u8);
    }

    #[test]
    fn codes_are_nearest() {
        for x in [2e-4, 0.0013, 0.05, 0.37, 1.0, 2.6, 9.9, 80.0] {
            let c = height_code(x);
            assert!(c >= 1);
            let d = (f64::from(agitation_height(c)) - x).abs();
            for o in 1..=255u8 {
                assert!(
                    d <= (f64::from(agitation_height(o)) - x).abs(),
                    "{x} {c} {o}"
                );
            }
        }
        assert_eq!(height_code(0.0), 0);
        assert_eq!(height_code(5e-5), 0);
        assert_eq!(height_code(1e9), 255);
        for x in [0.05, 1.0, 13.7, 156.0, 900.0] {
            let c = length_code(x);
            let d = (f64::from(agitation_length(c)) - x).abs();
            for o in 1..=255u8 {
                assert!(
                    d <= (f64::from(agitation_length(o)) - x).abs(),
                    "{x} {c} {o}"
                );
            }
        }
        assert_eq!(length_code(0.0), 1);
        assert_eq!(length_code(1e12), 255);
    }

    #[test]
    fn codes_follow_the_formulas() {
        // Significant height 2 m: rms 0.5 m, code 200 + 50 log10(0.5).
        let want = 200.0 + 50.0 * 0.5f64.log10();
        assert!((f64::from(height_code(0.5)) - want).abs() <= 0.5 + 1e-9);
        // Period 8 s: length g 64 / (2 pi), about 99.9 m.
        let l = wave_length(8.0);
        assert!((l - 9.80665 * 64.0 / (2.0 * PI)).abs() < 1e-12);
        let want = 50.0 + 50.0 * l.log10();
        assert!((f64::from(length_code(l)) - want).abs() <= 0.5 + 1e-9);
    }
}
