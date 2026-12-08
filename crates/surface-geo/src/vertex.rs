//! The vertices of a surface tile on the WGS84 ellipsoid
//! (`matter-format.md` section 10.1).
//!
//! Vertex `(i, j)` of a surface tile is placed on the ellipsoid by the core
//! library and its geodetic latitude and longitude come from the
//! ellipsoid's normal there, exactly as the biome module computes them
//! ([`lat_lon`]). [`east_north`] gives the frame axes of the local east and
//! north there, so a horizontal vector known by its east and north parts
//! can be written in frame axes.
//!
//! Every step uses `+`, `-`, `*`, `/`, and `sqrt` (and [`crate::geodesy`]'s
//! inverse tangent), so the results are the same natively and in
//! WebAssembly.

use core::f64::consts::{FRAC_PI_2, PI};

use gx_core::key::SurfaceKey;
use gx_core::surface::{ellipsoid_point, vertex_direction, TILE_QUADS};

use crate::geodesy::{atan2, A, B};

/// Widening of a tile's latitude and longitude box, radians, against
/// rounding in the vertex positions (about 6 mm on the ground).
pub const ANGLE_MARGIN: f64 = 1e-9;

/// The vertex spacing of a tile of `level`, radians: a quarter turn over
/// `TILE_QUADS 2^level`.
pub fn spacing(level: u8) -> f64 {
    FRAC_PI_2 / (TILE_QUADS as f64 * (1u64 << level.min(62)) as f64)
}

/// The ellipsoid's unit normal at the tile vertex `(i, j)`, frame axes.
pub fn normal(key: &SurfaceKey, i: i64, j: i64) -> [f64; 3] {
    ellipsoid_point(vertex_direction(key, i, j), A, B).1
}

/// Geodetic latitude and longitude (radians) of the tile vertex `(i, j)`.
pub fn lat_lon(key: &SurfaceKey, i: i64, j: i64) -> (f64, f64) {
    let n = normal(key, i, j);
    let lat = atan2(n[2], (n[0] * n[0] + n[1] * n[1]).sqrt());
    (lat, atan2(n[1], n[0]))
}

/// The unit vectors of the local east and north at the tile vertex
/// `(i, j)`, frame axes: both along the ellipsoid there (perpendicular to
/// its normal). At a pole, where east is not defined, they are those of
/// longitude 0, the longitude [`lat_lon`] gives there.
pub fn east_north(key: &SurfaceKey, i: i64, j: i64) -> ([f64; 3], [f64; 3]) {
    let n = normal(key, i, j);
    let h = (n[0] * n[0] + n[1] * n[1]).sqrt();
    let (c, s) = if h > 0.0 {
        (n[0] / h, n[1] / h)
    } else {
        (1.0, 0.0)
    };
    // n = (h cos lon, h sin lon, sin lat) with h = cos lat.
    ([-s, c, 0.0], [-n[2] * c, -n[2] * s, h])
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

/// The latitude and longitude box of every vertex the water module's sheet
/// tile samples, the border ring and the parent's ring (vertices `-2` to
/// `66`) included: [`bounds_of`] those.
pub fn bounds(key: &SurfaceKey) -> (f64, f64, f64, f64) {
    bounds_of(key, -2, TILE_QUADS as i64 + 2)
}

/// The latitude and longitude box of the vertices `(i, j)`, `i` and `j`
/// from `first` to `last` (radians, longitudes unwrapped from the first
/// vertex's, so a box across 180 degrees reaches past it), widened by
/// [`ANGLE_MARGIN`]. A tile holding a pole spans every longitude.
pub fn bounds_of(key: &SurfaceKey, first: i64, last: i64) -> (f64, f64, f64, f64) {
    let (lat0, lon0) = lat_lon(key, first, first);
    let (mut lat_lo, mut lat_hi, mut lon_lo, mut lon_hi) = (lat0, lat0, lon0, lon0);
    for j in first..=last {
        for i in first..=last {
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

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn east_and_north_are_along_the_ellipsoid() {
        for (face, level, x, y) in [
            (0u8, 3u8, 2u32, 5u32),
            (4, 2, 1, 2),
            (5, 0, 0, 0),
            (2, 4, 7, 9),
        ] {
            let key = SurfaceKey::new(4, face, level, x, y).unwrap();
            for (i, j) in [(0i64, 0i64), (32, 32), (64, 17)] {
                let n = normal(&key, i, j);
                let (e, no) = east_north(&key, i, j);
                let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
                assert!(dot(e, n).abs() < 1e-12);
                assert!(dot(no, n).abs() < 1e-12);
                assert!(dot(e, no).abs() < 1e-12);
                assert!((dot(e, e) - 1.0).abs() < 1e-12);
                assert!((dot(no, no) - 1.0).abs() < 1e-12);
                // East, north, up is right handed.
                let c = [
                    e[1] * no[2] - e[2] * no[1],
                    e[2] * no[0] - e[0] * no[2],
                    e[0] * no[1] - e[1] * no[0],
                ];
                assert!((dot(c, n) - 1.0).abs() < 1e-12);
            }
        }
    }
}
