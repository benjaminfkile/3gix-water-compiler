//! Reading a channel off a level: bilinear, across tile edges.
//!
//! Modules and other compilers read coarse tiles through [`bilinear`]
//! (`client-compute.md` section 4, `gx_compile` receives the tiles
//! `gx_sources` asked for). The caller supplies the tiles, normally the ones
//! [`tiles_for_region`] listed; a tile the stencil needs and the caller did
//! not supply is an error, never a guess. Stencils that reach past 180
//! degrees wrap and stencils that reach past a pole are clamped, as
//! [`Grid::lattice_col`] and [`Grid::lattice_row`] describe.
//!
//! The arithmetic is `+`, `-`, `*`, `/`, and `floor` on `f64`, written as
//! separate operations (Rust never fuses them), so the result is bitwise the
//! same natively and in WebAssembly.

use std::collections::BTreeMap;

use crate::coarse::{Kind, Tile, TileError};
use crate::grid::Grid;

/// Where a sampler gets tiles from.
pub trait TileSource {
    /// The tile with this id, or `None` if the caller did not supply it.
    fn tile(&self, id: u64) -> Option<&Tile>;
}

impl TileSource for BTreeMap<u64, Tile> {
    fn tile(&self, id: u64) -> Option<&Tile> {
        self.get(&id)
    }
}

impl TileSource for [Tile] {
    fn tile(&self, id: u64) -> Option<&Tile> {
        self.iter().find(|t| t.id() == id)
    }
}

impl TileSource for Vec<Tile> {
    fn tile(&self, id: u64) -> Option<&Tile> {
        self.as_slice().tile(id)
    }
}

/// The stored value of channel `channel` of `kind` at lattice sample index
/// `(r, c)` on `level`, after wrapping and clamping.
#[allow(clippy::too_many_arguments)]
pub fn value_at<S: TileSource + ?Sized>(
    grid: &Grid,
    kind: &Kind,
    tiles: &S,
    level: u8,
    r: i64,
    c: i64,
    channel: usize,
) -> Result<i32, TileError> {
    if channel >= kind.channels.len() {
        return Err(TileError::NoChannel(channel));
    }
    let (key, index) = grid.locate(
        kind.id,
        level,
        grid.lattice_row(level, r),
        grid.lattice_col(level, c),
    );
    let id = key.id();
    let tile = tiles.tile(id).ok_or(TileError::Missing(id))?;
    Ok(tile.value(channel, index))
}

/// The SI value of channel `channel` of `kind` at latitude `lat` and
/// longitude `lon` (radians) on `level`, bilinear over the four nearest
/// sample centers: `step * sum(w_i v_i)` with the stored values `v_i` and
/// the bilinear weights `w_i`.
#[allow(clippy::too_many_arguments)]
pub fn bilinear<S: TileSource + ?Sized>(
    grid: &Grid,
    kind: &Kind,
    level: u8,
    lat: f64,
    lon: f64,
    channel: usize,
    tiles: &S,
) -> Result<f64, TileError> {
    let p = grid.position(level, lat, lon);
    let (fy, fx) = (p.y.floor(), p.x.floor());
    let (ty, tx) = (p.y - fy, p.x - fx);
    let (r0, c0) = (fy as i64, fx as i64);
    let wy = [1.0 - ty, ty];
    let wx = [1.0 - tx, tx];
    let mut sum = 0.0f64;
    for (i, &y) in wy.iter().enumerate() {
        for (j, &x) in wx.iter().enumerate() {
            let v = value_at(
                grid,
                kind,
                tiles,
                level,
                r0 + i as i64,
                c0 + j as i64,
                channel,
            )?;
            sum += y * x * f64::from(v);
        }
    }
    Ok(sum * kind.channels[channel].step)
}

/// The ids of every tile of `kind` on `level` that [`bilinear`] may read
/// anywhere in the box from `lat_min` to `lat_max` and `lon_min` to
/// `lon_max` (radians), neighbours included, ascending and unique. See
/// [`Grid::tiles_for_region`].
pub fn tiles_for_region(
    grid: &Grid,
    kind: &Kind,
    level: u8,
    lat_min: f64,
    lat_max: f64,
    lon_min: f64,
    lon_max: f64,
) -> Vec<u64> {
    grid.tiles_for_region(kind.id, level, lat_min, lat_max, lon_min, lon_max)
}

/// The coarsest level of `kind`'s pyramid whose spacing is no larger than
/// `spacing` (radians), never below the kind's base level. See
/// [`Grid::level_for`].
pub fn level_for(grid: &Grid, kind: &Kind, spacing: f64) -> u8 {
    grid.level_for(kind.base_level, spacing)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coarse::{TileKey, GEOID, TIDES};
    use crate::grid::{TILE_SAMPLES, TILE_SIZE};
    use core::f64::consts::PI;

    /// A 240 x 480 grid: one tile row, two tile columns on level 0.
    fn grid() -> Grid {
        Grid::new(240, 480).unwrap()
    }

    /// The stored value of channel `ch` at sample `(r, c)`.
    fn value(ch: usize, r: u32, c: u32) -> i32 {
        if ch == 34 {
            return if (r + c).is_multiple_of(3) { 0 } else { 255 };
        }
        ((r * 131 + c * 29 + ch as u32 * 7) % 20000) as i32 - 10000
    }

    fn tiles(kind: &Kind) -> Vec<Tile> {
        (0..2)
            .map(|col| {
                let mut v = vec![0i32; kind.channels.len() * TILE_SAMPLES];
                for ch in 0..kind.channels.len() {
                    for i in 0..TILE_SIZE {
                        for j in 0..TILE_SIZE {
                            v[ch * TILE_SAMPLES + (i * TILE_SIZE + j) as usize] =
                                value(ch, i, col * TILE_SIZE + j);
                        }
                    }
                }
                let key = TileKey {
                    kind: kind.id,
                    level: 0,
                    row: 0,
                    col,
                };
                Tile::from_values(key, &v).unwrap()
            })
            .collect()
    }

    /// The bilinear value computed independently, with the stencil rows and
    /// columns as given.
    fn analytic(kind: &Kind, ch: usize, lat: f64, lon: f64, rows: [u32; 2], cols: [u32; 2]) -> f64 {
        // Lattice coordinates straight from the grid formulas, in degrees.
        let s = 180.0 / 240.0;
        let y = (90.0 - lat) / s - 0.5;
        let mut x = (lon + 180.0) / s - 0.5;
        if x < 0.0 {
            x += 480.0;
        }
        let (ty, tx) = (y - y.floor(), x - x.floor());
        let mut sum = 0.0;
        for (i, &r) in rows.iter().enumerate() {
            for (j, &c) in cols.iter().enumerate() {
                let w = if i == 0 { 1.0 - ty } else { ty } * if j == 0 { 1.0 - tx } else { tx };
                sum += w * f64::from(value(ch, r, c));
            }
        }
        sum * kind.channels[ch].step
    }

    fn check(kind: &Kind, ch: usize, lat: f64, lon: f64, rows: [u32; 2], cols: [u32; 2]) {
        let g = grid();
        let d = PI / 180.0;
        let got = bilinear(&g, kind, 0, lat * d, lon * d, ch, &tiles(kind)).unwrap();
        let want = analytic(kind, ch, lat, lon, rows, cols);
        assert!((got - want).abs() < 1e-9, "{got} {want}");
    }

    #[test]
    fn interior_matches_independent_bilinear() {
        // Spacing 0.75 degrees. Row 40 center 59.625, column 100 center
        // -104.625.
        check(&GEOID, 0, 59.4, -104.3, [40, 41], [100, 101]);
        check(&TIDES, 17, 59.4, -104.3, [40, 41], [100, 101]);
        check(&TIDES, 34, 59.4, -104.3, [40, 41], [100, 101]);
        // Exactly on a sample center: that sample's value.
        let g = grid();
        let (lat, lon) = g.center(0, 40, 100);
        let v = bilinear(&g, &GEOID, 0, lat, lon, 0, &tiles(&GEOID)).unwrap();
        assert!((v - f64::from(value(0, 40, 100)) * 0.005).abs() < 1e-9);
    }

    #[test]
    fn across_a_tile_edge() {
        // Columns 239 (tile 0) and 240 (tile 1), around longitude 0.
        check(&GEOID, 0, 10.1, 0.1, [106, 107], [239, 240]);
    }

    #[test]
    fn across_the_antimeridian() {
        // Columns 479 (the last) and 0, from both sides.
        check(&GEOID, 0, -20.2, 179.9, [146, 147], [479, 0]);
        check(&GEOID, 0, -20.2, -179.9, [146, 147], [479, 0]);
    }

    #[test]
    fn at_the_poles() {
        // Past the north pole the stencil repeats row 0, past the south
        // pole the last row (239).
        check(&GEOID, 0, 89.9, 30.1, [0, 0], [279, 280]);
        check(&GEOID, 0, -89.9, 30.1, [239, 239], [279, 280]);
        check(&GEOID, 0, 90.0, -0.2, [0, 0], [239, 240]);
    }

    #[test]
    fn missing_tiles_and_channels_are_errors() {
        let g = grid();
        let t = tiles(&GEOID);
        let e = bilinear(&g, &GEOID, 0, 0.0, 0.0, 0, &t[..1]).unwrap_err();
        let key = TileKey {
            kind: GEOID.id,
            level: 0,
            row: 0,
            col: 1,
        };
        assert_eq!(e, TileError::Missing(key.id()));
        // Tiles of another kind are not the ones asked for.
        let e = bilinear(&g, &TIDES, 0, 0.3, 0.3, 0, &t).unwrap_err();
        assert!(matches!(e, TileError::Missing(_)));
        let e = bilinear(&g, &GEOID, 0, 0.3, 0.3, 1, &t).unwrap_err();
        assert_eq!(e, TileError::NoChannel(1));
    }

    #[test]
    fn level_for_a_kind() {
        let g = Grid::WATER;
        assert_eq!(level_for(&g, &TIDES, 0.0), 4);
        assert_eq!(level_for(&g, &GEOID, g.spacing(6)), 6);
        assert_eq!(level_for(&g, &GEOID, 1.0), 8);
    }

    /// A fixed pseudo random sequence in `[0, 1)`.
    struct Lcg(u64);

    impl Lcg {
        fn next(&mut self) -> f64 {
            self.0 = self
                .0
                .wrapping_mul(6_364_136_223_846_793_005)
                .wrapping_add(1_442_695_040_888_963_407);
            (self.0 >> 11) as f64 / (1u64 << 53) as f64
        }
    }

    #[test]
    fn region_tiles_cover_every_stencil_read() {
        let g = crate::check::GRID;
        let kind = &GEOID;
        let all = crate::check::tiles(kind);
        let d = PI / 180.0;
        let mut rng = Lcg(7);
        // Boxes: random ones, one at each pole, one across 180 degrees, one
        // past -180 degrees, and the whole globe.
        let mut boxes = vec![
            (85.0, 90.0, -30.0, 40.0),
            (-90.0, -88.0, 100.0, 200.0),
            (-5.0, 5.0, 170.0, 190.0),
            (10.0, 12.0, -185.0, -175.0),
            (-90.0, 90.0, -180.0, 180.0),
        ];
        for _ in 0..40 {
            let lat = rng.next() * 180.0 - 90.0;
            let lon = rng.next() * 400.0 - 200.0;
            let (h, w) = (rng.next() * 20.0, rng.next() * 30.0);
            boxes.push((lat, (lat + h).min(90.0), lon, lon + w));
        }
        for level in g.levels() {
            for &(la0, la1, lo0, lo1) in &boxes {
                let ids = tiles_for_region(&g, kind, level, la0 * d, la1 * d, lo0 * d, lo1 * d);
                let only: BTreeMap<u64, Tile> =
                    ids.iter().map(|id| (*id, all[id].clone())).collect();
                let mut points = vec![(la0, lo0), (la1, lo1), (la0, lo1), (la1, lo0)];
                for _ in 0..200 {
                    points.push((
                        la0 + (la1 - la0) * rng.next(),
                        lo0 + (lo1 - lo0) * rng.next(),
                    ));
                }
                for (lat, lon) in points {
                    let (lat, lon) = (lat * d, lon * d);
                    bilinear(&g, kind, level, lat, lon, 0, &only).unwrap_or_else(|e| {
                        panic!("level {level} box {la0} {la1} {lo0} {lo1}: {e}")
                    });
                    for id in g.bilinear_tiles(kind.id, level, lat, lon) {
                        assert!(ids.contains(&id));
                    }
                }
            }
        }
        // The full grid, level 4, a box at the north pole across 180
        // degrees: every stencil tile listed.
        let g = Grid::WATER;
        let ids = tiles_for_region(&g, &TIDES, 4, 89.0 * d, 90.0 * d, 179.5 * d, 180.5 * d);
        for _ in 0..2000 {
            let lat = 89.0 + rng.next();
            let lon = 179.5 + rng.next();
            for id in g.bilinear_tiles(TIDES.id, 4, lat * d, lon * d) {
                assert!(ids.contains(&id), "{lat} {lon}");
            }
        }
    }
}
