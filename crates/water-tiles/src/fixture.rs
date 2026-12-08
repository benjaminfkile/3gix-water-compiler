//! The synthetic world: every coarse kind at every sample of a grid, and a
//! small fine world of water on land ([`fine_world`]), never real data.
//!
//! Tests of this repository and of the modules built on it, and the timing
//! of `water-tiler synth`, use it. The world is made of smooth made-up
//! fields of latitude and longitude. Sea is where the land function of
//! [`land_function`] is not positive, so the world has a coast, and the
//! valid channels are 255 at sea and 0 on land (where a real cut fills in
//! values from the nearest sea). The world is a function of the sample's
//! place as a fraction of the grid, so a smaller grid of the same layout
//! shows the same world, coarser.
//!
//! The arithmetic is `+`, `-`, `*`, `/`, and `floor` on `f64`, so the world
//! is the same on every machine and natively and in WebAssembly.

use crate::coarse::{tide_channel, Kind, Tile, TileKey, CONSTITUENTS, VALID};
use crate::fine::{self, FineKey, FineTile, Stored};
use crate::grid::{Grid, TILE_SAMPLES, TILE_SIZE};

/// The most channels any kind has.
pub const MAX_CHANNELS: usize = 35;

/// A smooth periodic bump: `16 t^2 (1 - t)^2` of the fractional part of
/// `t`, 0 at whole numbers, 1 halfway between, with a continuous slope.
fn bump(t: f64) -> f64 {
    let f = t - t.floor();
    let g = f * (1.0 - f);
    16.0 * g * g
}

/// The land function at `u` (longitude, 0 at 180 degrees west to 1) and
/// `v` (colatitude, 0 at the north pole to 1 at the south pole): positive
/// on land, sea elsewhere.
pub fn land_function(u: f64, v: f64) -> f64 {
    let p = 2.0 * v - 1.0;
    let p2 = p * p;
    let p4 = p2 * p2;
    0.5 * bump(2.0 * u + 0.1) + 0.4 * bump(3.0 * u + 2.0 * v + 0.3) + 0.6 * p4 * p4 - 0.45
}

/// Whether the world is sea at `u`, `v` (see [`land_function`]).
pub fn is_sea(u: f64, v: f64) -> bool {
    land_function(u, v) <= 0.0
}

/// The SI values of every channel of `kind` at `u` (longitude, 0 at 180
/// degrees west to 1) and `v` (colatitude, 0 at the north pole to 1 at the
/// south pole), written to `out[..kind.channels.len()]`.
pub fn world_si(kind: &Kind, u: f64, v: f64, out: &mut [f64]) {
    let p = 2.0 * v - 1.0;
    let sea = is_sea(u, v);
    let valid = if sea { 1.0 } else { 0.0 };
    let geoid = 40.0 * bump(2.0 * u + 0.2) - 30.0 * p * p + 12.0 * bump(3.0 * v + u) - 10.0;
    match kind.id {
        1 => out[0] = geoid,
        2 => out[0] = geoid + 1.2 * bump(4.0 * u - v) - 0.6,
        3 => {
            for k in 0..CONSTITUENTS.len() {
                let kf = k as f64;
                let amplitude = 0.6 / (kf + 1.0) * (0.3 + bump(u * (kf / 3.0 + 1.0) + v));
                // A phase that turns smoothly with place, as a rational
                // point on the unit circle.
                let t = 2.0 * bump(u + 0.3 * kf * v + 0.1 * kf) - 1.0;
                let d = 1.0 + t * t;
                out[tide_channel(k, false)] = amplitude * (1.0 - t * t) / d;
                out[tide_channel(k, true)] = amplitude * 2.0 * t / d;
            }
            out[34] = valid;
        }
        4 => {
            // Chlorophyll 0.05 to 3 mg/m^3, as kg/m^3.
            out[0] = (0.05 + 2.95 * bump(3.0 * u + 2.0 * v) * bump(v)) * 1e-6;
            out[1] = 0.02 + 0.15 * bump(2.0 * u - v);
            out[2] = 0.0005 + 0.002 * bump(5.0 * u);
            out[3] = 0.001 + 0.004 * bump(4.0 * u + v);
            out[4] = 0.002 + 0.008 * bump(v + u);
            out[5] = valid;
        }
        5 => {
            // Made-up yearly terms of a signed amount, meters.
            out[0] = 1.2 * bump(2.0 * u + v) - 0.4;
            out[1] = 0.9 * bump(u + 2.0 * v) - 0.45;
            out[2] = 0.6 * bump(3.0 * u - v) - 0.3;
            out[3] = 0.2 * bump(u + v + 0.2) - 0.1;
            out[4] = 0.15 * bump(2.0 * u + 3.0 * v) - 0.07;
            out[5] = valid;
        }
        16..=27 => {
            // Made-up waves that change with the month.
            let m = f64::from(kind.id - 16) / 12.0;
            out[0] = 0.3 + 4.0 * bump(2.0 * u + v + m);
            out[1] = 3.0 + 9.0 * bump(u - 2.0 * v + 0.5 * m);
            // A direction that turns smoothly with place and month, a
            // rational point on the unit circle shortened by 0.9.
            let t = 2.0 * bump(u + v + m) - 1.0;
            let d = 1.0 + t * t;
            out[2] = 0.9 * (1.0 - t * t) / d;
            out[3] = 0.9 * 2.0 * t / d;
            out[4] = valid;
        }
        _ => unreachable!("every kind of the table has a world"),
    }
}

/// The stored values of every channel of `kind` at `u`, `v`: [`world_si`]
/// converted by [`crate::coarse::Channel::from_si`], with valid channels
/// exactly 0 or [`VALID`].
pub fn world(kind: &Kind, u: f64, v: f64, out: &mut [i32]) {
    let mut si = [0.0f64; MAX_CHANNELS];
    world_si(kind, u, v, &mut si);
    for (ch, c) in kind.channels.iter().enumerate() {
        out[ch] = if kind.valid == Some(ch) {
            if si[ch] > 0.5 {
                VALID
            } else {
                0
            }
        } else {
            c.from_si(si[ch])
        };
    }
}

/// The base level tile `(row, col)` of `kind` on `grid` (on
/// [`Grid::base_level`] of the kind's base level), filled with [`world`]
/// at each sample's center, with the lattice rules of [`crate::grid`]:
/// columns past 180 degrees wrap and rows past the south pole repeat the
/// last row that touches the globe.
pub fn base_tile(grid: &Grid, kind: &Kind, row: u32, col: u32) -> Tile {
    let level = grid.base_level(kind.base_level);
    let n = kind.channels.len();
    let scale = f64::from(1u32 << level);
    let mut values = vec![0i32; n * TILE_SAMPLES];
    let mut one = [0i32; MAX_CHANNELS];
    for i in 0..TILE_SIZE {
        let r = (row * TILE_SIZE + i).min(grid.data_rows(level) - 1);
        let v = ((f64::from(r) + 0.5) * scale / f64::from(grid.rows())).min(1.0);
        for j in 0..TILE_SIZE {
            let c = (col * TILE_SIZE + j) % grid.wrap_cols(level).max(1);
            let u = (f64::from(c) + 0.5) * scale / f64::from(grid.cols());
            world(kind, u, v, &mut one);
            let k = (i * TILE_SIZE + j) as usize;
            for ch in 0..n {
                values[ch * TILE_SAMPLES + k] = one[ch];
            }
        }
    }
    let key = TileKey {
        kind: kind.id,
        level,
        row,
        col,
    };
    Tile::from_values(key, &values).expect("a full tile of in-range values")
}

/// The level 0 fine tiles of the synthetic fine world's region, `(row,
/// col)`: latitudes 10 to 11 degrees, longitudes 20 to 21 degrees.
pub fn fine_region() -> Vec<(u32, u32)> {
    (316..320)
        .flat_map(|r| (800..804).map(move |c| (r, c)))
        .collect()
}

/// The synthetic fine world at `lat`, `lon` (degrees): inside the region of
/// [`fine_region`], sea west of 20.2 degrees, three made-up lakes at
/// different heights (one below sea level), and a river rising eastward
/// from the coast; land everywhere else. Surface heights are made up.
pub fn fine_world(lat: f64, lon: f64) -> Stored {
    if !(10.0..11.0).contains(&lat) || !(20.0..21.0).contains(&lon) {
        return Stored::default();
    }
    if lon < 20.2 {
        return Stored::OCEAN;
    }
    let water = |class: u8, surface: i32| Stored {
        class,
        fraction: 255,
        surface,
        depth: 0,
    };
    let lakes: [(f64, f64, f64, i32); 3] = [
        (10.5, 20.5, 0.1, 312_500),
        (10.25, 20.8, 0.05, 1_500_000),
        (10.8, 20.4, 0.03, -20_000),
    ];
    for (la, lo, r, surface) in lakes {
        let (dy, dx) = (lat - la, lon - lo);
        if dy * dy + dx * dx < r * r {
            return water(fine::class::LAKE, surface);
        }
    }
    let axis = 10.1 + 0.1 * (lon - 20.2);
    let d = lat - axis;
    if d * d < 0.003 * 0.003 {
        return water(
            fine::class::RIVER,
            (100_000.0 * (lon - 20.2)).floor() as i32,
        );
    }
    Stored::default()
}

/// The synthetic fine world's level 0 tile `(row, col)` on [`Grid::FINE`].
pub fn fine_tile(row: u32, col: u32) -> FineTile {
    fine_tile_on(&Grid::FINE, row, col)
}

/// The synthetic fine world's level 0 tile `(row, col)` on `g`, a fine grid
/// of the same layout as [`Grid::FINE`] (tiles of 960 samples, `rows / 180`
/// samples per degree).
pub fn fine_tile_on(g: &Grid, row: u32, col: u32) -> FineTile {
    let n = g.tile_size();
    let per_degree = f64::from(g.rows()) / 180.0;
    let mut samples = Vec::with_capacity(fine::FINE_TILE_SAMPLES);
    for i in 0..n {
        let lat = 90.0 - (f64::from(row * n + i) + 0.5) / per_degree;
        for j in 0..n {
            let lon = -180.0 + (f64::from(col * n + j) + 0.5) / per_degree;
            samples.push(fine_world(lat, lon));
        }
    }
    FineTile::from_samples(FineKey { level: 0, row, col }, &samples)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::coarse::KINDS;

    #[test]
    fn has_sea_land_and_smooth_fields() {
        let (mut sea, mut land) = (0, 0);
        let mut v = [0i32; MAX_CHANNELS];
        for i in 0..200 {
            for j in 0..400 {
                let (u, w) = ((f64::from(j) + 0.5) / 400.0, (f64::from(i) + 0.5) / 200.0);
                if is_sea(u, w) {
                    sea += 1;
                } else {
                    land += 1;
                }
                for kind in KINDS {
                    world(kind, u, w, &mut v);
                    if let Some(ch) = kind.valid {
                        assert_eq!(v[ch] == VALID, is_sea(u, w));
                    }
                    for (ch, c) in kind.channels.iter().enumerate() {
                        // Inside the type, never at its limits (no
                        // saturation in the made-up world).
                        assert!(v[ch] >= c.ty.min() && v[ch] <= c.ty.max());
                        if kind.valid != Some(ch) {
                            assert!(v[ch] > c.ty.min() && v[ch] < c.ty.max());
                        }
                    }
                }
            }
        }
        assert!(sea > 10_000 && land > 10_000, "{sea} {land}");
    }
}
