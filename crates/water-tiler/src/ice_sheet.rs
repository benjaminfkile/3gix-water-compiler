//! The two great ice sheets from BedMachine (W3a brief item 3, `plan.md`).
//!
//! BedMachine Antarctica and BedMachine Greenland are NetCDF4 files of the
//! ice and the ground under it on a polar stereographic grid:
//!
//! | | South ([`Sheet::South`]) | North ([`Sheet::North`]) |
//! |---|---|---|
//! | grid | 13333 x 13333, 500 m | 18346 rows x 10218 columns, 150 m |
//! | `x` (cell centers, ascending) | -3,333,000 to 3,333,000 | -652,925 to 879,625 |
//! | `y` (cell centers, descending) | 3,333,000 to -3,333,000 | -632,675 to -3,384,425 |
//! | projection | south, true scale at 71 S, central meridian 0 | north, true scale at 70 N, central meridian 45 W |
//!
//! Both on the WGS84 ellipsoid. Variables, each `(y, x)`: `mask` `i8` (0
//! ocean, 1 land without ice, 2 grounded ice, 3 floating ice; 4 in the
//! south is a lake under the ice, 4 in the north is land that is not part
//! of the sheet); `surface`, `thickness`, `bed`, `geoid` `f32` meters,
//! heights above the geoid the file carries; `firn` `f32` meters, south
//! only. -9999 is fill in every variable, whether or not the variable has
//! a fill attribute (some do not). `x` and `y` are `i32` meters, read from
//! the file and required to be evenly spaced. The projection is the one of
//! the sheet the caller names, not read from attributes.
//!
//! # Projection
//!
//! [`project`] is the ellipsoidal polar stereographic projection with a
//! standard parallel, on the ellipsoid and with the angles of a [`Polar`]
//! (the two sheets and the two grids of the sea ice record,
//! [`crate::sea_ice`]) (Snyder, Map Projections: A Working Manual, equations
//! 21-33, 21-34, 15-9, 14-15), the south one by the sign changes Snyder
//! gives. It uses only `+`, `-`, `*`, `/`, `sqrt`, and the core library's
//! deterministic `sin`, `cos`, and `exp`: the power in equation 15-9 is of
//! a ratio between 0.84 and 1, whose logarithm is the series of
//! `2 atanh((r - 1) / (r + 1))` ([`ln_near_one`]).
//!
//! # What is kept
//!
//! [`IceSheet::open`] keeps three arrays of the whole grid: the class of
//! each cell (`u8`), the top above the ellipsoid (`f32`, `surface + geoid`,
//! and in the south `+ firn`: the stored surface there has the air of the
//! firn taken out, and adding it back gives the real top), and the
//! thickness of what lies on the rock or the water (`f32`, `thickness`,
//! and in the south `+ firn`). That is 9 bytes a cell: about 1.6 GB for
//! the south (177.8 million cells) and 1.7 GB for the north (187.5 million
//! cells), besides one block of rows of each variable while reading. Cells
//! whose mask is 0 or 1 (or 4 in the north), or whose values are fill,
//! hold no ice.
//!
//! # Sampling
//!
//! [`IceSheet::sample`]: none outside the grid. The class comes from the
//! nearest cell: grounded ice (2, and 4 in the south) is
//! [`class::LAND_ICE`], floating ice (3) [`class::FLOATING_ICE`], and a
//! cell that holds no ice gives [`class::NONE`]. Top and thickness are
//! bilinear between the four cell centers around the point, over those of
//! the four that hold ice, their weights scaled to sum to 1.

use std::path::Path;

use gx_core::detmath;
use water_tiles::fine::class;

use crate::source::{nc, SourceError};

/// The WGS84 semi-major axis, meters.
pub const A: f64 = 6_378_137.0;

/// The WGS84 flattening.
pub const F: f64 = 1.0 / 298.257_223_563;

/// The value that marks a missing value in every variable.
pub const FILL: f32 = -9999.0;

/// Rows read at once while loading.
const BLOCK_ROWS: usize = 256;

/// Which ice sheet, and so which projection.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum Sheet {
    /// BedMachine Antarctica: south polar stereographic, true scale at
    /// 71 S, central meridian 0.
    South,
    /// BedMachine Greenland: north polar stereographic, true scale at
    /// 70 N, central meridian 45 W.
    North,
}

impl Sheet {
    /// The sheet of its name, `south` or `north`.
    pub fn parse(s: &str) -> Option<Sheet> {
        match s {
            "south" => Some(Sheet::South),
            "north" => Some(Sheet::North),
            _ => None,
        }
    }

    /// The projection of the sheet's grid.
    pub const fn projection(self) -> Polar {
        match self {
            Sheet::South => Polar::BEDMACHINE_SOUTH,
            Sheet::North => Polar::BEDMACHINE_NORTH,
        }
    }
}

/// A polar stereographic projection with a standard parallel: its
/// ellipsoid, its pole, and its two angles (module documentation,
/// projection).
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Polar {
    /// Semi-major axis of the ellipsoid, meters.
    pub a: f64,
    /// The square of the ellipsoid's eccentricity.
    pub e2: f64,
    /// Whether the projection is centered on the south pole.
    pub south: bool,
    /// The latitude of true scale, radians, as a positive angle from the
    /// equator toward the projection's pole.
    pub true_scale: f64,
    /// The central meridian, radians.
    pub central_meridian: f64,
}

/// The square of the WGS84 eccentricity, `F (2 - F)`.
const E2: f64 = F * (2.0 - F);

/// The semi-major axis of the ellipsoid of the NSIDC grids (Hughes 1980),
/// meters.
pub const NSIDC_A: f64 = 6_378_273.0;

/// The semi-minor axis of the ellipsoid of the NSIDC grids, meters.
pub const NSIDC_B: f64 = 6_356_889.449;

/// The square of the eccentricity of the NSIDC ellipsoid, `1 - b^2 / a^2`.
const NSIDC_E2: f64 = 1.0 - (NSIDC_B * NSIDC_B) / (NSIDC_A * NSIDC_A);

impl Polar {
    /// BedMachine Antarctica: WGS84, south, true scale at 71 S, central
    /// meridian 0.
    pub const BEDMACHINE_SOUTH: Polar = Polar {
        a: A,
        e2: E2,
        south: true,
        true_scale: 71.0 * DEG,
        central_meridian: 0.0,
    };

    /// BedMachine Greenland: WGS84, north, true scale at 70 N, central
    /// meridian 45 W.
    pub const BEDMACHINE_NORTH: Polar = Polar {
        a: A,
        e2: E2,
        south: false,
        true_scale: 70.0 * DEG,
        central_meridian: -45.0 * DEG,
    };

    /// The NSIDC north polar stereographic grid of the sea ice record: the
    /// Hughes 1980 ellipsoid (semi-major axis 6,378,273 m, semi-minor axis
    /// 6,356,889.449 m), true scale at 70 N, central meridian 45 W.
    pub const NSIDC_NORTH: Polar = Polar {
        a: NSIDC_A,
        e2: NSIDC_E2,
        south: false,
        true_scale: 70.0 * DEG,
        central_meridian: -45.0 * DEG,
    };

    /// The NSIDC south polar stereographic grid of the sea ice record: the
    /// same ellipsoid as [`Polar::NSIDC_NORTH`], true scale at 70 S, central
    /// meridian 0.
    pub const NSIDC_SOUTH: Polar = Polar {
        a: NSIDC_A,
        e2: NSIDC_E2,
        south: true,
        true_scale: 70.0 * DEG,
        central_meridian: 0.0,
    };
}

/// Radians per degree.
const DEG: f64 = std::f64::consts::PI / 180.0;

/// `ln r` for `r` near 1 (between 0.84 and 1 here): `2 atanh(z)` with
/// `z = (r - 1) / (r + 1)` by its series `2 (z + z^3/3 + z^5/5 + ...)`,
/// summed until the terms no longer change the sum (at most 40).
pub fn ln_near_one(r: f64) -> f64 {
    let z = (r - 1.0) / (r + 1.0);
    let z2 = z * z;
    let mut term = z;
    let mut sum = 0.0;
    for k in 0..40 {
        let next = sum + term / f64::from(2 * k + 1);
        if next == sum {
            break;
        }
        sum = next;
        term *= z2;
    }
    2.0 * sum
}

/// `t` of Snyder's equation 15-9 at latitude `phi` (radians, toward the
/// projection's pole): `tan(pi/4 - phi/2) / ((1 - e sin phi) / (1 + e sin
/// phi))^(e/2)`, the tangent written as `cos phi / (1 + sin phi)`.
fn t_of(phi: f64, e: f64) -> f64 {
    let (s, c) = (detmath::sin(phi), detmath::cos(phi));
    let es = e * s;
    let r = (1.0 - es) / (1.0 + es);
    (c / (1.0 + s)) / detmath::exp(0.5 * e * ln_near_one(r))
}

/// `m` of Snyder's equation 14-15: `cos phi / sqrt(1 - e^2 sin^2 phi)`.
fn m_of(phi: f64, e2: f64) -> f64 {
    let s = detmath::sin(phi);
    detmath::cos(phi) / (1.0 - e2 * s * s).sqrt()
}

/// The projected `(x, y)` in meters of geodetic latitude `lat` and
/// longitude `lon` (radians) by the projection `p` (module documentation,
/// projection). Latitude and longitude are used as given, on `p`'s
/// ellipsoid. A latitude at the other pole gives infinite coordinates.
pub fn project(p: &Polar, lat: f64, lon: f64) -> (f64, f64) {
    let e2 = p.e2;
    let e = e2.sqrt();
    let dl = lon - p.central_meridian;
    // Snyder: the south form is the north one with the signs of latitude,
    // longitude, x, and y changed.
    let (phi, dl) = if p.south { (-lat, -dl) } else { (lat, dl) };
    let pc = p.true_scale;
    let rho = p.a * m_of(pc, e2) * t_of(phi, e) / t_of(pc, e);
    let (x, y) = (rho * detmath::sin(dl), -rho * detmath::cos(dl));
    if p.south {
        (-x, -y)
    } else {
        (x, y)
    }
}

/// What lies at one place of an ice sheet's grid.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct IceSample {
    /// [`class::LAND_ICE`], [`class::FLOATING_ICE`], or [`class::NONE`]
    /// where the nearest cell holds no ice.
    pub class: u8,
    /// Height of the top of the ice above the WGS84 ellipsoid, meters (0
    /// with no ice).
    pub top: f64,
    /// Thickness of the ice, meters (0 with no ice).
    pub thickness: f64,
}

/// One ice sheet held in memory (module documentation).
#[derive(Clone, Debug)]
pub struct IceSheet {
    /// Which sheet.
    pub sheet: Sheet,
    /// Rows (`y`) of the grid.
    pub rows: usize,
    /// Columns (`x`) of the grid.
    pub cols: usize,
    /// `x` of the first column's center, meters.
    pub x0: f64,
    /// `y` of the first row's center, meters (the largest).
    pub y0: f64,
    /// Spacing of the cell centers, meters.
    pub step: f64,
    /// The class of each cell, row by row ([`class`]).
    pub class: Vec<u8>,
    /// The top above the ellipsoid of each cell, meters.
    pub top: Vec<f32>,
    /// The thickness of each cell, meters.
    pub thickness: Vec<f32>,
}

/// The evenly spaced coordinate `name` of `file`: its first value and its
/// step, required to be above 0 when `ascending`, below 0 otherwise.
fn axis(file: &hdf5::File, name: &str, ascending: bool) -> Result<(usize, f64, f64), SourceError> {
    let ds = file
        .dataset(name)
        .map_err(|e| SourceError(format!("{name}: {e}")))?;
    let v: Vec<i32> = ds.read_raw::<i32>()?;
    if v.len() < 2 {
        return Err(SourceError(format!("{name}: fewer than two values")));
    }
    let d = i64::from(v[1]) - i64::from(v[0]);
    if (d > 0) != ascending || d == 0 {
        return Err(SourceError(format!(
            "{name}: not {}",
            if ascending { "ascending" } else { "descending" }
        )));
    }
    if v.windows(2).any(|w| i64::from(w[1]) - i64::from(w[0]) != d) {
        return Err(SourceError(format!("{name}: not evenly spaced")));
    }
    Ok((v.len(), f64::from(v[0]), d as f64))
}

impl IceSheet {
    /// Reads the BedMachine file at `path` as `sheet` (module
    /// documentation).
    pub fn open(path: &Path, sheet: Sheet) -> Result<IceSheet, SourceError> {
        let file =
            hdf5::File::open(path).map_err(|e| SourceError(format!("{}: {e}", path.display())))?;
        let (cols, x0, dx) = axis(&file, "x", true)?;
        let (rows, y0, dy) = axis(&file, "y", false)?;
        if dx != -dy {
            return Err(SourceError(format!(
                "x and y are spaced {dx} and {} m",
                -dy
            )));
        }
        let shape = [rows, cols];
        let mask = nc::dataset(&file, "mask", &shape)?;
        let surface = nc::dataset(&file, "surface", &shape)?;
        let thick = nc::dataset(&file, "thickness", &shape)?;
        let geoid = nc::dataset(&file, "geoid", &shape)?;
        let firn = match sheet {
            Sheet::South => Some(nc::dataset(&file, "firn", &shape)?),
            Sheet::North => None,
        };
        let n = rows * cols;
        let mut out = IceSheet {
            sheet,
            rows,
            cols,
            x0,
            y0,
            step: dx,
            class: Vec::with_capacity(n),
            top: Vec::with_capacity(n),
            thickness: Vec::with_capacity(n),
        };
        let mut start = 0;
        while start < rows {
            let count = BLOCK_ROWS.min(rows - start);
            let m: Vec<i8> = nc::rows(&mask, start, count)?;
            let s: Vec<f32> = nc::rows(&surface, start, count)?;
            let t: Vec<f32> = nc::rows(&thick, start, count)?;
            let g: Vec<f32> = nc::rows(&geoid, start, count)?;
            let f: Option<Vec<f32>> = match &firn {
                Some(ds) => Some(nc::rows(ds, start, count)?),
                None => None,
            };
            for i in 0..m.len() {
                let firn = f.as_ref().map_or(0.0, |f| f[i]);
                let fill = [s[i], t[i], g[i], firn].contains(&FILL);
                let c = match (m[i], sheet) {
                    _ if fill => class::NONE,
                    (2, _) | (4, Sheet::South) => class::LAND_ICE,
                    (3, _) => class::FLOATING_ICE,
                    _ => class::NONE,
                };
                out.class.push(c);
                if c == class::NONE {
                    out.top.push(0.0);
                    out.thickness.push(0.0);
                } else {
                    out.top.push(s[i] + g[i] + firn);
                    out.thickness.push(t[i] + firn);
                }
            }
            start += count;
        }
        Ok(out)
    }

    /// What lies at latitude `lat` and longitude `lon` (radians), or `None`
    /// outside the grid (module documentation, sampling).
    pub fn sample(&self, lat: f64, lon: f64) -> Option<IceSample> {
        let (x, y) = project(&self.sheet.projection(), lat, lon);
        // Fractional column and row of the cell centers.
        let fx = (x - self.x0) / self.step;
        let fy = (self.y0 - y) / self.step;
        let (nr, nc) = ((fy + 0.5).floor(), (fx + 0.5).floor());
        if !(nr >= 0.0 && nc >= 0.0 && nr < self.rows as f64 && nc < self.cols as f64) {
            return None;
        }
        let nearest = nr as usize * self.cols + nc as usize;
        let c = self.class[nearest];
        if c == class::NONE {
            return Some(IceSample {
                class: class::NONE,
                top: 0.0,
                thickness: 0.0,
            });
        }
        let (r0, c0) = (fy.floor(), fx.floor());
        let (ty, tx) = (fy - r0, fx - c0);
        let (mut w_sum, mut top, mut thick) = (0.0f64, 0.0f64, 0.0f64);
        for (i, wy) in [(0.0, 1.0 - ty), (1.0, ty)] {
            for (j, wx) in [(0.0, 1.0 - tx), (1.0, tx)] {
                let (r, cc) = (r0 + i, c0 + j);
                if r < 0.0 || cc < 0.0 || r >= self.rows as f64 || cc >= self.cols as f64 {
                    continue;
                }
                let k = r as usize * self.cols + cc as usize;
                if self.class[k] == class::NONE {
                    continue;
                }
                let w = wy * wx;
                w_sum += w;
                top += w * f64::from(self.top[k]);
                thick += w * f64::from(self.thickness[k]);
            }
        }
        if w_sum <= 0.0 {
            // At the nearest cell's center exactly: its own values.
            return Some(IceSample {
                class: c,
                top: f64::from(self.top[nearest]),
                thickness: f64::from(self.thickness[nearest]),
            });
        }
        Some(IceSample {
            class: c,
            top: top / w_sum,
            thickness: thick / w_sum,
        })
    }
}

/// The distance from the pole in meters on the grid of `sheet` at
/// `phi` degrees from the equator toward the sheet's pole.
fn rho_at(sheet: Sheet, phi: f64) -> f64 {
    let lat = match sheet {
        Sheet::North => phi * DEG,
        Sheet::South => -phi * DEG,
    };
    let (x, y) = project(&sheet.projection(), lat, 0.0);
    (x * x + y * y).sqrt()
}

/// The latitude in degrees from the equator toward the pole of `sheet`
/// whose distance from the pole on its grid is `rho` meters, by bisection
/// (60 halvings of 90 degrees).
fn latitude_at(sheet: Sheet, rho: f64) -> f64 {
    let (mut lo, mut hi) = (0.0f64, 90.0f64);
    for _ in 0..60 {
        let mid = 0.5 * (lo + hi);
        if rho_at(sheet, mid) > rho {
            lo = mid;
        } else {
            hi = mid;
        }
    }
    0.5 * (lo + hi)
}

/// The latitudes in degrees, `(south, north)`, between which the cells of
/// a grid of `sheet` lie: `rows` by `cols` cells of `step` meters whose
/// first center is at `(x0, y0)` (`x` ascending, `y` descending), each cell
/// reaching half a step past its center. The farthest place from the pole
/// is a corner of the grid, the nearest the place of the grid nearest the
/// pole (the pole itself when the grid holds it).
pub fn reach(sheet: Sheet, x0: f64, y0: f64, step: f64, rows: usize, cols: usize) -> (f64, f64) {
    let (xa, xb) = (x0 - 0.5 * step, x0 + (cols as f64 - 0.5) * step);
    let (ya, yb) = (y0 - (rows as f64 - 0.5) * step, y0 + 0.5 * step);
    let far = [xa * xa, xb * xb].iter().fold(0.0f64, |m, &v| m.max(v))
        + [ya * ya, yb * yb].iter().fold(0.0f64, |m, &v| m.max(v));
    let near_x = 0.0f64.clamp(xa, xb);
    let near_y = 0.0f64.clamp(ya, yb);
    let (low, high) = (
        latitude_at(sheet, far.sqrt()),
        latitude_at(sheet, (near_x * near_x + near_y * near_y).sqrt()),
    );
    match sheet {
        Sheet::North => (low, high),
        Sheet::South => (-high, -low),
    }
}

/// The latitudes in degrees, `(south, north)`, the grid of the BedMachine
/// file at `path` read as `sheet` reaches ([`reach`]), from its `x` and `y`
/// alone.
pub fn file_reach(path: &Path, sheet: Sheet) -> Result<(f64, f64), SourceError> {
    let file =
        hdf5::File::open(path).map_err(|e| SourceError(format!("{}: {e}", path.display())))?;
    let (cols, x0, step) = axis(&file, "x", true)?;
    let (rows, y0, _) = axis(&file, "y", false)?;
    Ok(reach(sheet, x0, y0, step, rows, cols))
}

impl IceSheet {
    /// The latitudes in degrees, `(south, north)`, its grid reaches
    /// ([`reach`]).
    pub fn reach(&self) -> (f64, f64) {
        reach(
            self.sheet, self.x0, self.y0, self.step, self.rows, self.cols,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ln_series() {
        for r in [0.84, 0.9, 0.95, 0.999, 1.0] {
            assert!((ln_near_one(r) - f64::ln(r)).abs() < 1e-15, "{r}");
        }
    }

    #[test]
    fn reach_of_the_real_grids() {
        let (s0, s1) = reach(
            Sheet::South,
            -3_333_000.0,
            3_333_000.0,
            500.0,
            13_333,
            13_333,
        );
        assert!((s0 + 90.0).abs() < 1e-9, "{s0}");
        // The corners, 4714 km from the pole.
        assert!((s1 + 48.46).abs() < 0.01, "{s1}");
        let (n0, n1) = reach(Sheet::North, -652_925.0, -632_675.0, 150.0, 18_346, 10_218);
        assert!((n0 - 58.504).abs() < 0.01, "{n0}");
        assert!((n1 - 84.165).abs() < 0.01, "{n1}");
    }
}
