//! Sea ice terms from the NOAA/NSIDC climate data record of sea ice
//! concentration: `water-tiler sea-ice NORTH_FILE SOUTH_FILE OUT` (kind 5,
//! [`water_tiles::coarse::SEA_ICE`]). W3c brief items 2, 3, and 5;
//! `plan.md`, layers (`ice` carries the yearly terms of sea ice) and
//! measured and estimated (concentration measured, thickness estimated).
//!
//! # The files
//!
//! Version 6, monthly, one NetCDF4 file per hemisphere ([`Layout`]):
//! `x` and `y` the cell centers in meters (`y` descending) on a polar
//! stereographic grid of 25 km cells ([`Polar::NSIDC_NORTH`],
//! [`Polar::NSIDC_SOUTH`]); `time` days since 1970-01-01, the first day of
//! each month; `cdr_seaice_conc_monthly` `(time, y, x)` `u8`, concentration
//! `value * 0.01`, 255 where there is no value (its `scale_factor` and
//! `_FillValue`, where present, must be 0.01 and 255; a value above 100 is
//! taken as no value too); in group `cdr_supplementary`,
//! `surface_type_mask` `(time, y, x)` in the real files, of which the last
//! month's is used, or `(y, x)` ([`mask`]).
//!
//! # The signed amount
//!
//! For each ocean cell and each calendar month, `C_m` is the mean
//! concentration over the years [`FIRST_YEAR`] to [`LAST_YEAR`], months
//! without a value skipped (integer sums, so the mean is exact and the same
//! everywhere). The pole hole is 1 in every month. Other cells hold
//! nothing, and an ocean cell with no value in some calendar month holds
//! nothing either. The signed amount in meters is `g_m = H (C_m - 0.15) /
//! 0.85` ([`signed_amount`]): positive above the 15 percent that marks the
//! edge of the ice by convention, negative below, so its zero crossing in
//! time is when the ice comes and goes. `H` ([`Layout::full`]) is the
//! thickness the estimate gives full cover: 2 m in the north, 1 m in the
//! south. It is an estimate of typical ice, not a measurement.
//!
//! # The terms
//!
//! [`Fit`]: `g(t) = mean + a1 cos(w1 t) + b1 sin(w1 t) + a2 cos(w2 t) +
//! b2 sin(w2 t)` fitted to the twelve `g_m` by least squares, `t` the Unix
//! time in seconds of the middle of each month of [`FIT_YEAR`], `w1` and
//! `w2` the yearly and half yearly rates of
//! [`water_tiles::coarse::sea_ice`]. The normal equations are the same for
//! every cell and are solved once.
//!
//! # Cutting
//!
//! [`cut_tile`]: a base level sample north of the equator reads the north
//! grid, south of it the south grid, bilinear between the four cell centers
//! around its projected place over those that hold terms, the weights
//! scaled to sum to 1. A sample is not valid (all channels 0) where none of
//! the four holds terms, outside the grid (more than half a cell past its
//! outer centers), and on the equator. Arithmetic is `+`, `-`, `*`, `/`,
//! `sqrt`, `floor`, and the core library's deterministic `sin`, `cos`, and
//! `exp`, so a cut gives the same bytes on every machine and thread count.

use std::path::Path;

use gx_core::detmath;
use water_tiles::coarse::{sea_ice, SEA_ICE, VALID};
use water_tiles::grid::{TILE_SAMPLES, TILE_SIZE};
use water_tiles::{Grid, Tile, TileKey};

use crate::ice_sheet::{project, Polar};
use crate::pyramid::write_base_tiles;
use crate::source::{nc, Region, SourceError};

/// The first year averaged.
pub const FIRST_YEAR: i64 = 1991;

/// The last year averaged.
pub const LAST_YEAR: i64 = 2020;

/// The year whose month middles are the times of the fit: the middle of the
/// years averaged.
pub const FIT_YEAR: i64 = 2005;

/// The concentration that marks the edge of the ice by convention.
pub const EDGE: f64 = 0.15;

/// The stored value of a concentration where there is no value.
pub const FILL: u8 = 255;

/// The name of the concentration variable.
pub const CONCENTRATION: &str = "cdr_seaice_conc_monthly";

/// The group of the surface type mask.
pub const SUPPLEMENTARY: &str = "cdr_supplementary";

/// The name of the surface type mask in [`SUPPLEMENTARY`].
pub const SURFACE_TYPE: &str = "surface_type_mask";

/// Values of the surface type mask.
pub mod mask {
    /// Ocean: the mean concentration of each month.
    pub const OCEAN: u8 = 50;
    /// Lake: nothing.
    pub const LAKE: u8 = 75;
    /// The hole around the pole the instrument does not see (north only):
    /// full cover in every month.
    pub const POLE_HOLE: u8 = 100;
    /// Coast: nothing.
    pub const COAST: u8 = 200;
    /// Land: nothing.
    pub const LAND: u8 = 250;
}

/// The grid of one hemisphere's file.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Layout {
    /// Rows (`y`).
    pub rows: usize,
    /// Columns (`x`).
    pub cols: usize,
    /// `x` of the first column's center, meters.
    pub x0: f64,
    /// `y` of the first row's center, meters (the largest).
    pub y0: f64,
    /// Spacing of the cell centers, meters.
    pub step: f64,
    /// The projection.
    pub polar: Polar,
    /// `H`: the thickness the estimate gives full cover, meters.
    pub full: f64,
}

impl Layout {
    /// The north grid: 448 rows by 304 columns of 25 km, `x` from
    /// -3,837,500 m, `y` from 5,837,500 m down; full cover 2 m.
    pub const NORTH: Layout = Layout {
        rows: 448,
        cols: 304,
        x0: -3_837_500.0,
        y0: 5_837_500.0,
        step: 25_000.0,
        polar: Polar::NSIDC_NORTH,
        full: 2.0,
    };

    /// The south grid: 332 rows by 316 columns of 25 km, `x` from
    /// -3,937,500 m, `y` from 4,337,500 m down; full cover 1 m.
    pub const SOUTH: Layout = Layout {
        rows: 332,
        cols: 316,
        x0: -3_937_500.0,
        y0: 4_337_500.0,
        step: 25_000.0,
        polar: Polar::NSIDC_SOUTH,
        full: 1.0,
    };
}

/// Days from 1970-01-01 to the first day of month `month` (1 to 12) of
/// `year`, proleptic Gregorian.
pub fn days_from_civil(year: i64, month: u32) -> i64 {
    let y = if month <= 2 { year - 1 } else { year };
    let era = y.div_euclid(400);
    let yoe = y - era * 400;
    let m = i64::from(month);
    let mp = if m > 2 { m - 3 } else { m + 9 };
    let doy = (153 * mp + 2) / 5;
    let doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
    era * 146_097 + doe - 719_468
}

/// The year and month (1 to 12) of the day `days` from 1970-01-01.
pub fn civil_from_days(days: i64) -> (i64, u32) {
    let z = days + 719_468;
    let era = z.div_euclid(146_097);
    let doe = z - era * 146_097;
    let yoe = (doe - doe / 1460 + doe / 36_524 - doe / 146_096) / 365;
    let doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
    let mp = (5 * doy + 2) / 153;
    let m = if mp < 10 { mp + 3 } else { mp - 9 };
    let y = yoe + era * 400 + i64::from(m <= 2);
    (y, m as u32)
}

/// The Unix time in seconds of the middle of month `month` (1 to 12) of
/// `year`: halfway between its first instant and the next month's.
pub fn month_middle(year: i64, month: u32) -> f64 {
    let start = days_from_civil(year, month);
    let end = if month == 12 {
        days_from_civil(year + 1, 1)
    } else {
        days_from_civil(year, month + 1)
    };
    (start + end) as f64 * 86_400.0 / 2.0
}

/// The signed amount in meters of a mean concentration `c` (0 to 1) with
/// full cover thickness `full` (module documentation, the signed amount).
pub fn signed_amount(c: f64, full: f64) -> f64 {
    full * (c - EDGE) / (1.0 - EDGE)
}

/// The five basis values `[1, cos w1 t, sin w1 t, cos w2 t, sin w2 t]` at
/// Unix time `t` seconds.
pub fn basis(t: f64) -> [f64; 5] {
    let w1 = sea_ice::radians_per_second(sea_ice::W1_DEGREES_PER_HOUR);
    let w2 = sea_ice::radians_per_second(sea_ice::W2_DEGREES_PER_HOUR);
    [
        1.0,
        detmath::cos(w1 * t),
        detmath::sin(w1 * t),
        detmath::cos(w2 * t),
        detmath::sin(w2 * t),
    ]
}

/// `g(t)` of the terms `[mean, a1, b1, a2, b2]` at Unix time `t` seconds.
pub fn evaluate(terms: &[f64; 5], t: f64) -> f64 {
    let b = basis(t);
    (0..5).map(|k| terms[k] * b[k]).sum()
}

/// The least squares fit of the terms to twelve monthly values (module
/// documentation, the terms): the five by twelve matrix that takes the
/// values to the terms, `(B^T B)^-1 B^T` of the basis `B` at the month
/// middles of [`FIT_YEAR`].
#[derive(Clone, Debug, PartialEq)]
pub struct Fit {
    /// Row `k` gives term `k` as a weighted sum of the twelve values.
    pub weights: [[f64; 12]; 5],
}

impl Default for Fit {
    fn default() -> Self {
        Fit::new()
    }
}

impl Fit {
    /// Solves the normal equations once, by Gauss-Jordan elimination with
    /// partial pivoting.
    pub fn new() -> Fit {
        let rows: Vec<[f64; 5]> = (1..=12).map(|m| basis(month_middle(FIT_YEAR, m))).collect();
        // [B^T B | B^T], five rows of 5 + 12.
        let mut a = [[0.0f64; 17]; 5];
        for (i, ai) in a.iter_mut().enumerate() {
            for j in 0..5 {
                ai[j] = rows.iter().map(|r| r[i] * r[j]).sum();
            }
            for (m, r) in rows.iter().enumerate() {
                ai[5 + m] = r[i];
            }
        }
        for col in 0..5 {
            let mut p = col;
            for r in col + 1..5 {
                if a[r][col].abs() > a[p][col].abs() {
                    p = r;
                }
            }
            a.swap(col, p);
            let d = a[col][col];
            for v in a[col].iter_mut() {
                *v /= d;
            }
            for r in 0..5 {
                if r != col {
                    let f = a[r][col];
                    if f != 0.0 {
                        let pivot = a[col];
                        for (v, pv) in a[r].iter_mut().zip(pivot) {
                            *v -= f * pv;
                        }
                    }
                }
            }
        }
        let mut weights = [[0.0; 12]; 5];
        for (w, ai) in weights.iter_mut().zip(a) {
            w.copy_from_slice(&ai[5..]);
        }
        Fit { weights }
    }

    /// The terms `[mean, a1, b1, a2, b2]` of the twelve monthly values
    /// `g` (January first).
    pub fn terms(&self, g: &[f64; 12]) -> [f64; 5] {
        let mut out = [0.0; 5];
        for (o, w) in out.iter_mut().zip(&self.weights) {
            *o = w.iter().zip(g).map(|(a, b)| a * b).sum();
        }
        out
    }
}

/// The monthly sums of one hemisphere's concentrations over the years
/// averaged, per cell: integer percent sums and counts, so the means do
/// not depend on the order of the months.
#[derive(Clone, Debug, PartialEq)]
pub struct MonthSums {
    /// The surface type mask, row by row.
    pub mask: Vec<u8>,
    /// For each cell, the sum of its values in each calendar month.
    pub sum: Vec<[u32; 12]>,
    /// For each cell, how many values it had in each calendar month.
    pub count: Vec<[u32; 12]>,
}

impl MonthSums {
    /// Empty sums over the cells of `mask`.
    pub fn new(mask: Vec<u8>) -> MonthSums {
        let n = mask.len();
        MonthSums {
            mask,
            sum: vec![[0; 12]; n],
            count: vec![[0; 12]; n],
        }
    }

    /// Adds the stored concentrations `values` (one per cell, percent) of
    /// a month of calendar month `month` (1 to 12), for the ocean cells, a
    /// value of [`FILL`] or above 100 skipped.
    pub fn add(&mut self, month: u32, values: &[u8]) {
        let m = month as usize - 1;
        for (i, &v) in values.iter().enumerate() {
            if self.mask[i] == mask::OCEAN && v <= 100 {
                self.sum[i][m] += u32::from(v);
                self.count[i][m] += 1;
            }
        }
    }

    /// The mean concentrations `C_m` (0 to 1) of cell `i`, or `None` where
    /// it holds nothing (module documentation, the signed amount).
    pub fn means(&self, i: usize) -> Option<[f64; 12]> {
        match self.mask[i] {
            mask::POLE_HOLE => Some([1.0; 12]),
            mask::OCEAN if self.count[i].iter().all(|&c| c > 0) => {
                let mut out = [0.0; 12];
                for (m, o) in out.iter_mut().enumerate() {
                    *o = f64::from(self.sum[i][m]) / f64::from(self.count[i][m]) * 0.01;
                }
                Some(out)
            }
            _ => None,
        }
    }
}

/// One hemisphere's terms in memory, on its grid.
#[derive(Clone, Debug, PartialEq)]
pub struct SeaIceGrid {
    /// The grid.
    pub layout: Layout,
    /// The terms `[mean, a1, b1, a2, b2]` of each cell in meters, row by
    /// row, or `None` where the cell holds nothing.
    pub terms: Vec<Option<[f64; 5]>>,
}

impl SeaIceGrid {
    /// The terms of every cell of `sums` on `layout` (module documentation,
    /// the signed amount and the terms).
    pub fn from_sums(layout: Layout, sums: &MonthSums, fit: &Fit) -> SeaIceGrid {
        let terms = (0..sums.mask.len())
            .map(|i| {
                sums.means(i).map(|c| {
                    let g = c.map(|c| signed_amount(c, layout.full));
                    fit.terms(&g)
                })
            })
            .collect();
        SeaIceGrid { layout, terms }
    }

    /// The terms at latitude `lat` and longitude `lon` (radians), bilinear
    /// over the cells that hold terms, or `None` (module documentation,
    /// cutting).
    pub fn sample(&self, lat: f64, lon: f64) -> Option<[f64; 5]> {
        let l = &self.layout;
        let (x, y) = project(&l.polar, lat, lon);
        let fx = (x - l.x0) / l.step;
        let fy = (l.y0 - y) / l.step;
        let (rows, cols) = (l.rows as f64, l.cols as f64);
        if !(fx >= -0.5 && fy >= -0.5 && fx <= cols - 0.5 && fy <= rows - 0.5) {
            return None;
        }
        let (r0, c0) = (fy.floor(), fx.floor());
        let (ty, tx) = (fy - r0, fx - c0);
        let mut w_sum = 0.0f64;
        let mut acc = [0.0f64; 5];
        for (i, wy) in [(0.0, 1.0 - ty), (1.0, ty)] {
            for (j, wx) in [(0.0, 1.0 - tx), (1.0, tx)] {
                let (r, c) = (r0 + i, c0 + j);
                if r < 0.0 || c < 0.0 || r >= rows || c >= cols {
                    continue;
                }
                let Some(t) = self.terms[r as usize * l.cols + c as usize] else {
                    continue;
                };
                let w = wy * wx;
                if w <= 0.0 {
                    continue;
                }
                w_sum += w;
                for (a, v) in acc.iter_mut().zip(t) {
                    *a += w * v;
                }
            }
        }
        if w_sum <= 0.0 {
            return None;
        }
        Some(acc.map(|a| a / w_sum))
    }
}

/// The evenly spaced coordinate `name` of `file`, required to have `len`
/// values from `first` to `last` meters within a meter and spaced `step`
/// apart within a millimeter.
fn axis(
    file: &hdf5::File,
    name: &str,
    len: usize,
    first: f64,
    step: f64,
) -> Result<(), SourceError> {
    let v: Vec<f64> = nc::dataset(file, name, &[len])?.read_raw::<f64>()?;
    for (i, &x) in v.iter().enumerate() {
        let want = first + i as f64 * step;
        if (x - want).abs() > 1.0 {
            return Err(SourceError(format!(
                "{name}: value {i} is {x}, expected {want}"
            )));
        }
    }
    Ok(())
}

/// Reads one hemisphere's file at `path` against `layout` (module
/// documentation, the files) and fits the terms of every cell.
pub fn read(path: &Path, layout: Layout) -> Result<SeaIceGrid, SourceError> {
    let what = path.display().to_string();
    let ctx = |e: SourceError| SourceError(format!("{what}: {e}"));
    let file = hdf5::File::open(path).map_err(|e| SourceError(format!("{what}: {e}")))?;
    let (rows, cols) = (layout.rows, layout.cols);
    axis(&file, "x", cols, layout.x0, layout.step).map_err(ctx)?;
    axis(&file, "y", rows, layout.y0, -layout.step).map_err(ctx)?;
    let time = file
        .dataset("time")
        .map_err(|e| SourceError(format!("{what}: time: {e}")))?;
    let days: Vec<f64> = time.read_raw::<f64>().map_err(SourceError::from)?;
    let conc = nc::dataset(&file, CONCENTRATION, &[days.len(), rows, cols]).map_err(ctx)?;
    if !conc.dtype()?.is::<u8>() {
        return Err(SourceError(format!(
            "{what}: {CONCENTRATION}: not an unsigned 8 bit integer"
        )));
    }
    nc::require_attr_if_any(&conc, &what, "scale_factor", 0.01)?;
    nc::require_attr_if_any(&conc, &what, "_FillValue", f64::from(FILL))?;
    let group = file
        .group(SUPPLEMENTARY)
        .map_err(|e| SourceError(format!("{what}: {SUPPLEMENTARY}: {e}")))?;
    let m = group
        .dataset(SURFACE_TYPE)
        .map_err(|e| SourceError(format!("{what}: {SURFACE_TYPE}: {e}")))?;
    // The real files carry one mask a month (the hole around the pole
    // shrank as instruments changed); a file may also carry one mask. With
    // one a month the last is used: the smallest hole, so every cell that
    // was ever seen is averaged over the months it was seen.
    let shape = m.shape();
    let mask: Vec<u8> = if shape == [rows, cols] {
        m.read_raw::<u8>()?
    } else if shape == [days.len(), rows, cols] && !days.is_empty() {
        let t = days.len() - 1;
        let a = m.read_slice::<u8, _, ndarray::Ix3>((t..t + 1, .., ..))?;
        a.as_standard_layout().iter().copied().collect()
    } else {
        return Err(SourceError(format!(
            "{what}: {SURFACE_TYPE}: shape {shape:?}, expected {:?} or one a month",
            [rows, cols]
        )));
    };
    let mut sums = MonthSums::new(mask);
    for (t, &d) in days.iter().enumerate() {
        if !d.is_finite() {
            return Err(SourceError(format!("{what}: time {t} is not a number")));
        }
        let (year, month) = civil_from_days(d.floor() as i64);
        if !(FIRST_YEAR..=LAST_YEAR).contains(&year) {
            continue;
        }
        let a = conc.read_slice::<u8, _, ndarray::Ix3>((t..t + 1, .., ..))?;
        let v: Vec<u8> = a.as_standard_layout().iter().copied().collect();
        sums.add(month, &v);
    }
    Ok(SeaIceGrid::from_sums(layout, &sums, &Fit::new()))
}

/// The tile `(row, col)` of [`SEA_ICE`]'s base level on `grid`, sampled
/// from `north` and `south` (module documentation, cutting).
pub fn cut_tile(grid: &Grid, north: &SeaIceGrid, south: &SeaIceGrid, row: u32, col: u32) -> Tile {
    let kind = &SEA_ICE;
    let level = grid.base_level(kind.base_level);
    let mut values = vec![0i32; kind.channels.len() * TILE_SAMPLES];
    let (data_rows, wrap) = (grid.data_rows(level), grid.wrap_cols(level).max(1));
    for i in 0..TILE_SIZE {
        let r = (row * TILE_SIZE + i).min(data_rows - 1);
        for j in 0..TILE_SIZE {
            let c = (col * TILE_SIZE + j) % wrap;
            let (lat, lon) = grid.center(level, r, c);
            let terms = if lat > 0.0 {
                north.sample(lat, lon)
            } else if lat < 0.0 {
                south.sample(lat, lon)
            } else {
                None
            };
            let at = (i * TILE_SIZE + j) as usize;
            if let Some(t) = terms {
                for (ch, v) in t.iter().enumerate() {
                    values[ch * TILE_SAMPLES + at] = kind.channels[ch].from_si(*v);
                }
                values[sea_ice::VALID * TILE_SAMPLES + at] = VALID;
            }
        }
    }
    let key = TileKey {
        kind: kind.id,
        level,
        row,
        col,
    };
    Tile::from_values(key, &values).expect("values are saturated to their channels")
}

/// Writes the base level tiles of [`SEA_ICE`] on `grid` from `north` and
/// `south`: every one, or only those touching `region`. Tiles already on
/// disk with the right bytes are not written again. Returns tiles written
/// and already present.
pub fn cut(
    out: &Path,
    grid: Grid,
    north: &SeaIceGrid,
    south: &SeaIceGrid,
    region: Option<&Region>,
    threads: usize,
) -> Result<(u64, u64), SourceError> {
    let level = grid.base_level(SEA_ICE.base_level);
    Ok(write_base_tiles(
        out,
        grid,
        &SEA_ICE,
        threads,
        |row, col| region.is_none_or(|b| b.touches(&grid, level, row, col)),
        |row, col| cut_tile(&grid, north, south, row, col),
    )?)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn calendar() {
        assert_eq!(days_from_civil(1970, 1), 0);
        assert_eq!(days_from_civil(2000, 3), 11_017);
        for d in [-1000i64, 0, 59, 11_016, 11_017, 20_000] {
            let (y, m) = civil_from_days(d);
            assert!(days_from_civil(y, m) <= d);
            let next = if m == 12 {
                days_from_civil(y + 1, 1)
            } else {
                days_from_civil(y, m + 1)
            };
            assert!(d < next);
        }
        // January 2005: 31 days from 1104537600 s.
        assert_eq!(month_middle(2005, 1), 1_104_537_600.0 + 15.5 * 86_400.0);
    }
}
