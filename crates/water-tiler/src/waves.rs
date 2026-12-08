//! The mean waves of each month from ERA5: `water-tiler waves FILE OUT`
//! (kinds 16 to 27, [`water_tiles::coarse::WAVES`]). W8 brief items 1 and
//! 2; `plan.md`, layers (`waves`, an overlay that carries agitation for the
//! sheet `water`) and decision 10.
//!
//! # The file
//!
//! ERA5 wave fields reduced in session to twelve mean months, one NetCDF4
//! file ([`read`]): dimensions `month` 12, `latitude` (`f64`, 90 to -90 by
//! a fixed step), `longitude` (`f64`, 0 to 360 less a step, by the same
//! step), 721 and 1440 at 0.25 degrees in the real file. Variables
//! `(month, latitude, longitude)`, `f32`, NaN where there is no value
//! (land, and sea under ice in that month): `swh` the mean significant
//! wave height in meters, `mwp` the mean wave period in seconds, `east`
//! and `north` the mean, weighted by height squared, of the unit vector of
//! the direction the waves travel toward. `count` (`i32`, hours averaged)
//! is not read.
//!
//! # Cutting
//!
//! [`cut_tile`]: a base level sample of the month's kind is bilinear
//! between the four cell centers around it over those that have a value in
//! that month (all four variables), the weights scaled to sum to 1,
//! wrapping in longitude. It is not valid (every channel 0) where none of
//! the four has a value. Coarser levels are the pyramid's rule for a kind
//! with a valid channel ([`crate::pyramid::finish`]). Arithmetic is `+`,
//! `-`, `*`, `/`, and `floor`, so a cut gives the same bytes on every
//! machine and thread count.

use std::f64::consts::PI;
use std::path::Path;

use water_tiles::coarse::{waves, VALID, WAVES};
use water_tiles::grid::{TILE_SAMPLES, TILE_SIZE};
use water_tiles::{Grid, Tile, TileKey};

use crate::pyramid::write_base_tiles;
use crate::source::{nc, Region, SourceError};

/// Months in the file.
pub const MONTHS: usize = 12;

/// The variables read, in the order of the kinds' channels.
pub const VARIABLES: [&str; 4] = ["swh", "mwp", "east", "north"];

/// One month of the file in memory: each variable of [`VARIABLES`] row by
/// row from the north, columns from longitude 0 eastward.
#[derive(Clone, Debug, PartialEq)]
pub struct WaveMonth {
    /// Rows, from latitude 90 to -90.
    pub rows: usize,
    /// Columns, from longitude 0 eastward round the globe.
    pub cols: usize,
    /// The values of [`VARIABLES`], `rows * cols` each.
    pub values: [Vec<f32>; 4],
}

impl WaveMonth {
    /// The grid step, degrees: `180 / (rows - 1)`.
    pub fn step(&self) -> f64 {
        180.0 / (self.rows as f64 - 1.0)
    }

    /// The four values at cell `(r, c)`, or `None` where one has no value.
    pub fn cell(&self, r: usize, c: usize) -> Option<[f64; 4]> {
        let i = r * self.cols + c;
        let v = self.values.each_ref().map(|a| a[i]);
        if v.iter().all(|x| x.is_finite()) {
            Some(v.map(f64::from))
        } else {
            None
        }
    }

    /// The values of [`VARIABLES`] at latitude `lat` and longitude `lon`
    /// (radians), bilinear over the cells that have a value, or `None`
    /// (module documentation, cutting).
    pub fn sample(&self, lat: f64, lon: f64) -> Option<[f64; 4]> {
        let step = self.step();
        let fy = (90.0 - lat * (180.0 / PI)) / step;
        let fx = lon * (180.0 / PI) / step;
        let (r0, c0) = (fy.floor(), fx.floor());
        let (ty, tx) = (fy - r0, fx - c0);
        let cols = self.cols as i64;
        let mut w_sum = 0.0f64;
        let mut acc = [0.0f64; 4];
        for (i, wy) in [(0i64, 1.0 - ty), (1, ty)] {
            for (j, wx) in [(0i64, 1.0 - tx), (1, tx)] {
                let r = r0 as i64 + i;
                if r < 0 || r >= self.rows as i64 {
                    continue;
                }
                let c = (c0 as i64 + j).rem_euclid(cols);
                let Some(v) = self.cell(r as usize, c as usize) else {
                    continue;
                };
                let w = wy * wx;
                if w <= 0.0 {
                    continue;
                }
                w_sum += w;
                for (a, x) in acc.iter_mut().zip(v) {
                    *a += w * x;
                }
            }
        }
        if w_sum <= 0.0 {
            return None;
        }
        Some(acc.map(|a| a / w_sum))
    }
}

/// The open file and its grid, checked against the layout (module
/// documentation, the file).
pub struct WaveFile {
    file: hdf5::File,
    what: String,
    /// Rows, from latitude 90 to -90.
    pub rows: usize,
    /// Columns, from longitude 0 eastward.
    pub cols: usize,
}

/// Opens the file at `path` and checks its layout.
pub fn read(path: &Path) -> Result<WaveFile, SourceError> {
    let what = path.display().to_string();
    let ctx = |e: SourceError| SourceError(format!("{what}: {e}"));
    let file = hdf5::File::open(path).map_err(|e| SourceError(format!("{what}: {e}")))?;
    let len = |name: &str| -> Result<usize, SourceError> {
        let ds = file
            .dataset(name)
            .map_err(|e| SourceError(format!("{what}: {name}: {e}")))?;
        match ds.shape()[..] {
            [n] => Ok(n),
            _ => Err(SourceError(format!("{what}: {name}: not one dimensional"))),
        }
    };
    let (rows, cols) = (len("latitude")?, len("longitude")?);
    if rows < 3 || cols < 4 {
        return Err(SourceError(format!("{what}: a grid of {rows} by {cols}")));
    }
    let step = 180.0 / (rows as f64 - 1.0);
    if ((cols as f64) * step - 360.0).abs() > 1e-9 {
        return Err(SourceError(format!(
            "{what}: {cols} longitudes do not go round at the latitude step {step}"
        )));
    }
    let tol = step * 1e-3;
    nc::coordinate(&file, "latitude", rows, true, 90.0, -90.0, tol).map_err(ctx)?;
    nc::coordinate(&file, "longitude", cols, true, 0.0, 360.0 - step, tol).map_err(ctx)?;
    for v in VARIABLES {
        let ds = nc::dataset(&file, v, &[MONTHS, rows, cols]).map_err(ctx)?;
        if !ds.dtype()?.is::<f32>() {
            return Err(SourceError(format!("{what}: {v}: not a 32-bit float")));
        }
    }
    Ok(WaveFile {
        file,
        what,
        rows,
        cols,
    })
}

impl WaveFile {
    /// Month `m` (0 January to 11) of the file.
    pub fn month(&self, m: usize) -> Result<WaveMonth, SourceError> {
        let mut values: [Vec<f32>; 4] = Default::default();
        for (out, v) in values.iter_mut().zip(VARIABLES) {
            let ds = self
                .file
                .dataset(v)
                .map_err(|e| SourceError(format!("{}: {v}: {e}", self.what)))?;
            let a = ds.read_slice::<f32, _, ndarray::Ix3>((m..m + 1, .., ..))?;
            *out = a.as_standard_layout().iter().copied().collect();
        }
        Ok(WaveMonth {
            rows: self.rows,
            cols: self.cols,
            values,
        })
    }
}

/// The tile `(row, col)` of month `m`'s kind's base level on `grid`,
/// sampled from `month` (module documentation, cutting).
pub fn cut_tile(grid: &Grid, m: usize, month: &WaveMonth, row: u32, col: u32) -> Tile {
    let kind = &WAVES[m];
    let level = grid.base_level(kind.base_level);
    let mut values = vec![0i32; kind.channels.len() * TILE_SAMPLES];
    let (data_rows, wrap) = (grid.data_rows(level), grid.wrap_cols(level).max(1));
    for i in 0..TILE_SIZE {
        let r = (row * TILE_SIZE + i).min(data_rows - 1);
        for j in 0..TILE_SIZE {
            let c = (col * TILE_SIZE + j) % wrap;
            let (lat, lon) = grid.center(level, r, c);
            let at = (i * TILE_SIZE + j) as usize;
            if let Some(v) = month.sample(lat, lon) {
                for (ch, x) in v.iter().enumerate() {
                    values[ch * TILE_SAMPLES + at] = kind.channels[ch].from_si(*x);
                }
                values[waves::VALID * TILE_SAMPLES + at] = VALID;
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

/// Writes the base level tiles of all twelve wave kinds on `grid` from
/// `file`, a month at a time: every one, or only those touching `region`.
/// Tiles already on disk with the right bytes are not written again.
/// Returns tiles written and already present.
pub fn cut(
    out: &Path,
    grid: Grid,
    file: &WaveFile,
    region: Option<&Region>,
    threads: usize,
) -> Result<(u64, u64), SourceError> {
    let (mut written, mut skipped) = (0, 0);
    for (m, kind) in WAVES.iter().enumerate() {
        let month = file.month(m)?;
        let level = grid.base_level(kind.base_level);
        let (w, s) = write_base_tiles(
            out,
            grid,
            kind,
            threads,
            |row, col| region.is_none_or(|b| b.touches(&grid, level, row, col)),
            |row, col| cut_tile(&grid, m, &month, row, col),
        )?;
        written += w;
        skipped += s;
    }
    Ok((written, skipped))
}
