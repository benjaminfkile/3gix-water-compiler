//! The EOT20 ocean tides: `water-tiler tides DIR OUT` (kind 3,
//! [`water_tiles::coarse::TIDES`]). W1b brief item 3; `plan.md`, decision 4
//! (tides come from EOT20).
//!
//! `DIR` holds one NetCDF4 file per constituent, `<C>_ocean_eot20.nc`, for
//! each of the 17 [`CONSTITUENTS`] (named as that list writes them), all
//! required. Each has dimensions `lat` (-90 first, ascending) and `lon`
//! (0 to 360 degrees; the last column repeats longitude 0 and is ignored),
//! and the variables `real` and `imag`, floats (lat, lon), centimeters at
//! the grid points: `real = amplitude cos(phase)`, `imag = amplitude
//! sin(phase)`. The in-phase part of a constituent is `real` and the
//! quadrature part `imag`, converted to meters.
//!
//! A point is missing in a file when `real` and `imag` are both exactly 0
//! (the files' fill value; raw values are read, with no masking). This
//! reader takes a point as missing when it is missing in any constituent,
//! so the valid channel has one meaning; then every missing point takes the
//! values of the nearest point that has them
//! ([`SourceGrid::fill_nearest`]).

use std::path::Path;

use water_tiles::coarse::CONSTITUENTS;

use crate::source::{nc, SourceError, SourceGrid};

/// The shape of each constituent file.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct Layout {
    /// Rows of latitude, pole to pole inclusive.
    pub rows: usize,
    /// Columns of longitude in the file, 0 to 360 inclusive.
    pub cols: usize,
}

impl Layout {
    /// The published 0.125 degree grid.
    pub const EOT20: Layout = Layout {
        rows: 1441,
        cols: 2881,
    };
}

/// The file name of constituent `c`.
pub fn file_name(c: &str) -> String {
    format!("{c}_ocean_eot20.nc")
}

/// Rows read from a file at a time.
const BAND: usize = 256;

/// Reads and checks the 17 constituent files in `dir` against `layout`
/// (module documentation), fills the missing points, and returns the 34
/// channels of [`water_tiles::coarse::TIDES`] before its valid channel, in
/// meters, with the points the source had.
pub fn read(dir: &Path, layout: Layout, threads: usize) -> Result<SourceGrid, SourceError> {
    let Layout { rows, cols } = layout;
    if rows < 2 || cols != 2 * (rows - 1) + 1 {
        return Err(SourceError(format!(
            "tides: a layout of {rows} rows needs {} columns, not {cols}",
            2 * (rows.max(2) - 1) + 1
        )));
    }
    let missing: Vec<String> = CONSTITUENTS
        .iter()
        .map(|c| file_name(c))
        .filter(|f| !dir.join(f).is_file())
        .collect();
    if !missing.is_empty() {
        return Err(SourceError(format!(
            "tides: {} missing from {}",
            missing.join(", "),
            dir.display()
        )));
    }
    let step = 180.0 / (rows - 1) as f64;
    let tol = step * 1e-3;
    let used = cols - 1;
    let mut channels = Vec::with_capacity(2 * CONSTITUENTS.len());
    let mut has = vec![true; rows * used];
    for c in CONSTITUENTS {
        let path = dir.join(file_name(c));
        let what = path.display().to_string();
        let file = hdf5::File::open(&path).map_err(|e| SourceError(format!("{what}: {e}")))?;
        let ctx = |e: SourceError| SourceError(format!("{what}: {e}"));
        nc::coordinate(&file, "lat", rows, false, -90.0, 90.0, tol).map_err(ctx)?;
        nc::coordinate(&file, "lon", cols, false, 0.0, 360.0, tol).map_err(ctx)?;
        let mut parts = Vec::with_capacity(2);
        for name in ["real", "imag"] {
            let ds = nc::dataset(&file, name, &[rows, cols]).map_err(ctx)?;
            let ty = ds.dtype()?;
            if !(ty.is::<f64>() || ty.is::<f32>()) {
                return Err(SourceError(format!("{what}: {name}: not a float")));
            }
            let mut v = Vec::with_capacity(rows * used);
            let mut start = 0;
            while start < rows {
                let n = BAND.min(rows - start);
                let raw = nc::rows::<f64>(&ds, start, n).map_err(ctx)?;
                for row in raw.chunks_exact(cols) {
                    v.extend_from_slice(&row[..used]);
                }
                start += n;
            }
            parts.push(v);
        }
        for (p, h) in has.iter_mut().enumerate() {
            if parts[0][p] == 0.0 && parts[1][p] == 0.0 {
                *h = false;
            }
        }
        for v in parts {
            channels.push(v.iter().map(|&x| (x / 100.0) as f32).collect());
        }
    }
    let mut grid = SourceGrid {
        rows,
        cols: used,
        lat0: -90.0,
        dlat: step,
        lon0: 0.0,
        dlon: step,
        channels,
        has: Some(has),
    };
    grid.fill_nearest(threads)?;
    Ok(grid)
}
