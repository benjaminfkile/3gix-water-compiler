//! The DTU21 mean sea surface: `water-tiler sea-surface FILE OUT` (kind 2,
//! [`water_tiles::coarse::SEA_SURFACE`]). W1b brief item 2; `plan.md`, what
//! is measured (sea surface height, DTU21).
//!
//! The file is `DTU21MSS_1min_WGS84.nc`, NetCDF4 over HDF5. Dimensions
//! `lat` (`f64`, ascending, south row first) and `lon` (`f64`, 0 to 360
//! degrees east), cell centered, 1 arcminute. The variable
//! `mean_sea_surf_sol2` is `i32` (lat, lon) with the attribute
//! `scale_factor` 0.0001: meters above the WGS84 ellipsoid, no fill value,
//! defined everywhere. The file must carry the global attributes
//! `semi_major_axis` 6378137.0 and `inverse_flattening` 298.257223563, and
//! is refused otherwise. [`read`] checks shapes, types, the first and last
//! coordinates, and the attributes before anything is cut.

use std::path::Path;

use crate::source::{nc, require_close, SourceError, SourceGrid};

/// The height variable.
pub const VARIABLE: &str = "mean_sea_surf_sol2";
/// Its scale factor, meters per stored unit.
pub const SCALE: f64 = 0.0001;
/// The WGS84 semi-major axis, meters.
pub const SEMI_MAJOR_AXIS: f64 = 6378137.0;
/// The WGS84 inverse flattening.
pub const INVERSE_FLATTENING: f64 = 298.257223563;

/// The shape of the file's grid.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct Layout {
    /// Rows of latitude.
    pub rows: usize,
    /// Columns of longitude, `2 * rows`.
    pub cols: usize,
}

impl Layout {
    /// The published 1 arcminute grid.
    pub const DTU21_1MIN: Layout = Layout {
        rows: 10800,
        cols: 21600,
    };
}

/// Rows read from the file at a time.
const BAND: usize = 256;

/// Reads and checks the mean sea surface file at `path` against `layout`:
/// height above the ellipsoid in meters at every cell center.
pub fn read(path: &Path, layout: Layout) -> Result<SourceGrid, SourceError> {
    let Layout { rows, cols } = layout;
    if rows == 0 || cols != 2 * rows {
        return Err(SourceError(format!(
            "sea surface: layout {rows} by {cols} is not twice as wide as tall"
        )));
    }
    let file =
        hdf5::File::open(path).map_err(|e| SourceError(format!("{}: {e}", path.display())))?;
    nc::require_attr_exact(
        &file,
        "sea surface file",
        "semi_major_axis",
        SEMI_MAJOR_AXIS,
    )?;
    nc::require_attr_exact(
        &file,
        "sea surface file",
        "inverse_flattening",
        INVERSE_FLATTENING,
    )?;
    let s = 180.0 / rows as f64;
    let tol = s * 1e-3;
    nc::coordinate(
        &file,
        "lat",
        rows,
        true,
        -90.0 + s / 2.0,
        90.0 - s / 2.0,
        tol,
    )?;
    nc::coordinate(&file, "lon", cols, true, s / 2.0, 360.0 - s / 2.0, tol)?;
    let ds = nc::dataset(&file, VARIABLE, &[rows, cols])?;
    if !ds.dtype()?.is::<i32>() {
        return Err(SourceError(format!(
            "{VARIABLE}: not a 32-bit signed integer"
        )));
    }
    let scale = nc::attr(&ds, "scale_factor")?;
    require_close(&format!("{VARIABLE}: scale_factor"), scale, SCALE)?;
    let mut values = Vec::with_capacity(rows * cols);
    let mut start = 0;
    while start < rows {
        let n = BAND.min(rows - start);
        let raw = nc::rows::<i32>(&ds, start, n)?;
        values.extend(raw.iter().map(|&v| (f64::from(v) * SCALE) as f32));
        start += n;
    }
    Ok(SourceGrid {
        rows,
        cols,
        lat0: -90.0 + s / 2.0,
        dlat: s,
        lon0: s / 2.0,
        dlon: s,
        channels: vec![values],
        has: None,
    })
}
