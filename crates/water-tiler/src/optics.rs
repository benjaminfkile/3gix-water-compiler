//! MODIS-Aqua water optics: `water-tiler optics DIR OUT` (kind 4,
//! [`water_tiles::coarse::WATER_OPTICS`]). W1b brief item 4; `plan.md`,
//! what is measured (water colour and clarity).
//!
//! `DIR` holds NASA's level 3 mapped, 4 km, cumulative files
//! `AQUA_MODIS.<dates>.L3m.CU.<suite>.<product>.4km.nc`, one for each of
//! [`PRODUCTS`]; each is found by its product name, and a missing or
//! doubled product is refused. Each has dimensions `lat` (north first) and
//! `lon` (180 degrees west first), cell centered, coordinates computed from
//! the index (the coordinate variables are only checked at their ends). The
//! variable is named as the product, (lat, lon):
//!
//! - `chlor_a`: `f32`, mg/m^3, fill -32767.0, stored in kg/m^3;
//! - `Kd_490`: `i16`, `scale_factor` 0.0002, fill -32767, per meter;
//! - `Rrs_667`, `Rrs_547`, `Rrs_443` (bands 0, 1, 2): `i16`,
//!   `scale_factor` 0.000002, `add_offset` 0.05, fill -32767, per
//!   steradian. A negative reflectance is stored as 0 (the channel
//!   saturates).
//!
//! Scale and offset are read from the attributes and required to be these.
//! A cell is missing when any product is fill there; missing cells are
//! filled from the nearest cell that has all five
//! ([`SourceGrid::fill_nearest`]).

use std::path::{Path, PathBuf};

use crate::source::{nc, SourceError, SourceGrid};

/// The products, in the order of the kind's channels.
pub const PRODUCTS: [&str; 5] = ["chlor_a", "Kd_490", "Rrs_667", "Rrs_547", "Rrs_443"];

/// The fill value of every product.
pub const FILL: i16 = -32767;
/// The scale factor of `Kd_490`, per meter per stored unit.
pub const KD_SCALE: f64 = 0.0002;
/// The scale factor of each `Rrs_*`, per steradian per stored unit.
pub const RRS_SCALE: f64 = 0.000002;
/// The offset of each `Rrs_*`, per steradian.
pub const RRS_OFFSET: f64 = 0.05;
/// Kilograms per cubic meter in one milligram per cubic meter.
const MG_M3: f64 = 1e-6;

/// The shape of each product file.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct Layout {
    /// Rows of latitude.
    pub rows: usize,
    /// Columns of longitude, `2 * rows`.
    pub cols: usize,
}

impl Layout {
    /// The published 4 km grid, 1/24 degree.
    pub const MODIS_4KM: Layout = Layout {
        rows: 4320,
        cols: 8640,
    };
}

/// Rows read from a file at a time.
const BAND: usize = 256;

/// The file of `product` in `dir` (module documentation), or why there is
/// not exactly one.
pub fn find(dir: &Path, product: &str) -> Result<PathBuf, SourceError> {
    let entries =
        std::fs::read_dir(dir).map_err(|e| SourceError(format!("{}: {e}", dir.display())))?;
    let suffix = format!(".{product}.4km.nc");
    let mut found: Vec<PathBuf> = Vec::new();
    for e in entries {
        let e = e.map_err(|e| SourceError(format!("{}: {e}", dir.display())))?;
        let name = e.file_name().to_string_lossy().into_owned();
        if name.starts_with("AQUA_MODIS.") && name.contains(".L3m.CU.") && name.ends_with(&suffix) {
            found.push(e.path());
        }
    }
    found.sort();
    match found.len() {
        1 => Ok(found.remove(0)),
        0 => Err(SourceError(format!(
            "optics: no file of {product} in {}",
            dir.display()
        ))),
        _ => Err(SourceError(format!(
            "optics: {} files of {product}: {}",
            found.len(),
            found
                .iter()
                .map(|p| p.display().to_string())
                .collect::<Vec<_>>()
                .join(", ")
        ))),
    }
}

/// Reads and checks the five product files in `dir` against `layout`
/// (module documentation), fills the missing cells, and returns the five
/// channels of [`water_tiles::coarse::WATER_OPTICS`] before its valid
/// channel, in SI units, with the cells the source had.
pub fn read(dir: &Path, layout: Layout, threads: usize) -> Result<SourceGrid, SourceError> {
    let Layout { rows, cols } = layout;
    if rows == 0 || cols != 2 * rows {
        return Err(SourceError(format!(
            "optics: layout {rows} by {cols} is not twice as wide as tall"
        )));
    }
    let paths = PRODUCTS
        .iter()
        .map(|p| find(dir, p))
        .collect::<Result<Vec<_>, _>>()?;
    let s = 180.0 / rows as f64;
    let tol = s * 1e-3;
    let mut channels = Vec::with_capacity(PRODUCTS.len());
    let mut has = vec![true; rows * cols];
    for (k, (product, path)) in PRODUCTS.iter().zip(&paths).enumerate() {
        let what = path.display().to_string();
        let ctx = |e: SourceError| SourceError(format!("{what}: {e}"));
        let file = hdf5::File::open(path).map_err(|e| SourceError(format!("{what}: {e}")))?;
        nc::coordinate(
            &file,
            "lat",
            rows,
            false,
            90.0 - s / 2.0,
            -90.0 + s / 2.0,
            tol,
        )
        .map_err(ctx)?;
        nc::coordinate(
            &file,
            "lon",
            cols,
            false,
            -180.0 + s / 2.0,
            180.0 - s / 2.0,
            tol,
        )
        .map_err(ctx)?;
        let ds = nc::dataset(&file, product, &[rows, cols]).map_err(ctx)?;
        let ty = ds.dtype()?;
        let mut v = Vec::with_capacity(rows * cols);
        let mut push = |raw: f64, missing: bool, p: usize, v: &mut Vec<f32>| {
            if missing {
                has[p] = false;
                v.push(0.0);
            } else {
                v.push(raw as f32);
            }
        };
        if k == 0 {
            if !ty.is::<f32>() {
                return Err(SourceError(format!(
                    "{what}: {product}: not a 32-bit float"
                )));
            }
            nc::require_attr_if_any(&ds, product, "_FillValue", f64::from(FILL)).map_err(ctx)?;
            let mut start = 0;
            while start < rows {
                let n = BAND.min(rows - start);
                for (i, &x) in nc::rows::<f32>(&ds, start, n)
                    .map_err(ctx)?
                    .iter()
                    .enumerate()
                {
                    let p = start * cols + i;
                    push(f64::from(x) * MG_M3, x == f32::from(FILL), p, &mut v);
                }
                start += n;
            }
        } else {
            if !ty.is::<i16>() {
                return Err(SourceError(format!(
                    "{what}: {product}: not a 16-bit signed integer"
                )));
            }
            nc::require_attr_if_any(&ds, product, "_FillValue", f64::from(FILL)).map_err(ctx)?;
            let (scale, offset) = if k == 1 {
                (KD_SCALE, 0.0)
            } else {
                (RRS_SCALE, RRS_OFFSET)
            };
            nc::require_attr(&ds, product, "scale_factor", scale).map_err(ctx)?;
            if k == 1 {
                if nc::attr(&ds, "add_offset").is_ok_and(|o| o != 0.0) {
                    return Err(SourceError(format!(
                        "{what}: {product}: add_offset is not 0"
                    )));
                }
            } else {
                nc::require_attr(&ds, product, "add_offset", offset).map_err(ctx)?;
            }
            let mut start = 0;
            while start < rows {
                let n = BAND.min(rows - start);
                for (i, &x) in nc::rows::<i16>(&ds, start, n)
                    .map_err(ctx)?
                    .iter()
                    .enumerate()
                {
                    let p = start * cols + i;
                    push(f64::from(x) * scale + offset, x == FILL, p, &mut v);
                }
                start += n;
            }
        }
        channels.push(v);
    }
    let mut grid = SourceGrid {
        rows,
        cols,
        lat0: 90.0 - s / 2.0,
        dlat: -s,
        lon0: -180.0 + s / 2.0,
        dlon: s,
        channels,
        has: Some(has),
    };
    grid.fill_nearest(threads)?;
    Ok(grid)
}
