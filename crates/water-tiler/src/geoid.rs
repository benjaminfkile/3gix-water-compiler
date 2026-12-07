//! The EGM2008 geoid grid: `water-tiler geoid FILE OUT` (kind 1,
//! [`water_tiles::coarse::GEOID`]). W1b brief item 1; `plan.md`, decision 2
//! (heights are corrected to the ellipsoid by the EGM2008 geoid height).
//!
//! The file is the 2.5 arcminute grid of geoid heights, WGS84, tide free,
//! little-endian (`Und_min2.5x2.5_egm2008_isw=82_WGS84_TideFree_SE`):
//! Fortran sequential records, one per row of latitude, each an `i32`
//! length marker (`4 * cols`), `cols` values of `f32` (meters), and the
//! same marker again. Row 0 is latitude +90 degrees and the last row -90;
//! column 0 is longitude 0, increasing east, 360 not repeated. Values are
//! at the grid points. [`read`] checks the length of the file and every
//! marker before anything is cut.

use std::path::Path;

use crate::source::{SourceError, SourceGrid};

/// The shape of the grid file.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct Layout {
    /// Records (rows of latitude, pole to pole inclusive).
    pub rows: usize,
    /// Values per record (columns of longitude, 360 not repeated).
    pub cols: usize,
}

impl Layout {
    /// The published 2.5 arcminute grid: 4321 rows of 8640 values.
    pub const EGM2008_2_5: Layout = Layout {
        rows: 4321,
        cols: 8640,
    };

    /// Bytes of a file of this layout.
    pub fn file_len(&self) -> usize {
        self.rows * (8 + 4 * self.cols)
    }
}

/// Reads and checks the geoid file at `path` against `layout`: geoid height
/// above the ellipsoid in meters at every grid point.
pub fn read(path: &Path, layout: Layout) -> Result<SourceGrid, SourceError> {
    let bytes = std::fs::read(path).map_err(|e| SourceError(format!("{}: {e}", path.display())))?;
    parse(&bytes, layout)
}

/// [`read`] on the bytes of a file.
pub fn parse(bytes: &[u8], layout: Layout) -> Result<SourceGrid, SourceError> {
    let Layout { rows, cols } = layout;
    if rows < 2 || cols != 2 * (rows - 1) {
        return Err(SourceError(format!(
            "geoid: a layout of {rows} rows needs {} columns, not {cols}",
            2 * (rows.max(2) - 1)
        )));
    }
    if bytes.len() != layout.file_len() {
        return Err(SourceError(format!(
            "geoid: {} bytes, expected {} ({rows} records of {cols} values)",
            bytes.len(),
            layout.file_len()
        )));
    }
    let marker = (4 * cols) as i32;
    let rec = 8 + 4 * cols;
    let mut values = Vec::with_capacity(rows * cols);
    for r in 0..rows {
        let at = r * rec;
        let head = i32::from_le_bytes(bytes[at..at + 4].try_into().expect("4 bytes"));
        let tail = i32::from_le_bytes(bytes[at + rec - 4..at + rec].try_into().expect("4 bytes"));
        if head != marker || tail != marker {
            return Err(SourceError(format!(
                "geoid: record {r} has markers {head} and {tail}, expected {marker}"
            )));
        }
        values.extend(
            bytes[at + 4..at + rec - 4]
                .as_chunks::<4>()
                .0
                .iter()
                .map(|b| f32::from_le_bytes(*b)),
        );
    }
    if let Some(i) = values.iter().position(|v| !v.is_finite()) {
        return Err(SourceError(format!(
            "geoid: value {} of record {} is not finite",
            i % cols,
            i / cols
        )));
    }
    let step = 180.0 / (rows - 1) as f64;
    Ok(SourceGrid {
        rows,
        cols,
        lat0: 90.0,
        dlat: -step,
        lon0: 0.0,
        dlon: 360.0 / cols as f64,
        channels: vec![values],
        has: None,
    })
}
