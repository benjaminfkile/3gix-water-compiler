//! The synthetic world as pyramids: `water-tiler synth`.
//!
//! Writes every base level tile of every kind of
//! [`water_tiles::fixture::base_tile`] through
//! [`crate::pyramid::write_base_level`], then runs
//! [`crate::pyramid::finish`]. Tests build small grids this way, and the
//! full grid gives the timing and size of whole pyramids. Never real data.

use std::path::Path;

use water_tiles::fixture::base_tile;
use water_tiles::{Grid, KINDS};

use crate::pyramid::{finish, write_base_level, Options, PyramidError, Report};

/// Writes the synthetic world's base level tiles of every kind on `grid`
/// into `out` and builds the rest of the pyramids. Returns [`finish`]'s
/// report and the base level tiles written and already present.
pub fn synth(out: &Path, grid: Grid, opts: Options) -> Result<(Report, u64, u64), PyramidError> {
    let (mut written, mut skipped) = (0, 0);
    for kind in KINDS {
        let (w, s) = write_base_level(out, grid, kind, opts.threads, |row, col| {
            base_tile(&grid, kind, row, col)
        })?;
        written += w;
        skipped += s;
        if opts.progress {
            println!("synth: {} base level written", kind.name);
        }
    }
    let report = finish(out, grid, opts)?;
    Ok((report, written, skipped))
}
