//! The synthetic world as pyramids: `water-tiler synth`.
//!
//! Writes every base level tile of every kind of
//! [`water_tiles::fixture::base_tile`] through
//! [`crate::pyramid::write_base_level`], then runs
//! [`crate::pyramid::finish`]. Tests build small grids this way, and the
//! full grid gives the timing and size of whole pyramids. Never real data.
//!
//! It also writes the synthetic fine world's level 0 tiles
//! ([`water_tiles::fixture::fine_tile`], the tiles of
//! [`water_tiles::fixture::fine_region`]), their presence map, and their
//! `fine.entries`, so the manifest lists them ([`synth_fine`], which `water-tiler synth`
//! runs before [`synth`]). Only level 0 of the fine
//! world is written: the fine levels above it cover the globe from level 4
//! and come from a band cut ([`crate::land_water`]).

use std::path::Path;

use water_tiles::fixture::{base_tile, fine_region, fine_tile};
use water_tiles::{Grid, KINDS};

use crate::land_water::{write_entries, write_fine, write_presence, LandWaterError};
use crate::pyramid::{finish, in_columns, write_base_level, Options, PyramidError, Report};

/// Writes the synthetic fine world's level 0 tiles into `out` on `threads`
/// threads, with their presence map and `fine.entries`, so a later
/// [`finish`] lists them in the manifest. Returns the tiles written.
pub fn synth_fine(out: &Path, threads: usize) -> Result<u64, LandWaterError> {
    let region = fine_region();
    let results = in_columns(region.len() as u32, threads, |i| {
        let (row, col) = region[i as usize];
        write_fine(out, &fine_tile(row, col))
    });
    let entries = results.into_iter().collect::<Result<Vec<_>, _>>()?;
    write_presence(out, &region.iter().copied().collect())?;
    write_entries(out, &entries)?;
    Ok(entries.len() as u64)
}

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
