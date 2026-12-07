//! The synthetic world as pyramids: `water-tiler synth`.
//!
//! Writes every base level tile of every kind of
//! [`water_tiles::fixture::base_tile`] through
//! [`crate::pyramid::write_base_level`], then runs
//! [`crate::pyramid::finish`]. Tests build small grids this way, and the
//! full grid gives the timing and size of whole pyramids. Never real data.
//!
//! It also builds the synthetic fine world ([`synth_fine`], which
//! `water-tiler synth` runs before [`synth`]): the level 0 tiles of
//! [`water_tiles::fixture::fine_world`] on a fine grid, written only where
//! they are neither all dry nor all ocean, each band's states, then the
//! fine finish ([`crate::land_water::finish`]), so a whole fine pyramid
//! with its state map is built, on a small grid in tests.

use std::path::Path;

use water_tiles::fixture::{base_tile, fine_tile_on};
use water_tiles::state::TileState;
use water_tiles::{Grid, KINDS};

use crate::land_water::{
    bands, finish as fine_finish, write_band, write_fine, Finished, LandWaterError, Written,
};
use crate::pyramid::{finish, in_columns, write_base_level, Options, PyramidError, Report};

/// The level 0 tiles of `grid` that hold the synthetic fine world's
/// region (latitudes 10 to 11 degrees, longitudes 20 to 21), `(row, col)`.
pub fn fine_region_on(grid: &Grid) -> Vec<(u32, u32)> {
    let span = f64::from(grid.tile_size()) * 180.0 / f64::from(grid.rows());
    let rows = ((90.0 - 11.0) / span).floor() as u32..=((90.0 - 10.0) / span).floor() as u32;
    let cols = ((180.0 + 20.0) / span).floor() as u32..=((180.0 + 21.0) / span).floor() as u32;
    rows.flat_map(|r| cols.clone().map(move |c| (r, c)))
        .collect()
}

/// Writes the synthetic fine world on `grid` (a fine grid, see
/// [`crate::land_water::fine_grid`]) into `out` on `threads` threads: the
/// level 0 tiles of [`fine_region_on`] that are stored, every band's
/// states (all dry outside the region), then the fine finish. Returns what
/// the finish produced.
pub fn synth_fine(out: &Path, grid: &Grid, threads: usize) -> Result<Finished, LandWaterError> {
    let region = fine_region_on(grid);
    let results = in_columns(region.len() as u32, threads, |i| {
        let (row, col) = region[i as usize];
        let t = fine_tile_on(grid, row, col);
        match t.state() {
            TileState::Stored => write_fine(out, &t).map(|e| (TileState::Stored, Some(e))),
            s => Ok((s, None)),
        }
    });
    let mut cut = std::collections::BTreeMap::new();
    for (&k, r) in region.iter().zip(results) {
        cut.insert(k, r?);
    }
    let per = grid.tile_rows(0) / bands(grid);
    for band in 0..bands(grid) {
        let mut w = Written::default();
        for row in band * per..(band + 1) * per {
            for col in 0..grid.tile_cols(0) {
                let (s, e) = cut
                    .get(&(row, col))
                    .cloned()
                    .unwrap_or((TileState::Dry, None));
                w.entries.extend(e);
                w.states.push(((row, col), s));
            }
        }
        write_band(out, band, &w)?;
    }
    fine_finish(out, grid, threads)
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
