//! Fixture tiles: the synthetic world of [`water_tiles::fixture`] for the
//! wave kinds on the real coarse grid ([`crate::GRID`]), for the tests, the
//! conformance vectors, `describe --fixture`, and `bench`.
//!
//! The module asks for tiles by their real ids. The fixture fills any of
//! them, at any level, from [`water_tiles::fixture::world`] at the center
//! of the block of [`COARSE_BLOCK`] by [`COARSE_BLOCK`] lattice samples
//! holding each sample, so the conformance vectors' tiles compress. The
//! months differ (the made-up waves change with the kind), the world has a
//! coast, and the land has no valid sample. Coarser levels are the same
//! world sampled coarser, not built by the pyramid's rules, which is all
//! the module's tests need. [`record`] is the frame record the system
//! layer answers for the frame the module fills (test data, not a module
//! constant). Nothing here is on the module's output path.

use gx_core::frame_record::FrameRecord;
use gx_core::units::{Kilograms, Meters, Vec3};
use water_tiles::coarse::Kind;
use water_tiles::fixture::{world, MAX_CHANNELS};
use water_tiles::grid::{TILE_SAMPLES, TILE_SIZE};
use water_tiles::{Grid, Tile, TileKey};

use crate::{Frame, GRID};

/// The frame id the system module gives the frame the fixture describes.
pub const FRAME_ID: u64 = 4;

/// The record of frame [`FRAME_ID`] as the system module answers it
/// (`matter-format.md` section 11), as the water module's fixture has it.
pub fn record() -> FrameRecord {
    FrameRecord {
        empty: false,
        frame_id: FRAME_ID,
        parent_frame_id: 0,
        root_extent: Meters::new(5.096808e7),
        max_depth: 6,
        mass: Kilograms::new(5.972168399787584e24),
        j2: 0.00108263,
        reference_radius: Meters::new(6378137.0),
        principal_moments: Vec3::new(
            7.992584813748298e37,
            7.992584813748298e37,
            8.018887480921225e37,
        ),
    }
}

/// The [`Frame`] of [`record`].
pub fn frame() -> Frame {
    Frame::from_record(&record()).expect("the system module's record of the frame")
}

/// Lattice samples per side of a block of equal values.
pub const COARSE_BLOCK: u32 = 8;

/// The center of the block holding lattice index `i` of `n`, as a
/// fraction of `n`.
fn block_center(i: u32, n: f64) -> f64 {
    let b = i - i % COARSE_BLOCK;
    ((f64::from(b) + 0.5 * f64::from(COARSE_BLOCK)) / n).min(1.0)
}

/// The fixture's coarse tile `key` on `grid`, by [`world`] at block
/// centers.
pub fn coarse_tile_on(grid: &Grid, key: TileKey) -> Tile {
    let kind: &Kind = Kind::from_id(key.kind).expect("a coarse kind");
    let n = kind.channels.len();
    let rows = f64::from(grid.data_rows(key.level));
    let cols = f64::from(grid.wrap_cols(key.level));
    let mut values = vec![0i32; n * TILE_SAMPLES];
    let mut one = [0i32; MAX_CHANNELS];
    for i in 0..TILE_SIZE {
        let r = grid.lattice_row(key.level, i64::from(key.row * TILE_SIZE + i));
        let v = block_center(r, rows);
        for j in 0..TILE_SIZE {
            let c = grid.lattice_col(key.level, i64::from(key.col * TILE_SIZE + j))
                % grid.wrap_cols(key.level);
            let u = block_center(c, cols);
            world(kind, u, v, &mut one);
            let k = (i * TILE_SIZE + j) as usize;
            for ch in 0..n {
                values[ch * TILE_SAMPLES + k] = one[ch];
            }
        }
    }
    Tile::from_values(key, &values).expect("a full tile of in-range values")
}

/// The encoded fixture tiles of `ids` on [`GRID`], in the order given.
pub fn tiles(ids: &[u64]) -> Vec<(u64, Vec<u8>)> {
    ids.iter()
        .map(|&id| (id, coarse_tile_on(&GRID, TileKey::from_id(id)).encode()))
        .collect()
}
