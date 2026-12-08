//! The water compiler's coarse and fine tiles, shared by the tiler, the modules,
//! and other compilers.
//!
//! The coarse tiles of `plan.md` (source tiles): datasets on the 15
//! arcsecond grid the biome compiler uses, each cut into a pyramid of
//! square tiles from its own base level, each tile stored by the hub as
//! opaque bytes under its SHA-256 and listed in a source manifest
//! (`client-compute.md` section 5.1) under an integer id. The ids and the
//! bytes are private to the compilers that read them; the hub and the
//! worker never look inside.
//!
//! - [`grid`]: the geometry of the pyramid. Levels, base levels, tile
//!   counts, the sample lattice, how a coarser level is built from the one
//!   below, and which tiles a region needs.
//! - [`coarse`]: the container (`3GWC`, version 1), its kinds, tile ids,
//!   value conversions to SI, and the coarser level rules.
//! - [`fine`]: the fine tiles (`3GWF`, version 1) on the terrain
//!   compiler's GLO-30 grid: where water is on land and how high it stands,
//!   their ids, coarser levels, and sampling (W2a brief items 1 to 3).
//! - [`state`]: the state map (`3GWM`, version 1): which fine tiles are
//!   stored and which are all dry or all ocean (W2a2 brief item 1).
//! - [`sea_ice_limits`]: the two latitudes outside which sea ice can occur
//!   (`3GSL`, version 1), which the ice module compiles in (W11 brief item 3).
//! - [`sample`]: bilinear sampling of one channel over a level, across tile
//!   edges, from tiles the caller supplies.
//! - [`fixture`]: the synthetic world tests and timing use.
//! - [`check`]: a fixed digest over encoding, decoding, sampling, and region
//!   listing, used to prove that native code and WebAssembly agree byte for
//!   byte.
//!
//! Every function here is deterministic (`_rules.md` rule 6). Encoding is
//! integer work plus zstd at a fixed level with the same zstd pin as the
//! core library. Sampling uses only `+`, `-`, `*`, `/`, and `floor`, which
//! are exact or correctly rounded in IEEE 754 on every target, with no fused
//! multiply add, so it gives the same bits natively and in WebAssembly. All
//! angles are radians, all values SI.

#![warn(missing_docs)]

pub mod check;
pub mod coarse;
pub mod fine;
pub mod fixture;
pub mod grid;
pub mod sample;
pub mod sea_ice_limits;
pub mod state;

pub use coarse::{Kind, Tile, TileError, TileKey, KINDS};
pub use grid::{Grid, Position};
pub use sample::{bilinear, level_for, tiles_for_region, TileSource};
