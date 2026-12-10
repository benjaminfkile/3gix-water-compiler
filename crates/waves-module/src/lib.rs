//! The waves module: the overlay of layer `waves`, which targets the sheet
//! layer `water` and carries only agitation (W8 brief item 3, `plan.md`
//! layers and decision 10).
//!
//! A compiler module in the sense of `client-compute.md` sections 2.2 and
//! 10: a WebAssembly binary with no imports, built with `gx-module-guest`
//! to module ABI v2 (`client-compute.md` section 4.1), for a layer with
//! `overlay` true and `target` the water layer. Its output is overlay tiles
//! (`matter-format.md` section 12) with AGITATION and AGITATION_ONLY set:
//! how high the sea's top moves, over what length, and which way it
//! travels, as the mean of the month ([`agitation`]).
//!
//! - [`WavesModule`]: the module. Its layer reads one input, a frames slot
//!   with the record of the frame it fills (`matter-format.md` section
//!   11), as the water module's: `"inputs": [{"layer": "system", "frames":
//!   [4]}]`. `gx_inputs` returns an empty list; `gx_sources` lists the
//!   tiles a surface key reads ([`sources`]); `gx_compile` answers every
//!   key ([`compile`]).
//! - [`agitation`]: the month, the codes of section 12.3, the sample.
//! - `fixture`, `conformance`, and `cli` (native only): the synthetic
//!   tiles, the conformance vectors, and the command line.
//!
//! The frame, the vertices' latitude and longitude, and the frame axes of
//! east and north are the `surface-geo` crate's, which the water module
//! uses too.
//!
//! # The month
//!
//! The layer runs with `spanSeconds` 2629746 (a twelfth of a mean year)
//! and `usesOrigin` false, so span 0 starts at the Unix epoch and the
//! month of the year is `span_index mod 12`, 0 being January
//! ([`agitation::month`]); twelve spans are one year for ever. One
//! manifest holds the twelve months' kinds (16 to 27); a request reads the
//! kind `16 + (span_index mod 12)`.
//!
//! # No waves under sea ice
//!
//! Where the ice module puts sea ice at some moment of the month, the
//! agitation height is 0 ([`agitation::calm`]): the ice module's sea ice
//! is a thin solid sheet on the water's top, and a top moving under it
//! would show through it. The sea ice comes from coarse kind 5 of the same
//! manifest, read only outside the sea ice limits the ice module compiles
//! in.
//!
//! # What it answers
//!
//! (`client-compute.md` section 2.2, `matter-format.md` section 12.5): a
//! surface key of the record's frame gets an overlay tile, or the empty
//! overlay tile where no vertex has a value; a surface key of any other
//! frame the empty overlay tile; a cell key the empty section; the
//! registry key the empty registry; a frame key the empty record.
//!
//! # No sea, no waves
//!
//! The state of a place is the fine grid's state map the water module
//! compiles in ([`water_module::states`], the same file), used through
//! that crate as a library. A surface key of the frame whose widened box
//! (its vertices `-1` to `65`) touches only all dry fine tiles is
//! answered with the empty overlay tile of version 3 flagged ENDS
//! ([`water_module::ends`], `matter-format.md` section 12.4): every tile
//! below it is empty too. A key whose own vertices touch only all dry
//! fine tiles ([`dry`]) is the empty overlay tile and reads
//! nothing, which is what makes every tile below an ENDS tile empty.

#![warn(missing_docs)]

pub mod agitation;
#[cfg(not(target_arch = "wasm32"))]
pub mod cli;
#[cfg(not(target_arch = "wasm32"))]
pub mod conformance;
#[cfg(not(target_arch = "wasm32"))]
pub mod fixture;

use gx_core::frame_record::{self as record, FrameRecord};
use gx_core::key::ChunkKey;
use gx_core::key::SurfaceKey;
use gx_core::matter::{self, Compression, Section};
use gx_core::module_io::InputEntry;
use gx_core::overlay;
use gx_core::registry::{self, Registry};
use gx_core::units::Meters;
use gx_module_guest::{gx_module_v2, FramesSlot, Input, ModuleV2, Request, Tiles};
use water_module::ends;
use water_module::sheet::Grids;
use water_module::states;
use water_tiles::Grid;

pub use surface_geo::{Frame, FrameError};

/// The waves module (`client-compute.md` sections 4.1 and 10).
///
/// The request's origin is ignored; its span index picks the month. Every
/// key but a frame key needs the one non-empty frame record
/// ([`Frame::from_records`]); otherwise `gx_sources` lists no tiles and
/// `gx_compile` fails with the reason.
pub struct WavesModule;

/// The grid of the coarse tiles the module reads: [`Grid::WATER`].
pub const GRID: Grid = Grid::WATER;

/// Whether every level 0 fine tile of the compiled state map under the box
/// of the vertices of `key` ([`agitation::region`]), grown as the ENDS
/// rule grows a box ([`ends::all_dry`]), is all dry: no sea, no waves,
/// the empty overlay tile, read from the map alone.
pub fn dry(key: &SurfaceKey) -> bool {
    let m = states::compiled();
    match Grids::of_states(m) {
        Some(g) => ends::all_dry(&g, m, key, agitation::region(key)),
        None => false,
    }
}

/// The tiles `key` reads in `frame` in span `span_index`, on the coarse
/// grid `grid` (the module's is [`GRID`]): for a surface key of the frame
/// the month's tiles its vertices need and, outside the compiled sea ice
/// limits ([`ice_module::limits`]), those of the sea ice
/// ([`agitation::sources`]); nothing for every other key and for a key
/// over dry places only ([`dry`]).
pub fn sources(grid: &Grid, frame: &Frame, span_index: u64, key: &ChunkKey) -> Vec<u64> {
    match key {
        ChunkKey::Surface(s) if s.frame_id == frame.frame_id => {
            if dry(s) {
                return Vec::new();
            }
            agitation::sources(grid, ice_module::limits::compiled(), span_index, s)
        }
        _ => Vec::new(),
    }
}

/// The answer to `key` in `frame` in span `span_index` from the passed
/// tiles `(id, bytes)` on the coarse grid `grid` (see the crate
/// documentation). A surface key whose widened box touches only all dry
/// fine tiles ([`ends::dry_ends`]) is the empty overlay tile
/// flagged ENDS; one whose own box does ([`dry`]) is the empty overlay
/// tile.
pub fn compile<'a>(
    grid: &Grid,
    frame: &Frame,
    span_index: u64,
    key: &ChunkKey,
    tiles: impl Iterator<Item = (u64, &'a [u8])>,
) -> Result<Vec<u8>, String> {
    match key {
        ChunkKey::Surface(s)
            if s.frame_id == frame.frame_id && ends::dry_ends(states::compiled(), s) =>
        {
            Ok(overlay::encode_empty_ends(s))
        }
        _ => compile_plain(grid, frame, span_index, key, tiles),
    }
}

/// The answer to `key` by the path without ENDS: what [`compile`] answers
/// for every key it does not answer with ENDS, and for a key it does, what
/// it would answer without ENDS (the tests check that this is empty for
/// every tile below an ENDS tile).
pub fn compile_plain<'a>(
    grid: &Grid,
    frame: &Frame,
    span_index: u64,
    key: &ChunkKey,
    tiles: impl Iterator<Item = (u64, &'a [u8])>,
) -> Result<Vec<u8>, String> {
    match key {
        ChunkKey::Registry => Ok(registry::encode(&Registry::empty())),
        ChunkKey::Frame(id) => Ok(record::encode(&FrameRecord::empty(*id))),
        ChunkKey::Cell(cell) => {
            let g = cell.geometry(Meters::new(frame.root_extent));
            let s = Section::empty(*cell, g.origin, g.edge).map_err(|e| e.to_string())?;
            Ok(matter::encode(&s, Compression::None))
        }
        ChunkKey::Surface(s) if s.frame_id == frame.frame_id => {
            if dry(s) {
                return Ok(overlay::encode_empty(s));
            }
            let tiles = agitation::decode(tiles)?;
            let limits = ice_module::limits::compiled();
            match agitation::tile(grid, limits, span_index, s, &tiles).map_err(|e| e.to_string())? {
                Some(t) => Ok(overlay::encode(&t, Compression::Zstd)),
                None => Ok(overlay::encode_empty(s)),
            }
        }
        ChunkKey::Surface(s) => Ok(overlay::encode_empty(s)),
    }
}

impl ModuleV2 for WavesModule {
    /// Slot 0 lists one frame, the one the layer fills.
    const FRAMES_SLOTS: &'static [FramesSlot] = &[FramesSlot { slot: 0, frames: 1 }];

    /// The layer has no layer slots: always empty.
    fn inputs(_req: &Request, _frames: &[FrameRecord]) -> Vec<InputEntry> {
        Vec::new()
    }

    /// The month's tiles the request's surface key reads; none for every
    /// other key and for records that do not describe the frame.
    fn sources(req: &Request, frames: &[FrameRecord]) -> Vec<u64> {
        match Frame::from_records(frames) {
            Ok(f) => sources(&GRID, &f, req.span_index, &req.key),
            Err(_) => Vec::new(),
        }
    }

    /// Answers the request's key from the passed tiles.
    fn compile(
        req: &Request,
        tiles: &Tiles,
        frames: &[FrameRecord],
        _inputs: &[Input],
    ) -> Result<Vec<u8>, String> {
        if let ChunkKey::Frame(id) = req.key {
            return Ok(record::encode(&FrameRecord::empty(id)));
        }
        let frame = Frame::from_records(frames).map_err(|e| format!("{}: {e}", req.key))?;
        compile(
            &GRID,
            &frame,
            req.span_index,
            &req.key,
            tiles.as_slice().iter().map(|t| (t.id, t.bytes)),
        )
        .map_err(|e| format!("{}: {e}", req.key))
    }
}

gx_module_v2!(WavesModule);
