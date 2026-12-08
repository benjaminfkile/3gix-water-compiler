//! The water module: the sheet of layer `water`, a fluid sheet whose top
//! is the water surface (W5 brief).
//!
//! A compiler module in the sense of `client-compute.md` sections 2.2 and
//! 10: a WebAssembly binary with no imports, built with `gx-module-guest`
//! to module ABI v2 (`client-compute.md` section 4.1), for a layer with
//! `sheet` true. Its output is sheet tiles (`matter-format.md` section 13)
//! on the keys and vertex grid of surface tiles (section 10). It covers the
//! sea fully (height, tides, colour) and water on land at its mean level
//! with constant material.
//!
//! - [`WaterModule`]: the module. Its layer reads one input, a frames slot
//!   with the record of the frame it fills (`matter-format.md` section
//!   11): `"inputs": [{"layer": "system", "frames": [4]}]`. `gx_inputs`
//!   returns an empty list; `gx_sources` lists the tiles a surface key
//!   reads ([`sheet::sources`]); `gx_compile` answers every key
//!   ([`compile`]).
//! - [`states`]: the state map of the cut the module reads, compiled in.
//! - [`ends`]: which keys get the empty tile flagged ENDS, shared with the
//!   waves and ice modules.
//! - [`frame`]: which frame the module fills, from the frame record, and
//!   [`geodesy`]: the WGS84 ellipsoid and a deterministic inverse tangent,
//!   both from the `surface-geo` crate the waves module shares.
//! - [`sheet`](mod@sheet): one surface tile's sheet and the tiles it reads.
//! - [`optics`]: the material constants and the clarity codes.
//! - [`tide`]: the 16 tidal rhythms and their equilibrium arguments.
//! - `fixture`, `conformance`, and `cli` (native only): the synthetic tiles,
//!   the conformance vectors, and the command line.
//!
//! What it answers (`client-compute.md` section 2.2, `matter-format.md`
//! section 13.6): a surface key of the record's frame gets a sheet tile,
//! or the empty sheet tile where it holds no water; a surface key of any
//! other frame the empty sheet tile; a cell key the empty section; the
//! registry key the empty registry; a frame key the empty record. The
//! layer runs with `usesOrigin` false and `spanSeconds` 0 (the tide moves
//! through the rhythms, not through spans), so every output is a function
//! of the key, the frame record, and the tiles alone.
//!
//! Which fine tiles exist (W5b brief item 1, `client-compute.md` section
//! 5.2: a module may only ask for ids the manifest lists): the state map of
//! the cut is compiled into the module ([`states`]), as the terrain module
//! compiles its presence map, so a new cut of the fine tiles is a new
//! module version. `gx_sources` lists only fine tiles the map stores, and
//! nothing for a key whose fine tiles are all dry; `gx_compile` reads the
//! same map, so it is given no state map tile.
//!
//! Sheet tiles are of version 3 (`matter-format.md` section 13.3: 16 bit
//! albedo). ENDS (W11 brief item 3, `matter-format.md` section 13.5): a
//! surface key of the frame whose widened box touches only all dry fine
//! tiles ([`ends::dry_ends`]) is answered `sheet::encode_empty_ends`
//! and lists no sources; every tile below it would be empty too. The grids are the map's
//! ([`sheet::Grids::of_states`]), the real ones for the compiled map.

#![warn(missing_docs)]

#[cfg(not(target_arch = "wasm32"))]
pub mod cli;
#[cfg(not(target_arch = "wasm32"))]
pub mod conformance;
pub mod ends;
#[cfg(not(target_arch = "wasm32"))]
pub mod fixture;
pub mod optics;
pub mod sheet;
pub mod states;
pub mod tide;

pub use surface_geo::{frame, geodesy};

use gx_core::frame_record::{self as record, FrameRecord};
use gx_core::key::ChunkKey;
use gx_core::matter::{self, Compression, Section};
use gx_core::module_io::InputEntry;
use gx_core::registry::{self, Registry};
use gx_core::units::Meters;
#[cfg(feature = "module")]
use gx_module_guest::gx_module_v2;
use gx_module_guest::{FramesSlot, Input, ModuleV2, Request, Tiles};

pub use frame::{Frame, FrameError};
use sheet::{Grids, Sources};
use water_tiles::state::StateMap;

/// The water module (`client-compute.md` sections 4.1 and 10).
///
/// The request's origin and span are ignored. Every key but a frame key
/// needs the one non-empty frame record ([`Frame::from_records`]);
/// otherwise `gx_sources` lists no tiles and `gx_compile` fails with the
/// reason.
pub struct WaterModule;

/// The tiles `key` reads in `frame` over the state map `states` (the
/// module's own is [`states::compiled`]): the surface keys of the frame
/// only (see [`sheet::sources`]), and none for a key answered with ENDS
/// ([`ends::dry_ends`]).
pub fn sources(frame: &Frame, states: &StateMap, key: &ChunkKey) -> Vec<u64> {
    match (key, Grids::of_states(states)) {
        (ChunkKey::Surface(s), Some(g)) if s.frame_id == frame.frame_id => {
            if ends::dry_ends(states, s) {
                return Vec::new();
            }
            sheet::sources(&g, states, s)
        }
        _ => Vec::new(),
    }
}

/// The answer to `key` in `frame` from the passed tiles `(id, bytes)` over
/// the state map `states` (see the crate documentation). A surface key
/// whose widened box touches only all dry fine tiles is the empty
/// sheet tile flagged ENDS ([`ends::dry_ends`]); one whose fine tiles are
/// all dry is the empty sheet tile; both are read from the map alone.
pub fn compile<'a>(
    frame: &Frame,
    states: &StateMap,
    key: &ChunkKey,
    tiles: impl Iterator<Item = (u64, &'a [u8])>,
) -> Result<Vec<u8>, String> {
    match key {
        ChunkKey::Surface(s) if s.frame_id == frame.frame_id && ends::dry_ends(states, s) => {
            Ok(gx_core::sheet::encode_empty_ends(s))
        }
        _ => compile_plain(frame, states, key, tiles),
    }
}

/// The answer to `key` by the path without ENDS: what [`compile`] answers
/// for every key it does not answer with ENDS, and for a key it does, what
/// it would answer without ENDS (the tests check that this is empty for
/// every tile below an ENDS tile).
pub fn compile_plain<'a>(
    frame: &Frame,
    states: &StateMap,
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
            let grids = Grids::of_states(states)
                .ok_or_else(|| "the state map's grid has no coarse grid".to_string())?;
            if !sheet::region(&grids, states, s).wet {
                return Ok(gx_core::sheet::encode_empty(s));
            }
            let src = Sources::decode(states, tiles)?;
            sheet::encode(s, &src).map_err(|e| e.to_string())
        }
        ChunkKey::Surface(s) => Ok(gx_core::sheet::encode_empty(s)),
    }
}

impl ModuleV2 for WaterModule {
    /// Slot 0 lists one frame, the one the layer fills.
    const FRAMES_SLOTS: &'static [FramesSlot] = &[FramesSlot { slot: 0, frames: 1 }];

    /// The layer has no layer slots: always empty.
    fn inputs(_req: &Request, _frames: &[FrameRecord]) -> Vec<InputEntry> {
        Vec::new()
    }

    /// The tiles the request's surface key reads over the compiled state
    /// map; none for every other key and for records that do not describe
    /// the frame.
    fn sources(req: &Request, frames: &[FrameRecord]) -> Vec<u64> {
        match Frame::from_records(frames) {
            Ok(f) => sources(&f, states::compiled(), &req.key),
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
            &frame,
            states::compiled(),
            &req.key,
            tiles.as_slice().iter().map(|t| (t.id, t.bytes)),
        )
        .map_err(|e| format!("{}: {e}", req.key))
    }
}

#[cfg(feature = "module")]
gx_module_v2!(WaterModule);
