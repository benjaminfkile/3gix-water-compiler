//! The ice module: the sheet of layer `ice`, a solid sheet stacked after
//! the water layer, whose top is the top of land ice, floating ice, and
//! sea ice (W7 brief item 2, `plan.md` layers and rhythms).
//!
//! A compiler module in the sense of `client-compute.md` sections 2.2 and
//! 10: a WebAssembly binary with no imports, built with `gx-module-guest`
//! to module ABI v2 (`client-compute.md` section 4.1), for a layer with
//! `sheet` true. Its output is sheet tiles (`matter-format.md` section 13)
//! on the keys and vertex grid of surface tiles (section 10).
//!
//! - [`IceModule`]: the module. Its layer reads one input, a frames slot
//!   with the record of the frame it fills (`matter-format.md` section
//!   11), as the water module's: `"inputs": [{"layer": "system", "frames":
//!   [4]}]`. `gx_inputs` returns an empty list; `gx_sources` lists the
//!   tiles a surface key reads ([`sheet::sources`]); `gx_compile` answers
//!   every key ([`compile`]).
//! - [`sheet`](mod@sheet): one surface tile's sheet, its values, and the
//!   tiles it reads.
//! - [`limits`]: the sea ice limits, compiled in.
//! - `conformance` (native only): the conformance vectors. The fixture
//!   tiles and the frame record are the water module's
//!   (`water_module::fixture`).
//!
//! The state map, the frame, the vertices, the fine sampling, and the
//! tide are the water module's, used as a library
//! ([`water_module::sheet`], [`water_module::states`]), so the two sheets
//! are built on the same samples and agree where they meet: over floating
//! ice the water's top is the ice's underside.
//!
//! What it answers (`client-compute.md` section 2.2, `matter-format.md`
//! section 13.6): a surface key of the record's frame gets a sheet tile,
//! or the empty sheet tile where no vertex nor its border ring holds ice;
//! a surface key of any other frame the empty sheet tile; a cell key the
//! empty section; the registry key the empty registry; a frame key the
//! empty record. The layer runs with `usesOrigin` false and `spanSeconds`
//! 0 (the tide and the year move the top through the rhythms).
//!
//! Sheet tiles are of version 3 (`matter-format.md` section 13.3: 16 bit
//! albedo). ENDS (W11 brief item 3, `matter-format.md` section 13.5): a
//! surface key of the frame whose widened box touches only all dry fine
//! tiles, or only all dry and all ocean ones while the whole box lies
//! between the sea ice limits ([`limits`]), is answered
//! `sheet::encode_empty_ends` and lists no sources ([`ends`]).

#![warn(missing_docs)]

#[cfg(not(target_arch = "wasm32"))]
pub mod conformance;
pub mod limits;
pub mod sheet;

use gx_core::frame_record::{self as record, FrameRecord};
use gx_core::key::ChunkKey;
use gx_core::key::SurfaceKey;
use gx_core::matter::{self, Compression, Section};
use gx_core::module_io::InputEntry;
use gx_core::registry::{self, Registry};
use gx_core::units::Meters;
#[cfg(feature = "module")]
use gx_module_guest::gx_module_v2;
use gx_module_guest::{FramesSlot, Input, ModuleV2, Request, Tiles};
use water_module::ends;
use water_module::sheet::{region, Grids, Sources};
use water_module::states;
use water_tiles::sea_ice_limits::SeaIceLimits;
use water_tiles::state::{StateMap, TileState};

pub use surface_geo::{Frame, FrameError};

/// The ice module (`client-compute.md` sections 4.1 and 10).
///
/// The request's origin and span are ignored. Every key but a frame key
/// needs the one non-empty frame record ([`Frame::from_records`]);
/// otherwise `gx_sources` lists no tiles and `gx_compile` fails with the
/// reason.
pub struct IceModule;

/// Whether the module answers `key` with the empty sheet tile flagged
/// ENDS over the state map `states` and the sea ice limits `limits`: every
/// level 0 fine tile under the key's widened box ([`ends::widened_bounds`])
/// grown by the reach of its samples ([`ends::reach_bounds`]) is all dry;
/// or every one is all dry or all ocean and the whole widened box lies
/// strictly between the limits. False
/// when `states` has no coarse grid.
pub fn ends(states: &StateMap, limits: &SeaIceLimits, key: &SurfaceKey) -> bool {
    let Some(g) = Grids::of_states(states) else {
        return false;
    };
    let b = ends::widened_bounds(key);
    let st = ends::fine_states(&g, states, ends::reach_bounds(&g, key, b));
    st.iter().all(|&s| s == TileState::Dry)
        || (st
            .iter()
            .all(|&s| matches!(s, TileState::Dry | TileState::Ocean))
            && limits.holds(b.0, b.1))
}

/// The tiles `key` reads in `frame` over the state map `states` (the
/// module's own is the water module's compiled one): the surface keys of
/// the frame only (see [`sheet::sources`]), none for a key answered with
/// ENDS ([`ends`], over the compiled limits).
pub fn sources(frame: &Frame, states: &StateMap, key: &ChunkKey) -> Vec<u64> {
    match (key, Grids::of_states(states)) {
        (ChunkKey::Surface(s), Some(g)) if s.frame_id == frame.frame_id => {
            if ends(states, limits::compiled(), s) {
                return Vec::new();
            }
            sheet::sources(&g, states, s)
        }
        _ => Vec::new(),
    }
}

/// The answer to `key` in `frame` from the passed tiles `(id, bytes)` over
/// the state map `states` (see the crate documentation). A surface key
/// that gets ENDS ([`ends`], over the compiled limits [`limits::compiled`])
/// is the empty sheet tile flagged ENDS; one whose fine tiles are all dry
/// is the empty sheet tile; both are read from the map alone.
pub fn compile<'a>(
    frame: &Frame,
    states: &StateMap,
    key: &ChunkKey,
    tiles: impl Iterator<Item = (u64, &'a [u8])>,
) -> Result<Vec<u8>, String> {
    match key {
        ChunkKey::Surface(s)
            if s.frame_id == frame.frame_id && ends(states, limits::compiled(), s) =>
        {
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
            if !region(&grids, states, s).wet {
                return Ok(gx_core::sheet::encode_empty(s));
            }
            let src = Sources::decode(states, tiles)?;
            sheet::encode(s, &src).map_err(|e| e.to_string())
        }
        ChunkKey::Surface(s) => Ok(gx_core::sheet::encode_empty(s)),
    }
}

impl ModuleV2 for IceModule {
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
gx_module_v2!(IceModule);
