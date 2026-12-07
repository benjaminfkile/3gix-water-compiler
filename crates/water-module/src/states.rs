//! The state map compiled into the module (W5b brief item 1).
//!
//! `client-compute.md` section 5.2: a module may only ask for source tiles
//! the manifest lists, and `gx_sources` is passed no tiles, so the module
//! carries the state map of the cut it reads ([`water_tiles::state`]), as
//! the terrain module carries its presence map. The bytes are
//! `data/fine-state.3gwm`: in this repository the fixture world's map on
//! the real grids ([`crate::fixture::state_map`], written by
//! `water-module fixture-state FILE`); for a real layer, the
//! `tiles/fine/state.3gwm` of the cut whose manifest the layer uses,
//! copied over it before the module is built. A new cut of the fine tiles
//! is a new module version.

use std::sync::OnceLock;

use water_tiles::state::StateMap;

/// The compiled state map's bytes, `data/fine-state.3gwm`.
pub const STATE_BYTES: &[u8] = include_bytes!("../data/fine-state.3gwm");

/// The compiled state map, decoded once.
pub fn compiled() -> &'static StateMap {
    static MAP: OnceLock<StateMap> = OnceLock::new();
    MAP.get_or_init(|| StateMap::decode(STATE_BYTES).expect("the compiled state map is valid"))
}
