//! ENDS: which keys the layers answer with an empty tile that says every
//! tile below it is empty too (W11 brief item 3, `matter-format.md`
//! sections 12.4 and 13.5, `client-compute.md` section 2.4).
//!
//! A key's widened box ([`widened_bounds`]) is the latitude and longitude
//! box of its vertices `-1` to `65`: its square widened on every side by
//! one quad of its level, spanning every longitude when the key holds a
//! pole. Over one face square the latitude and longitude of the face's
//! grid lines are monotone between grid vertices (on faces 0 to 3 the
//! latitude grows with `|t|` and falls with `|s|`, the longitude follows
//! `s`; on faces 4 and 5 the latitude falls with `s^2 + t^2` and the
//! longitude turns with `t / s`), so the box of the vertices holds every
//! point of the widened square, and every vertex, border ring, and parent
//! ring of every tile below the key.
//!
//! The state of a place is the fine grid's state map ([`crate::states`]).
//! The brief's rule is that every level 0 fine tile touching the widened
//! box is all dry. A key samples the fine pyramid on its own fine level
//! ([`Levels::of`]), coarser than level 0, and a bilinear sample there
//! reads samples up to one and a half of that level's spacings from the
//! vertex, whose cells reach two spacings from it: past one quad. So the
//! box the rule reads ([`reach_bounds`]) is the widened box grown by
//! [`REACH`] samples of the key's own fine level on every side, and its
//! state is read on the coarsest level the map holds
//! ([`water_tiles::fine::FINE_LEVELS`] `- 1`, [`fine_states`]): a tile
//! there is all dry only when every level 0 tile below it is. Every tile
//! below the key samples finer fine levels inside the key's widened box,
//! so every sample any of them reads lies in that grown box. A coarse
//! place (an ice sheet) is never all dry: water may lie under floating
//! ice.
//!
//! - The water module and the waves module: ENDS where every one is all
//!   dry ([`dry_ends`]): no water, and no sea, no waves.
//! - The ice module adds its own rule over the sea ice limits (the ice
//!   module's `ends`).

use core::f64::consts::FRAC_PI_2;

use gx_core::key::SurfaceKey;
use gx_core::surface::TILE_QUADS;
use water_tiles::coarse::TileKey;
use water_tiles::fine::{FineKey, FINE_LEVELS};
use water_tiles::state::{StateMap, TileState};

use crate::sheet::{uniform_state, Grids, Levels};
use surface_geo::vertex::bounds_of;

/// The widened box of `key`: `(lat_lo, lat_hi, lon_lo, lon_hi)`, radians,
/// of its vertices `-1` to `65` (module documentation).
pub fn widened_bounds(key: &SurfaceKey) -> (f64, f64, f64, f64) {
    bounds_of(key, -1, TILE_QUADS as i64 + 1)
}

/// Samples of the key's own fine level the box the ENDS rules read
/// reaches past the widened box on every side.
pub const REACH: f64 = 2.0;

/// The box `b` grown by [`REACH`] samples of the fine level of `key`
/// ([`fine_level`]) on every side, the latitudes clamped to the poles.
pub fn reach_bounds(
    grids: &Grids,
    key: &SurfaceKey,
    b: (f64, f64, f64, f64),
) -> (f64, f64, f64, f64) {
    let m = REACH * grids.fine.spacing(fine_level(grids, key));
    (
        (b.0 - m).max(-FRAC_PI_2),
        (b.1 + m).min(FRAC_PI_2),
        b.2 - m,
        b.3 + m,
    )
}

/// The states of the tiles of the coarsest level the map `states` holds
/// that touch the box `(lat_lo, lat_hi, lon_lo, lon_hi)` (radians),
/// neighbours included, in the order the grid lists them.
pub fn fine_states(grids: &Grids, states: &StateMap, b: (f64, f64, f64, f64)) -> Vec<TileState> {
    let top = FINE_LEVELS - 1;
    grids
        .fine
        .tiles_for_region(0, top, b.0, b.1, b.2, b.3)
        .into_iter()
        .map(|id| {
            let k = FineKey::from_grid_key(TileKey::from_id(id));
            uniform_state(states, k.level, k.row, k.col)
        })
        .collect()
}

/// The fine level `key` samples at its own vertices ([`Levels::of`]).
pub fn fine_level(grids: &Grids, key: &SurfaceKey) -> u8 {
    Levels::of(grids, key).0.fine
}

/// Whether every level 0 fine tile under the box `b` of `key`, grown by
/// the reach of the key's samples ([`reach_bounds`]), is all dry.
pub fn all_dry(
    grids: &Grids,
    states: &StateMap,
    key: &SurfaceKey,
    b: (f64, f64, f64, f64),
) -> bool {
    fine_states(grids, states, reach_bounds(grids, key, b))
        .iter()
        .all(|&s| s == TileState::Dry)
}

/// Whether the water module (and the waves module) answers `key` with the
/// empty tile flagged ENDS: every level 0 fine tile under its widened box,
/// grown by the reach of its samples, is all dry (module documentation).
/// False when `states` has no coarse grid.
pub fn dry_ends(states: &StateMap, key: &SurfaceKey) -> bool {
    match Grids::of_states(states) {
        Some(g) => all_dry(&g, states, key, widened_bounds(key)),
        None => false,
    }
}
