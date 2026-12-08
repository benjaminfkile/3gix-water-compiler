//! The sea ice limits compiled into the module (W11 brief item 3).
//!
//! The two latitudes outside which sea ice can occur
//! ([`water_tiles::sea_ice_limits`]), data and not code: the bytes are
//! `data/sea-ice-limits.3gsl`. In this repository it is the fixture's
//! (written by `ice-module fixture-limits FILE` from the water module's
//! fixture tiles of kind 5); for a real layer, the file `water-tiler
//! sea-ice-limits` writes from the cut of kind 5 whose manifest the layer
//! uses, copied over it before the module is built, with the water
//! module's `data/fine-state.3gwm` replaced from the same cut. A new cut is
//! a new module version.

use std::sync::OnceLock;

use water_tiles::sea_ice_limits::SeaIceLimits;

/// The compiled limits' bytes, `data/sea-ice-limits.3gsl`.
pub const LIMITS_BYTES: &[u8] = include_bytes!("../data/sea-ice-limits.3gsl");

/// The compiled limits, decoded once.
pub fn compiled() -> &'static SeaIceLimits {
    static LIMITS: OnceLock<SeaIceLimits> = OnceLock::new();
    LIMITS.get_or_init(|| {
        SeaIceLimits::decode(LIMITS_BYTES).expect("the compiled sea ice limits are valid")
    })
}
