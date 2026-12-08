//! The frame, geodesy, and vertex placement the water compiler's modules
//! share (the water module and the waves module, `plan.md` layers `water`
//! and `waves`), so a vertex's latitude and longitude are bit for bit the
//! same in both.
//!
//! - [`frame`]: which frame a module fills, from the frame record
//!   (`matter-format.md` section 11).
//! - [`geodesy`]: the WGS84 ellipsoid and a deterministic inverse tangent.
//! - [`vertex`]: the latitude and longitude of a surface tile's vertices
//!   (`matter-format.md` section 10.1), the box they span, the vertex
//!   spacing of a level, and the frame axes of east and north at a place.

#![warn(missing_docs)]

pub mod frame;
pub mod geodesy;
pub mod vertex;

pub use frame::{Frame, FrameError};
