//! The water tiler: builds the coarse tile pyramids of [`water_tiles`] and
//! uploads them to a hub as a source set.
//!
//! This is the producing side of `client-compute.md` section 5 (source
//! data) for the coarse tiles of `plan.md` (source tiles): section 5.3 says
//! a source set is made by a tool in the compiler's repository that reads
//! the raw dataset from local disk, writes tiles, uploads each with
//! `PUT /source/{hash}`, then uploads the manifest of section 5.1.
//!
//! - [`pyramid`]: the base level writer and the deterministic, resumable
//!   builder of the coarser levels, the manifest, and the summary.
//! - [`synth`]: the synthetic world as pyramids, for tests and timing.
//! - [`upload`]: the uploader.
//! - [`source`]: what the readers of measured datasets share: the source
//!   grid, bilinear resampling, the nearest point fill, `--box`, the cut.
//! - [`geoid`], [`sea_surface`], [`tides`], [`optics`]: the readers of the
//!   EGM2008, DTU21, EOT20, and MODIS-Aqua files (W1b brief items 1 to 4).
//! - [`land_water`]: the fine tiles cut from the raw GLO-30 tiles band by
//!   band: where water is on land and how high it stands (W2a brief item
//!   4).
//! - [`lake_depth`]: the GLOBathy index and the depth of lake and river
//!   samples in the band cut (W2b brief items 2 and 3).
//! - [`ice_sheet`]: the BedMachine ice sheets, their projection and their
//!   reader (W3a brief item 3).
//! - [`sea_ice`]: the yearly terms of sea ice from the NOAA/NSIDC
//!   concentration record, read and cut (W3c brief items 2 to 5).
//! - [`glaciers`]: the Randolph Glacier Inventory outlines, one glacier
//!   on the fine grid, and its estimated thickness (W3b1 brief items 1 to
//!   3).
//! - [`waves`]: the mean waves of each month from ERA5, read and cut (W8
//!   brief items 1 and 2).
//! - [`probe`]: values read back from a cut, to verify it.

#![warn(missing_docs)]

pub mod geoid;
pub mod glaciers;
pub mod ice_sheet;
pub mod lake_depth;
pub mod land_water;
pub mod optics;
pub mod probe;
pub mod pyramid;
pub mod sea_ice;
pub mod sea_surface;
pub mod source;
pub mod synth;
pub mod tides;
pub mod upload;
pub mod waves;
