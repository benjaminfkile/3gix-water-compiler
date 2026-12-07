//! Reading values back from a cut: `water-tiler sample`.
//!
//! The way to verify a cut against the checks the W1b brief gives for each
//! dataset (README, verifying a cut): the SI value of every channel of a
//! kind at one point, bilinear on the kind's base level
//! ([`water_tiles::sample::bilinear`]) from the tiles on disk. Only for
//! people; nothing here produces bytes for the hub.

use std::collections::BTreeMap;
use std::f64::consts::PI;
use std::path::Path;

use water_tiles::sample::tiles_for_region;
use water_tiles::{bilinear, Grid, Kind, TileKey};

use crate::pyramid::read_tile;

/// The SI value of every channel of `kind` at latitude `lat` and longitude
/// `lon` (degrees) on its base level, from the tiles under `out`.
pub fn sample_point(
    out: &Path,
    grid: Grid,
    kind: &Kind,
    lat: f64,
    lon: f64,
) -> Result<Vec<f64>, String> {
    let level = grid.base_level(kind.base_level);
    let (lat, lon) = (lat * PI / 180.0, lon * PI / 180.0);
    let mut tiles = BTreeMap::new();
    for id in tiles_for_region(&grid, kind, level, lat, lat, lon, lon) {
        let (tile, _) = read_tile(out, TileKey::from_id(id)).map_err(|e| e.to_string())?;
        tiles.insert(id, tile);
    }
    (0..kind.channels.len())
        .map(|ch| bilinear(&grid, kind, level, lat, lon, ch, &tiles).map_err(|e| e.to_string()))
        .collect()
}
