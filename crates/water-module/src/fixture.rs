//! Fixture tiles: the synthetic world of [`water_tiles::fixture`] on the
//! real grids ([`Grids::REAL`]), for the tests, the conformance vectors,
//! `describe --fixture`, and `bench`.
//!
//! The module asks for tiles by their real ids. The fixtures fill any of
//! them, at any level, at each lattice sample's center: coarse tiles from
//! [`water_tiles::fixture::world`]; fine tiles from
//! [`water_tiles::fixture::fine_world`] inside its region (latitudes 10 to
//! 11 degrees, longitudes 20 to 21) with the ice of [`ice_at`] laid over
//! it (floating ice on the sea and land ice behind it), and elsewhere from the state of the
//! level 0 tile holding the sample, which is all ocean where the coarse
//! world is sea at the tile's center and all dry otherwise
//! ([`state_map`]). Coarser levels are the same world sampled coarser,
//! not built by the pyramid's rules, which is all the module's tests need.
//! `water-tiler synth` builds the same kind of world as a directory on
//! small grids; [`crate::cli`] reads either.
//!
//! The tides (coarse kind 3) hold the world's values only in the
//! constituents of [`TIDE_CONSTITUENTS`] and zeros in the rest, so the
//! conformance vectors' tiles compress (W5b brief item 3).
//!
//! [`state_map`] is the map the module compiles in
//! (`data/fine-state.3gwm`, [`crate::states`]); a test pins that the two
//! agree. [`record`] is the frame record the system layer answers for the
//! frame the module fills. Nothing here is on the module's output path.

use std::collections::BTreeMap;
use std::sync::OnceLock;

use gx_core::frame_record::FrameRecord;
use gx_core::units::{Kilograms, Meters, Vec3};
use water_tiles::coarse::Kind;
use water_tiles::coarse::{tide_channel, TIDES};
use water_tiles::fine::{FineKey, FineTile, Stored, FINE_TILE_SIZE};
use water_tiles::fixture::{fine_region, fine_world, is_sea, world, MAX_CHANNELS};
use water_tiles::grid::{TILE_SAMPLES, TILE_SIZE};
use water_tiles::state::{StateMap, TileState};
use water_tiles::{Grid, Tile, TileKey};

use crate::frame::Frame;
use crate::sheet::Grids;

/// The frame id the system module gives the frame the fixture describes:
/// test data, not a module constant.
pub const FRAME_ID: u64 = 4;

/// The record of frame [`FRAME_ID`] as the system module answers it
/// (`matter-format.md` section 11).
pub fn record() -> FrameRecord {
    record_of(FRAME_ID)
}

/// The same record naming frame `frame_id`.
pub fn record_of(frame_id: u64) -> FrameRecord {
    FrameRecord {
        empty: false,
        frame_id,
        parent_frame_id: 0,
        root_extent: Meters::new(5.096808e7),
        max_depth: 6,
        mass: Kilograms::new(5.972168399787584e24),
        j2: 0.00108263,
        reference_radius: Meters::new(6378137.0),
        principal_moments: Vec3::new(
            7.992584813748298e37,
            7.992584813748298e37,
            8.018887480921225e37,
        ),
    }
}

/// The [`Frame`] of [`record`].
pub fn frame() -> Frame {
    Frame::from_record(&record()).expect("the system module's record of the frame")
}

const GRIDS: Grids = Grids::REAL;

/// The coarse world is sea at latitude and longitude in degrees.
fn sea_at(lat: f64, lon: f64) -> bool {
    is_sea((lon + 180.0) / 360.0, (90.0 - lat) / 180.0)
}

/// The fixture's state map on [`Grid::FINE`]: the level 0 tiles of the
/// fine world's region stored, the rest all ocean where the coarse world
/// is sea at the tile's center, all dry otherwise.
pub fn state_map() -> &'static StateMap {
    static MAP: OnceLock<StateMap> = OnceLock::new();
    MAP.get_or_init(|| {
        let g = GRIDS.fine;
        let (rows, cols) = (g.tile_rows(0), g.tile_cols(0));
        let region = fine_region();
        let span = f64::from(FINE_TILE_SIZE) * 180.0 / f64::from(g.rows());
        let mut states = Vec::with_capacity(rows as usize * cols as usize);
        for r in 0..rows {
            for c in 0..cols {
                let lat = 90.0 - (f64::from(r) + 0.5) * span;
                let lon = -180.0 + (f64::from(c) + 0.5) * span;
                states.push(if region.contains(&(r, c)) {
                    TileState::Stored
                } else if sea_at(lat, lon) {
                    TileState::Ocean
                } else {
                    TileState::Dry
                });
            }
        }
        StateMap::new(rows, cols, states).expect("the fine grid's shape")
    })
}

/// Floating ice of the fixture: latitudes 10.6 to 10.9 degrees,
/// longitudes 20.2 to 20.3, its front on the sea at 20.2; made-up top 40 m
/// and thickness 360 m.
pub const FLOATING: ([f64; 2], [f64; 2]) = ([10.6, 10.9], [20.2, 20.3]);

/// Land ice of the fixture: latitudes 10.6 to 10.9 degrees, longitudes
/// 20.3 to 20.6 (on the floating ice's landward side); made-up top rising
/// from 300 m by 2000 m per degree east, thickness 500 m.
pub const LAND_ICE: ([f64; 2], [f64; 2]) = ([10.6, 10.9], [20.3, 20.6]);

/// The fixture's ice at latitude and longitude in degrees, if any
/// ([`FLOATING`], [`LAND_ICE`]). It lies over the fine world's land and
/// over one of its lakes.
pub fn ice_at(lat: f64, lon: f64) -> Option<Stored> {
    let inside = |(la, lo): ([f64; 2], [f64; 2])| {
        (la[0]..la[1]).contains(&lat) && (lo[0]..lo[1]).contains(&lon)
    };
    if inside(FLOATING) {
        return Some(Stored {
            class: water_tiles::fine::class::FLOATING_ICE,
            fraction: 255,
            surface: 40_000,
            depth: 3_600,
        });
    }
    if inside(LAND_ICE) {
        return Some(Stored {
            class: water_tiles::fine::class::LAND_ICE,
            fraction: 255,
            surface: (300_000.0 + 2_000_000.0 * (lon - LAND_ICE.1[0])).floor() as i32,
            depth: 5_000,
        });
    }
    None
}

/// The fine world at latitude and longitude in degrees, with its ice.
fn fine_at(lat: f64, lon: f64) -> Stored {
    if (10.0..11.0).contains(&lat) && (20.0..21.0).contains(&lon) {
        return ice_at(lat, lon).unwrap_or_else(|| fine_world(lat, lon));
    }
    let g = GRIDS.fine;
    let span = f64::from(FINE_TILE_SIZE) * 180.0 / f64::from(g.rows());
    let r = (((90.0 - lat) / span).floor() as u32).min(g.tile_rows(0) - 1);
    let c = (((lon + 180.0) / span).floor() as u32).min(g.tile_cols(0) - 1);
    match state_map().state(0, r, c) {
        TileState::Ocean => Stored::OCEAN,
        _ => Stored::default(),
    }
}

/// The fixture fine tile with key `key`.
pub fn fine_tile(key: FineKey) -> FineTile {
    let g = GRIDS.fine;
    match state_map().state_of(key) {
        TileState::Dry => return FineTile::filled(key, Stored::default()),
        TileState::Ocean => return FineTile::filled(key, Stored::OCEAN),
        // The fixture world has no coarse tile.
        TileState::Stored | TileState::Coarse => {}
    }
    let n = g.tile_size();
    if key.level == 0 {
        // The fine world's tile, with the ice laid over it at the same
        // sample centers.
        let mut t = water_tiles::fixture::fine_tile(key.row, key.col);
        let per_degree = f64::from(g.rows()) / 180.0;
        for i in 0..n {
            let lat = 90.0 - (f64::from(key.row * n + i) + 0.5) / per_degree;
            for j in 0..n {
                let lon = -180.0 + (f64::from(key.col * n + j) + 0.5) / per_degree;
                if let Some(ice) = ice_at(lat, lon) {
                    let k = (i * n + j) as usize;
                    t.class[k] = ice.class;
                    t.fraction[k] = ice.fraction;
                    t.surface[k] = ice.surface;
                    t.depth[k] = ice.depth;
                }
            }
        }
        return t;
    }
    let mut samples = Vec::with_capacity(water_tiles::fine::FINE_TILE_SAMPLES);
    for i in 0..n {
        let r = g.lattice_row(key.level, i64::from(key.row * n + i));
        for j in 0..n {
            let c = g.lattice_col(key.level, i64::from(key.col * n + j));
            let (lat, lon) = g.center(key.level, r, c);
            samples.push(fine_at(lat.to_degrees(), lon.to_degrees()));
        }
    }
    FineTile::from_samples(key, &samples)
}

/// The constituents (indices of [`water_tiles::coarse::CONSTITUENTS`])
/// whose tide values the fixture keeps: K1 and M2, one diurnal and one
/// semidiurnal. The others are zero.
pub const TIDE_CONSTITUENTS: [usize; 2] = [2, 4];

/// Whether channel `ch` of `kind` is kept: every channel but the tide
/// values of constituents outside [`TIDE_CONSTITUENTS`].
fn kept(kind: &Kind, ch: usize) -> bool {
    kind.id != TIDES.id
        || kind.valid == Some(ch)
        || TIDE_CONSTITUENTS
            .iter()
            .any(|&k| ch == tide_channel(k, false) || ch == tide_channel(k, true))
}

/// Lattice samples along a side of the blocks the fixture's coarse tiles
/// are constant over: each block takes the world at its center, so the
/// tiles compress (W5b brief item 3).
pub const COARSE_BLOCK: u32 = 8;

/// The center of the block of lattice index `i`, as a fraction of `n`.
fn block_center(i: u32, n: f64) -> f64 {
    let b = i - i % COARSE_BLOCK;
    ((f64::from(b) + 0.5 * f64::from(COARSE_BLOCK)) / n).min(1.0)
}

/// The fixture coarse tile with key `key`, on any level of
/// [`Grid::WATER`]: the world at the center of each sample's block of
/// [`COARSE_BLOCK`] lattice samples.
pub fn coarse_tile(key: TileKey) -> Tile {
    let g: Grid = GRIDS.coarse;
    let kind: &Kind = Kind::from_id(key.kind).expect("a coarse kind");
    let n = kind.channels.len();
    let rows = f64::from(g.data_rows(key.level));
    let cols = f64::from(g.wrap_cols(key.level));
    let mut values = vec![0i32; n * TILE_SAMPLES];
    let mut one = [0i32; MAX_CHANNELS];
    for i in 0..TILE_SIZE {
        let r = g.lattice_row(key.level, i64::from(key.row * TILE_SIZE + i));
        let v = block_center(r, rows);
        for j in 0..TILE_SIZE {
            let c = g.lattice_col(key.level, i64::from(key.col * TILE_SIZE + j))
                % g.wrap_cols(key.level);
            let u = block_center(c, cols);
            world(kind, u, v, &mut one);
            let k = (i * TILE_SIZE + j) as usize;
            for ch in 0..n {
                if kept(kind, ch) {
                    values[ch * TILE_SAMPLES + k] = one[ch];
                }
            }
        }
    }
    Tile::from_values(key, &values).expect("a full tile of in-range values")
}

/// The encoded bytes of the fixture source with id `id`.
pub fn tile_bytes(id: u64) -> Vec<u8> {
    static CACHE: OnceLock<std::sync::Mutex<BTreeMap<u64, Vec<u8>>>> = OnceLock::new();
    let cache = CACHE.get_or_init(Default::default);
    if let Some(b) = cache.lock().expect("cache").get(&id) {
        return b.clone();
    }
    let b = if let Some(k) = FineKey::from_id(id) {
        fine_tile(k).encode()
    } else {
        coarse_tile(TileKey::from_id(id)).encode()
    };
    cache.lock().expect("cache").insert(id, b.clone());
    b
}

/// The fixture sources with these ids, `(id, bytes)`.
pub fn tiles(ids: &[u64]) -> Vec<(u64, Vec<u8>)> {
    ids.iter().map(|&id| (id, tile_bytes(id))).collect()
}
