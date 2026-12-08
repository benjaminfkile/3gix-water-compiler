//! Coarse places (W3a brief item 2): over a hand-built pyramid whose level
//! 0 tiles around the fixture's stored region are coarse, the module lists
//! the level 4 tile those places read and compiles a key that mixes stored
//! and coarse places from exactly the listed tiles.

use gx_core::key::ChunkKey;
use gx_core::sheet::encode_empty;
use water_module::cli::{key_at, radians};
use water_module::fixture::{self, FRAME_ID};
use water_module::{compile, sources};
use water_tiles::fine::{class, FineKey, FineTile, Stored};
use water_tiles::state::{StateMap, TileState};

/// The level 4 tile over the fixture's stored region.
const ICE: FineKey = FineKey {
    level: 4,
    row: 19,
    col: 50,
};

/// The fixture's map with every level 0 tile of [`ICE`] coarse except the
/// stored ones.
fn map() -> StateMap {
    let f = fixture::state_map();
    let (rows, cols) = (f.grid().tile_rows(0), f.grid().tile_cols(0));
    let mut s = f.level0().to_vec();
    for r in 304..320usize {
        for c in 800..816usize {
            let i = r * cols as usize + c;
            if s[i] != TileState::Stored {
                s[i] = TileState::Coarse;
            }
        }
    }
    StateMap::new(rows, cols, s).unwrap()
}

/// Made-up floating ice 4800 m thick with its top at 2000 m (the water
/// module draws the sea under floating ice, not under land ice).
fn ice_tile() -> FineTile {
    FineTile::filled(
        ICE,
        Stored {
            class: class::FLOATING_ICE,
            fraction: 255,
            surface: 2_000_000,
            depth: 48_000,
        },
    )
}

#[test]
fn a_key_over_stored_and_coarse_places_lists_and_compiles() {
    let m = map();
    assert_eq!(m.state(0, 315, 802), TileState::Coarse);
    assert_eq!(m.state(0, 316, 802), TileState::Stored);
    let frame = fixture::frame();
    // Level 0 row 315 (coarse) ends and row 316 (stored) begins at 11
    // degrees north.
    for (lat, level) in [(11.0, 14u8), (11.1, 14), (11.0, 12)] {
        let key = ChunkKey::Surface(key_at(FRAME_ID, radians(lat), radians(20.5), level));
        let ids = sources(&frame, &m, &key);
        assert!(ids.contains(&ICE.id()), "{key}");
        for &id in &ids {
            if let Some(k) = FineKey::from_id(id) {
                assert_eq!(m.state_of(k), TileState::Stored, "{key}: {k}");
            }
        }
        let ice = ice_tile().encode();
        let tiles: Vec<(u64, Vec<u8>)> = fixture::tiles(
            &ids.iter()
                .copied()
                .filter(|&id| id != ICE.id())
                .collect::<Vec<_>>(),
        )
        .into_iter()
        .chain([(ICE.id(), ice)])
        .collect();
        let out = compile(
            &frame,
            &m,
            &key,
            tiles.iter().map(|(i, b)| (*i, b.as_slice())),
        )
        .unwrap_or_else(|e| panic!("{key}: {e}"));
        if let ChunkKey::Surface(s) = key {
            assert_ne!(out, encode_empty(&s), "{key}");
        }
        // Without the level 4 tile it fails.
        let short: Vec<&(u64, Vec<u8>)> = tiles.iter().filter(|(i, _)| *i != ICE.id()).collect();
        assert!(compile(
            &frame,
            &m,
            &key,
            short.iter().map(|(i, b)| (*i, b.as_slice()))
        )
        .is_err());
    }
}
