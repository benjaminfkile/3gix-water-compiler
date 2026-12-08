//! The module lists only tiles that exist (W5b brief items 1 and 4): over
//! the compiled state map, every id `gx_sources` lists is stored, and
//! `gx_compile` succeeds given exactly the listed tiles; a dry tile lists
//! nothing and is the empty sheet tile; the compiled map is the fixture's.

use gx_core::key::{ChunkKey, SurfaceKey};
use gx_core::sheet::encode_empty;
use water_module::cli::{key_at, radians};
use water_module::conformance::VECTORS;
use water_module::fixture::{self, FRAME_ID};
use water_module::sheet::Grids;
use water_module::{compile, sources, states};
use water_tiles::fine::FineKey;
use water_tiles::state::TileState;

/// Checks `key`: every listed id is stored, and compiling from exactly
/// those tiles succeeds. Returns the listed ids and the answer.
fn check(key: &ChunkKey) -> (Vec<u64>, Vec<u8>) {
    let map = states::compiled();
    let frame = fixture::frame();
    let ids = sources(&frame, map, key);
    for &id in &ids {
        if let Some(k) = FineKey::from_id(id) {
            assert_eq!(map.state_of(k), TileState::Stored, "{key}: {id:#x}");
        }
    }
    let tiles = fixture::tiles(&ids);
    let out = compile(
        &frame,
        map,
        key,
        tiles.iter().map(|(i, b)| (*i, b.as_slice())),
    )
    .unwrap_or_else(|e| panic!("{key}: {e}"));
    (ids, out)
}

#[test]
fn compiled_map_is_the_fixture_map() {
    assert_eq!(states::STATE_BYTES, fixture::state_map().encode());
    assert_eq!(states::compiled(), fixture::state_map());
    assert_eq!(Grids::of_states(states::compiled()), Some(Grids::REAL));
}

#[test]
fn every_vector_lists_stored_tiles_and_compiles_from_them() {
    for v in VECTORS.iter() {
        check(&v.key.parse().unwrap());
    }
}

#[test]
fn sweep_lists_stored_tiles_and_compiles_from_them() {
    // Sea, the coast and a lake of the fine world, land, both poles, and
    // the 180 degree line, at levels 0 to 12.
    let places = [
        (0.0, -150.0),
        (10.5, 20.15),
        (10.5, 20.2),
        (10.5, 20.5),
        (40.0, 60.0),
        (89.9, 0.0),
        (-89.9, 0.0),
        (5.0, 179.99),
        (-5.0, -179.99),
    ];
    let mut empty = 0;
    for level in 0..=12u8 {
        for (lat, lon) in places {
            let k = key_at(FRAME_ID, radians(lat), radians(lon), level);
            let (ids, out) = check(&ChunkKey::Surface(k));
            if ids.is_empty() {
                let want = if water_module::ends::dry_ends(states::compiled(), &k) {
                    gx_core::sheet::encode_empty_ends(&k)
                } else {
                    encode_empty(&k)
                };
                assert_eq!(out, want, "{k:?}");
                empty += 1;
            }
        }
    }
    assert!(empty > 0, "the sweep holds a dry tile");
}

#[test]
fn a_dry_tile_lists_nothing_and_is_empty() {
    let v = VECTORS.iter().find(|v| v.name == "07-dry").unwrap();
    let key: ChunkKey = v.key.parse().unwrap();
    let (ids, out) = check(&key);
    assert!(ids.is_empty());
    let ChunkKey::Surface(s) = key else {
        panic!("a surface key")
    };
    let s: SurfaceKey = s;
    // Dry land all round: flagged ENDS.
    assert_eq!(out, gx_core::sheet::encode_empty_ends(&s));
    assert!(v.tiles().unwrap().len() <= 8);
}
