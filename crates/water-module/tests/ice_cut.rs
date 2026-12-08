//! A key over the border between stored and coarse places of a pyramid
//! the tiler cut with an ice sheet (W3a2 brief item 5): the synthetic ice
//! world of the tiler's tests, cut, finished, and given the coarse kinds by
//! `synth`, compiles from the sources the module lists.

#[path = "../../water-tiler/tests/common/ice_world.rs"]
mod ice_world;

use gx_core::key::ChunkKey;
use gx_core::validate::LayerKind;
use gx_core::validate_for_kind;
use water_module::cli::{key_at, radians, Store};
use water_module::fixture::FRAME_ID;
use water_tiler::land_water::{cut_band_ice, finish_ice, IceFiles};
use water_tiler::pyramid::Options;
use water_tiler::synth::synth;
use water_tiles::fine::{FineKey, FINE_LEVELS};
use water_tiles::Grid;

#[test]
fn a_key_over_stored_and_coarse_ice_compiles() {
    let raw = ice_world::tmp("wm-ice-raw");
    let geoid = ice_world::tmp("wm-ice-geoid");
    let dir = ice_world::tmp("wm-ice-out");
    let ice = ice_world::tmp("wm-ice-file").join("south.nc");
    ice_world::write_raw(&raw);
    ice_world::write_geoid(&geoid);
    ice_world::write_ice(&ice);
    let files = IceFiles {
        south: Some(ice),
        north: None,
    };
    let g = ice_world::grid();
    cut_band_ice(&g, 0, &raw, &geoid, &dir, None, None, &files, 4).unwrap();
    finish_ice(&dir, &g, &files, 4).unwrap();
    let opts = Options {
        threads: 2,
        ..Options::default()
    };
    synth(&dir, Grid::new(960, 1920).unwrap(), opts).unwrap();
    let store = Store::Dir(dir.clone());
    let states = store.states().unwrap();
    // Level 0 tile (15, 18), the island's, is stored and (15, 19) coarse:
    // their border is at 33.75 E.
    assert_eq!(
        states.state(0, 15, 19),
        water_tiles::state::TileState::Coarse
    );
    assert_eq!(
        states.state(0, 15, 18),
        water_tiles::state::TileState::Stored
    );
    for level in [11u8, 12, 13] {
        let key = key_at(FRAME_ID, radians(-80.0), radians(33.75), level);
        let ids = store.sources(&key).unwrap();
        let fine: Vec<FineKey> = ids.iter().filter_map(|&id| FineKey::from_id(id)).collect();
        assert!(
            fine.iter().any(|k| k.level == FINE_LEVELS),
            "{key}: no level 4 tile in {fine:?}"
        );
        assert!(
            fine.iter().any(|k| k.level < FINE_LEVELS),
            "{key}: no stored finer tile in {fine:?}"
        );
        let c = ChunkKey::Surface(key);
        let bytes = store.compile(&c).unwrap_or_else(|e| panic!("{c}: {e}"));
        assert_eq!(
            validate_for_kind(&c.to_string(), &bytes, LayerKind::Sheet),
            Ok(())
        );
    }
    for d in [raw, geoid, dir] {
        std::fs::remove_dir_all(d).unwrap();
    }
}
