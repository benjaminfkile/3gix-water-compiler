//! The module reads a directory `water-tiler synth` made on small grids
//! (W5 brief item 8): its grids come from the directory's state map, and
//! the tiles of the fine world's region compile to valid sheet tiles.

use gx_core::key::ChunkKey;
use gx_core::sheet::{self, Sheet};
use gx_core::validate::LayerKind;
use gx_core::validate_for_kind;
use water_module::cli::{key_at, radians, Store};
use water_module::fixture::FRAME_ID;
use water_tiler::land_water::fine_grid;
use water_tiler::pyramid::Options;
use water_tiler::synth::{synth, synth_fine};
use water_tiles::Grid;

#[test]
fn a_small_synth_directory_compiles() {
    let dir = std::env::temp_dir().join(format!("water-module-synth-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let fine = fine_grid(15_360, 30_720).unwrap();
    let opts = Options {
        threads: 2,
        ..Options::default()
    };
    synth_fine(&dir, &fine, 2).unwrap();
    synth(&dir, Grid::new(960, 1920).unwrap(), opts).unwrap();
    let store = Store::Dir(dir.clone());
    let grids = store.grids().unwrap();
    assert_eq!((grids.fine.rows(), grids.coarse.rows()), (15_360, 960));
    // A lake, the coast, and open sea of the fine world's region.
    let mut kinds = Vec::new();
    for (lat, lon, level) in [(10.5, 20.5, 11), (10.5, 20.2, 12), (10.5, 20.1, 10)] {
        let key = key_at(FRAME_ID, radians(lat), radians(lon), level);
        let c = ChunkKey::Surface(key);
        let bytes = store.compile(&c).unwrap();
        assert_eq!(
            validate_for_kind(&c.to_string(), &bytes, LayerKind::Sheet),
            Ok(())
        );
        match sheet::decode(&key, &bytes).unwrap() {
            Sheet::Tile(t) => kinds.push(t.rhythm_rates.len()),
            Sheet::Empty(_) => panic!("{c}: water there"),
        }
    }
    assert_eq!(kinds, [0, 16, 16]);
    std::fs::remove_dir_all(&dir).unwrap();
}
