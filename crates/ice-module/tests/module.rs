//! The ice module (W7 brief item 3) over the water module's fixture tiles
//! (`water_module::fixture`: land ice and floating ice laid over the fine
//! world, and the coarse world's made-up sea ice terms):
//!
//! - the conformance vectors in `conformance/ice/` are what the module
//!   computes, and every answer passes the core library's sheet layer
//!   check (`scripts/ci.sh` runs the same vectors through the built
//!   WebAssembly module natively and under Node, so native and wasm give
//!   the same bytes). To refresh the vectors after an intended change, run
//!   `cargo run -p ice-module --release -- conformance conformance/ice`
//!   and review the diff;
//! - inside land ice, across its edge, across a floating front (where the
//!   water module's top is the ice's underside), open sea with winter ice
//!   and with ice all year, sea without ice, and a key over coarse places;
//! - sea ice in time, by the core library's rhythm evaluation;
//! - the tide's terms of floating ice and sea ice are the water module's.

use std::path::Path;

use gx_core::key::{ChunkKey, SurfaceKey};
use gx_core::sheet::{self, rhythm_at, rhythm_grid, rhythm_phases, Sheet, SheetTile, State};
use gx_core::validate::LayerKind;
use gx_core::validate_for_kind;
use ice_module::conformance::{files, VECTORS};
use ice_module::sheet::{
    sea_ice_extinction, IceLevels, SeaIce, DENSITY, EXTINCTION, FREEBOARD, FULL_COVER,
    FULL_COVER_TRANSMITTANCE, HALF_YEARLY, YEARLY,
};
use ice_module::{compile, sources};
use water_module::cli::{key_at, radians};
use water_module::fixture::{self, FRAME_ID};
use water_module::sheet::{lat_lon, tide_terms, Sources};
use water_module::states;
use water_tiles::fine::{class, FineKey, FineTile, Stored};
use water_tiles::state::{StateMap, TileState};

const DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../conformance/ice");

/// The answers of the ice module and of the water module to `key`.
fn both(key: &str) -> (Vec<u8>, Vec<u8>) {
    let key: ChunkKey = key.parse().unwrap();
    let frame = fixture::frame();
    let m = states::compiled();
    let run = |ids: Vec<u64>, water: bool| {
        let tiles = fixture::tiles(&ids);
        let it = tiles.iter().map(|(i, b)| (*i, b.as_slice()));
        if water {
            water_module::compile(&frame, m, &key, it).unwrap()
        } else {
            compile(&frame, m, &key, it).unwrap()
        }
    };
    (
        run(sources(&frame, m, &key), false),
        run(water_module::sources(&frame, m, &key), true),
    )
}

fn decode(key: &str, bytes: &[u8]) -> Option<Box<SheetTile>> {
    let ChunkKey::Surface(s) = key.parse().unwrap() else {
        panic!("a surface key")
    };
    match sheet::decode(&s, bytes).unwrap() {
        Sheet::Empty(_) => None,
        Sheet::Tile(t) => Some(t),
    }
}

fn surface(key: &str) -> SurfaceKey {
    match key.parse().unwrap() {
        ChunkKey::Surface(s) => s,
        _ => panic!("a surface key"),
    }
}

#[test]
fn checked_in_vectors_match() {
    let dir = Path::new(DIR);
    let generated = files().unwrap();
    let mut on_disk: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .collect();
    on_disk.sort();
    let names: Vec<&String> = generated.iter().map(|(n, _)| n).collect();
    assert_eq!(on_disk.iter().collect::<Vec<_>>(), names);
    for (name, bytes) in &generated {
        let disk = std::fs::read(dir.join(name)).unwrap();
        assert!(&disk == bytes, "conformance/ice/{name} differs");
    }
}

#[test]
fn every_answer_passes_the_sheet_layer_check_and_is_the_library() {
    for v in VECTORS.iter() {
        let answer = v.answer().unwrap();
        assert_eq!(
            validate_for_kind(v.key, &answer, LayerKind::Sheet),
            Ok(()),
            "{}",
            v.name
        );
        let key: ChunkKey = v.key.parse().unwrap();
        if matches!(key, ChunkKey::Frame(_)) {
            continue;
        }
        let ids = sources(&fixture::frame(), states::compiled(), &key);
        assert_eq!(v.sources().unwrap(), ids, "{}", v.name);
        let tiles = fixture::tiles(&ids);
        let direct = compile(
            &fixture::frame(),
            states::compiled(),
            &key,
            tiles.iter().map(|(id, b)| (*id, b.as_slice())),
        )
        .unwrap();
        assert_eq!(answer, direct, "{}", v.name);
    }
}

#[test]
fn land_ice_is_solid_with_its_top_and_no_rhythms() {
    // Inside: every vertex present, top 300 m + 2000 m per degree east.
    let k = "s-4-0-12-2811-2460";
    let (ice, _) = both(k);
    let t = decode(k, &ice).unwrap();
    assert_eq!(t.state, State::Solid);
    assert_eq!(t.density, DENSITY);
    assert!(t.rhythm_rates.is_empty());
    assert!(t.presence.iter().all(|&p| p == 255));
    let s = surface(k);
    let (lat, lon) = lat_lon(&s, 32, 32);
    let want = 300.0 + 2000.0 * (lon.to_degrees() - 20.3);
    assert!(
        (f64::from(t.top(32, 32)) - want).abs() < 1.0,
        "{}",
        t.top(32, 32)
    );
    assert!((10.6..10.9).contains(&lat.to_degrees()));
    // Across its edge on land: some vertices present, some not; the top
    // where not present continues the ice's.
    let k = "s-4-0-12-2811-2454";
    let t = decode(k, &both(k).0).unwrap();
    let n = t.presence.iter().filter(|&&p| p > 0).count();
    assert!(n > 0 && n < t.presence.len(), "{n}");
    assert!(t.top.iter().all(|&h| h > 299.0));
    // Land ice has the extinction of ice in every band.
    let land = sheet::extinction(t.clarity[0][0]);
    assert!(t.clarity.iter().all(|&c| c == t.clarity[0]));
    assert!((f64::from(land) / EXTINCTION - 1.0).abs() < 0.04, "{land}");
}

/// Sea ice lets through a tenth of the light at full cover and more where
/// it covers less: its extinction is `ln 10` over its sheet's thickness at
/// full cover, by hemisphere.
#[test]
fn sea_ice_shows_the_water_by_its_cover() {
    let k = "s-4-0-8-122-111";
    let t = decode(k, &both(k).0).unwrap();
    assert!(t.presence.iter().all(|&p| p == 255));
    let (lat, _) = lat_lon(&surface(k), 32, 32);
    let want = sea_ice_extinction(lat);
    let got = sheet::extinction(t.clarity[32 + 65 * 32][0]);
    assert!((f64::from(got) / want - 1.0).abs() < 0.04, "{got} {want}");
    for (n, h) in FULL_COVER.iter().enumerate() {
        let lat = if n == 0 { 0.5 } else { -0.5 };
        let through = (-sea_ice_extinction(lat) * FREEBOARD * h).exp();
        assert!((through - FULL_COVER_TRANSMITTANCE).abs() < 1e-12);
        // Half the amount of full cover: about a third of the light.
        let half = (-sea_ice_extinction(lat) * FREEBOARD * h * 0.5).exp();
        assert!((half - 0.1f64.sqrt()).abs() < 1e-12);
    }
}

#[test]
fn floating_ice_lies_on_the_water_by_its_thickness() {
    let k = "s-4-0-12-2801-2459";
    let (ice, water) = both(k);
    let (i, w) = (decode(k, &ice).unwrap(), decode(k, &water).unwrap());
    let mut floating = 0;
    for j in 0..65i64 {
        for x in 0..65i64 {
            let v = (j * 65 + x) as usize;
            if i.presence[v] == 0 || w.presence[v] == 0 {
                continue;
            }
            let (it, wt) = (i.top(x, j), w.top(x, j));
            if (it - 40.0).abs() < 1e-3 {
                // The water's top is the ice's underside: 40 m - 360 m.
                assert!((wt + 320.0).abs() < 1e-3, "{x} {j}: {wt}");
                assert!((it - wt - 360.0).abs() < 1e-3);
                floating += 1;
            } else {
                // Sea ice on the open sea at the front: above the water's
                // top by the freeboard of the mean amount, all year ice
                // there.
                assert!(it > wt, "{x} {j}: {it} {wt}");
            }
        }
    }
    assert!(floating > 100, "{floating}");
    // The ice's tide terms at floating stored vertices are the tide's
    // there, as the water module computes them; the water under the shelf
    // has none.
    let s = surface(k);
    let ids = sources(&fixture::frame(), states::compiled(), &ChunkKey::Surface(s));
    let tiles = fixture::tiles(&ids);
    let src = Sources::decode(
        states::compiled(),
        tiles.iter().map(|(i, b)| (*i, b.as_slice())),
    )
    .unwrap();
    let (own, _) = IceLevels::of(&src.grids, &s);
    let mut checked = 0;
    for q in 0..9usize {
        for p in 0..9usize {
            if (i.top(8 * p as i64, 8 * q as i64) - 40.0).abs() > 1e-3 {
                continue;
            }
            let (lat, lon) = lat_lon(&s, 8 * p as i64, 8 * q as i64);
            let t = tide_terms(&src.grids, &src.coarse, own.water.tides, lat, lon).unwrap();
            for (r, tr) in t.iter().enumerate() {
                assert_eq!(i.rhythm_term(r, p, q), [tr.0 as f32, tr.1 as f32]);
                assert_eq!(w.rhythm_term(r, p, q), [0.0, 0.0]);
            }
            checked += 1;
        }
    }
    assert!(checked > 0);
    assert!(i.rhythm_term(11, 4, 4) != [0.0, 0.0], "M2 carried");
}

/// The tops of the ice and of the water at vertex `(32, 32)` of `k` at
/// Unix time `t`, with the core library's rhythm evaluation.
fn tops_at(i: &SheetTile, w: &SheetTile, t: f64) -> (f32, f32) {
    let at = |s: &SheetTile| {
        let g = rhythm_grid(s, &rhythm_phases(&s.rhythm_rates, t));
        s.top(32, 32) + rhythm_at(&g, 32, 32)
    };
    (at(i), at(w))
}

#[test]
fn sea_ice_comes_and_goes_with_the_year() {
    // The middle of each month of 2005, as the terms were fitted.
    let months: Vec<f64> = (0..12)
        .map(|m| 1_104_537_600.0 + (f64::from(m) + 0.5) * 2_629_746.0)
        .collect();
    let k = "s-4-0-8-61-237";
    let (ice, water) = both(k);
    let (i, w) = (decode(k, &ice).unwrap(), decode(k, &water).unwrap());
    let d: Vec<f32> = months
        .iter()
        .map(|&t| {
            let (a, b) = tops_at(&i, &w, t);
            a - b
        })
        .collect();
    assert!(d.iter().any(|&x| x > 0.0), "{d:?}");
    assert!(d.iter().any(|&x| x < 0.0), "{d:?}");
    // The tide's terms are the water's; the yearly ones add the freeboard
    // of the sea ice terms.
    let s = surface(k);
    let ids = sources(&fixture::frame(), states::compiled(), &ChunkKey::Surface(s));
    let tiles = fixture::tiles(&ids);
    let src = Sources::decode(
        states::compiled(),
        tiles.iter().map(|(i, b)| (*i, b.as_slice())),
    )
    .unwrap();
    let (own, _) = IceLevels::of(&src.grids, &s);
    for q in 0..9usize {
        for p in 0..9usize {
            for r in 2..i.rhythm_rates.len() {
                assert_eq!(i.rhythm_term(r, p, q), w.rhythm_term(r, p, q), "{r}");
            }
            let (lat, lon) = lat_lon(&s, 8 * p as i64, 8 * q as i64);
            let g = SeaIce::at(&src, own.ice_terms, lat, lon).unwrap().unwrap();
            for (r, (a, b)) in [(YEARLY, (g.a1, g.b1)), (HALF_YEARLY, (g.a2, g.b2))] {
                let (ti, tw) = (i.rhythm_term(r, p, q), w.rhythm_term(r, p, q));
                let want = |x: f32, e: f64| (f64::from(x) + FREEBOARD * e) as f32;
                assert!((ti[0] - want(tw[0], a)).abs() < 1e-6);
                assert!((ti[1] - want(tw[1], b)).abs() < 1e-6);
            }
        }
    }

    let k = "s-4-0-8-122-111";
    let (ice, water) = both(k);
    let (i, w) = (decode(k, &ice).unwrap(), decode(k, &water).unwrap());
    for &t in &months {
        let (a, b) = tops_at(&i, &w, t);
        assert!(a > b, "{t}: {a} {b}");
    }
}

/// Over the sea the ice's top is one surface whether or not a vertex has
/// ice: the mean sea surface plus the freeboard share of the mean amount,
/// so beside sea ice it lies at the water's top less what the amount is
/// below 0, never off it by what the sea surface differs between two
/// places.
#[test]
fn beside_sea_ice_the_top_stays_at_the_sea() {
    let mut seen = 0;
    for x in 40..140u32 {
        for y in [111u32, 237] {
            let k = format!("s-4-0-8-{x}-{y}");
            let (ice, water) = both(&k);
            let (Some(i), Some(w)) = (decode(&k, &ice), decode(&k, &water)) else {
                continue;
            };
            let none = i.presence.iter().filter(|&&p| p == 0).count();
            if none == 0 || !w.presence.iter().all(|&p| p == 255) {
                continue;
            }
            seen += 1;
            let s = surface(&k);
            let ids = sources(&fixture::frame(), states::compiled(), &ChunkKey::Surface(s));
            let tiles = fixture::tiles(&ids);
            let src = Sources::decode(
                states::compiled(),
                tiles.iter().map(|(i, b)| (*i, b.as_slice())),
            )
            .unwrap();
            let (own, _) = IceLevels::of(&src.grids, &s);
            for j in 0..65i64 {
                for n in 0..65i64 {
                    let v = (n + 65 * j) as usize;
                    if i.presence[v] != 0 {
                        continue;
                    }
                    let (lat, lon) = lat_lon(&s, n, j);
                    let mean = water_tiles::bilinear(
                        &src.grids.coarse,
                        &water_tiles::coarse::SEA_ICE,
                        own.ice,
                        lat,
                        lon,
                        water_tiles::coarse::sea_ice::MEAN,
                        &src.coarse,
                    )
                    .unwrap();
                    let d = f64::from(i.top(n, j)) - f64::from(w.top(n, j));
                    assert!(
                        (d - FREEBOARD * mean).abs() < 1e-3,
                        "{k} ({n}, {j}): {d} {mean}"
                    );
                }
            }
        }
    }
    assert!(seen > 0, "a tile at sea with and without sea ice");
}

#[test]
fn sea_without_ice_and_dry_land_are_empty() {
    let (ice, _) = both("s-4-4-8-178-111");
    assert_eq!(ice, sheet::encode_empty(&surface("s-4-4-8-178-111")));
    // Dry land all round: empty, flagged ENDS.
    let (ice, _) = both("s-4-3-8-128-201");
    assert_eq!(ice, sheet::encode_empty_ends(&surface("s-4-3-8-128-201")));
    assert!(sources(
        &fixture::frame(),
        states::compiled(),
        &"s-4-3-8-128-201".parse().unwrap()
    )
    .is_empty());
}

/// The level 4 tile over the fixture's stored region.
const COARSE: FineKey = FineKey {
    level: 4,
    row: 19,
    col: 50,
};

#[test]
fn a_key_over_coarse_land_ice_compiles() {
    // The fixture's map with the level 0 tiles of COARSE coarse except the
    // stored ones, and made-up land ice 4800 m thick, top 2000 m, there.
    let f = fixture::state_map();
    let (rows, cols) = (f.grid().tile_rows(0), f.grid().tile_cols(0));
    let mut st = f.level0().to_vec();
    for r in 304..320usize {
        for c in 800..816usize {
            let i = r * cols as usize + c;
            if st[i] != TileState::Stored {
                st[i] = TileState::Coarse;
            }
        }
    }
    let m = StateMap::new(rows, cols, st).unwrap();
    let ice = FineTile::filled(
        COARSE,
        Stored {
            class: class::LAND_ICE,
            fraction: 255,
            surface: 2_000_000,
            depth: 48_000,
        },
    )
    .encode();
    let frame = fixture::frame();
    let key = ChunkKey::Surface(key_at(FRAME_ID, radians(11.0), radians(20.5), 14));
    let ids = sources(&frame, &m, &key);
    assert!(ids.contains(&COARSE.id()), "{key}");
    let tiles: Vec<(u64, Vec<u8>)> = fixture::tiles(
        &ids.iter()
            .copied()
            .filter(|&id| id != COARSE.id())
            .collect::<Vec<_>>(),
    )
    .into_iter()
    .chain([(COARSE.id(), ice)])
    .collect();
    let out = compile(
        &frame,
        &m,
        &key,
        tiles.iter().map(|(i, b)| (*i, b.as_slice())),
    )
    .unwrap();
    let ChunkKey::Surface(s) = key else {
        unreachable!()
    };
    let Sheet::Tile(t) = sheet::decode(&s, &out).unwrap() else {
        panic!("{key}: empty")
    };
    // The coarse places north of 11 degrees read the land ice.
    assert!(t.top.iter().any(|&h| (h - 2000.0).abs() < 1e-3), "{key}");
}
