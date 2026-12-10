//! The waves module (W8 brief item 4): the month is `span_index mod 12`,
//! the direction lies along the top and east stays east at the equator, a
//! pole, and across 180 degrees, a key over land only is empty, every
//! answer passes the core library's overlay layer check, and the
//! conformance vectors in `conformance/waves/` are what the module
//! computes (`scripts/ci.sh` runs the same vectors through the built
//! WebAssembly module natively and under Node). To refresh the vectors
//! after an intended change, run
//! `cargo run -p waves-module --release -- conformance conformance/waves`
//! and review the diff.

use std::collections::BTreeSet;
use std::path::Path;

use gx_core::key::{ChunkKey, SurfaceKey};
use gx_core::overlay::{self, Overlay, OverlayTile, TILE_VERTICES};
use gx_core::validate::LayerKind;
use gx_core::validate_for_kind;
use surface_geo::vertex::{east_north, lat_lon, normal};
use water_tiles::coarse::{sea_ice, Kind, TileKey, SEA_ICE, VALID};
use water_tiles::grid::TILE_SAMPLES;
use water_tiles::Tile;
use waves_module::agitation::{self, height_code, length_code, month, wave_length};
use waves_module::conformance::{files, VECTORS};
use waves_module::{compile, dry, fixture, sources, GRID};

const DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../conformance/waves");

/// Encoded tiles for `ids`, every sample of a month's kind holding
/// `f(month)`: significant height, period, east, north. The tiles of the
/// sea ice kind hold no valid sample: no sea ice anywhere.
fn constant_tiles(ids: &[u64], f: impl Fn(usize) -> [f64; 4]) -> Vec<(u64, Vec<u8>)> {
    with_ice(ids, f, None)
}

/// [`constant_tiles`] with every sample of the sea ice kind holding the
/// yearly terms `ice` (mean, a1, b1, a2, b2), valid; not valid for `None`.
fn with_ice(
    ids: &[u64],
    f: impl Fn(usize) -> [f64; 4],
    ice: Option<[f64; 5]>,
) -> Vec<(u64, Vec<u8>)> {
    ids.iter()
        .map(|&id| {
            let key = TileKey::from_id(id);
            let kind = Kind::from_id(key.kind).unwrap();
            if key.kind == SEA_ICE.id {
                let mut values = vec![0; kind.channels.len() * TILE_SAMPLES];
                if let Some(terms) = ice {
                    for (ch, x) in terms.iter().enumerate() {
                        let raw = kind.channels[ch].from_si(*x);
                        values[ch * TILE_SAMPLES..(ch + 1) * TILE_SAMPLES].fill(raw);
                    }
                    values[sea_ice::VALID * TILE_SAMPLES..].fill(VALID);
                }
                return (id, Tile::from_values(key, &values).unwrap().encode());
            }
            let v = f(usize::from(key.kind - 16));
            let mut values = vec![VALID; 5 * TILE_SAMPLES];
            for (ch, x) in v.iter().enumerate() {
                let raw = kind.channels[ch].from_si(*x);
                values[ch * TILE_SAMPLES..(ch + 1) * TILE_SAMPLES].fill(raw);
            }
            (id, Tile::from_values(key, &values).unwrap().encode())
        })
        .collect()
}

/// The decoded overlay tile `key` in span `span` over `tiles`, checked by
/// the core library's overlay layer check.
fn run(key: &SurfaceKey, span: u64, tiles: &[(u64, Vec<u8>)]) -> Overlay {
    let k = ChunkKey::Surface(*key);
    let bytes = compile(
        &GRID,
        &fixture::frame(),
        span,
        &k,
        tiles.iter().map(|(id, b)| (*id, b.as_slice())),
    )
    .unwrap();
    assert_eq!(
        validate_for_kind(&k.to_string(), &bytes, LayerKind::Overlay),
        Ok(())
    );
    overlay::decode(key, &bytes).unwrap()
}

fn tile(o: Overlay) -> OverlayTile {
    match o {
        Overlay::Tile(t) => t,
        Overlay::Empty(k) => panic!("{k:?} is empty"),
    }
}

fn surface(s: &str) -> SurfaceKey {
    match s.parse::<ChunkKey>().unwrap() {
        ChunkKey::Surface(k) => k,
        _ => panic!("{s} is not a surface key"),
    }
}

#[test]
fn the_month_is_the_span_index_mod_12() {
    let key = surface("s-4-0-5-10-12");
    let frame = fixture::frame();
    let mut all = BTreeSet::new();
    for m in 0..12u64 {
        let ids = sources(&GRID, &frame, m, &ChunkKey::Surface(key));
        assert!(!ids.is_empty());
        // The month's kind, and the sea ice where the key may hold any.
        for &id in &ids {
            let kind = TileKey::from_id(id).kind;
            assert!(kind == 16 + m as u8 || kind == SEA_ICE.id, "{kind}");
        }
        assert!(ids
            .iter()
            .any(|&id| TileKey::from_id(id).kind == 16 + m as u8));
        all.extend(ids);
    }
    let all: Vec<u64> = all.into_iter().collect();
    // Every month a different height and period.
    let tiles = constant_tiles(&all, |m| [0.4 * (m as f64 + 1.0), 3.0 + m as f64, 0.6, 0.8]);
    for span in [0u64, 11, 12, 25] {
        let m = month(span);
        let t = tile(run(&key, span, &tiles));
        let a = t.agitation.as_ref().unwrap();
        assert!(a.only);
        let h = height_code(0.4 * (m as f64 + 1.0) / 4.0);
        let l = length_code(wave_length(3.0 + m as f64));
        assert!(a.height.iter().all(|&x| x == h), "span {span}");
        assert!(a.length.iter().all(|&x| x == l), "span {span}");
        assert!(t.coverage.iter().all(|&c| c == 255));
        assert!(t.albedo.iter().all(|&x| x == [0; 3]));
        assert!(t.parent_coverage.iter().all(|&x| x == 0));
    }
    assert_eq!(month(0), month(12));
    assert_eq!(month(25), 1);
}

/// No waves under sea ice: where the sea ice kind puts ice at some moment
/// of the month, the height is 0 and everything else as without ice; a
/// key between the sea ice limits reads no sea ice.
#[test]
fn the_sea_is_still_under_sea_ice() {
    let limits = ice_module::limits::compiled();
    let frame = fixture::frame();
    // A sea key that may hold ice by the compiled limits.
    let key = (0..32)
        .flat_map(|x| (0..32).map(move |y| SurfaceKey::new(4, 0, 5, x, y).unwrap()))
        .find(|k| !dry(k) && agitation::may_hold_ice(limits, k))
        .expect("a sea key outside the sea ice limits");
    let waves = |_: usize| [2.0, 8.0, 0.6, 0.8];
    let (h, l) = (height_code(2.0 / 4.0), length_code(wave_length(8.0)));
    let heights = |span: u64, ice: Option<[f64; 5]>| {
        let ids = sources(&GRID, &frame, span, &ChunkKey::Surface(key));
        assert!(ids
            .iter()
            .any(|&id| TileKey::from_id(id).kind == SEA_ICE.id));
        let t = tile(run(&key, span, &with_ice(&ids, waves, ice)));
        let a = t.agitation.unwrap();
        assert!(t.coverage.iter().all(|&c| c == 255));
        assert!(a.length.iter().all(|&x| x == l));
        a.height
    };
    // No valid sea ice, or an amount below 0 all year: the waves.
    assert!(heights(0, None).iter().all(|&x| x == h));
    assert!(heights(0, Some([-1.0, 0.5, 0.0, 0.0, 0.0]))
        .iter()
        .all(|&x| x == h));
    // Ice all year: still, every month.
    for span in 0..12 {
        assert!(heights(span, Some([1.0, 0.0, 0.0, 0.0, 0.0]))
            .iter()
            .all(|&x| x == 0));
    }
    // Ice about the turn of the year only (-0.2 + cos(w1 t)): still in
    // January and in March, whose first days still have ice; waves in
    // June.
    let winter = Some([-0.2, 1.0, 0.0, 0.0, 0.0]);
    assert!(heights(0, winter).iter().all(|&x| x == 0));
    assert!(heights(2, winter).iter().all(|&x| x == 0));
    assert!(heights(5, winter).iter().all(|&x| x == h));
    assert!(heights(12 * 50 + 5, winter).iter().all(|&x| x == h));
    assert!(heights(12 * 50, winter).iter().all(|&x| x == 0));
}

/// Checks that every vertex's direction lies along the top and points the
/// way `east`, `north` say in the local axes.
fn check_direction(key: &SurfaceKey, east: f64, north: f64) {
    let ids = sources(&GRID, &fixture::frame(), 0, &ChunkKey::Surface(*key));
    let tiles = constant_tiles(&ids, |_| [2.0, 8.0, east, north]);
    let t = tile(run(key, 0, &tiles));
    let a = t.agitation.as_ref().unwrap();
    let dot = |a: [f64; 3], b: [f64; 3]| a[0] * b[0] + a[1] * b[1] + a[2] * b[2];
    for j in 0..TILE_VERTICES {
        for i in 0..TILE_VERTICES {
            let n = j * TILE_VERTICES + i;
            let d = a.direction[n].map(f64::from);
            let (ii, jj) = (i as i64, j as i64);
            let up = normal(key, ii, jj);
            let (e, no) = east_north(key, ii, jj);
            assert!(
                dot(d, up).abs() < 2.0,
                "{key:?} ({i}, {j}) not along the top"
            );
            assert!((dot(d, e) - 127.0 * east).abs() < 2.0, "{key:?} ({i}, {j})");
            assert!(
                (dot(d, no) - 127.0 * north).abs() < 2.0,
                "{key:?} ({i}, {j})"
            );
        }
    }
}

#[test]
fn direction_at_the_equator() {
    // Face 0 at level 6, the row of tiles holding the equator.
    let key = surface("s-4-0-6-20-32");
    let (lat, _) = lat_lon(&key, 0, 0);
    assert!(lat.abs() < 0.03, "{lat}");
    check_direction(&key, 1.0, 0.0);
    check_direction(&key, 0.0, 1.0);
    check_direction(&key, -0.6, 0.8);
}

#[test]
fn direction_at_a_pole() {
    // A level 3 tile holding the north pole.
    let key = surface("s-4-4-3-3-3");
    let top = (0..TILE_VERTICES as i64)
        .flat_map(|j| (0..TILE_VERTICES as i64).map(move |i| (i, j)))
        .map(|(i, j)| lat_lon(&key, i, j).0)
        .fold(f64::MIN, f64::max);
    assert!(top > std::f64::consts::FRAC_PI_2 - 1e-4, "{top}");
    check_direction(&key, 1.0, 0.0);
    check_direction(&key, 0.0, 1.0);
}

#[test]
fn east_stays_east_across_180_degrees() {
    // The first level 6 tile of the side faces, by row from y = 20, with
    // vertices on both sides of the 180 degree line, over sea by the state
    // map (no sea, no waves).
    let across = |key: &SurfaceKey| {
        let (mut west, mut east) = (false, false);
        for j in 0..TILE_VERTICES as i64 {
            for i in 0..TILE_VERTICES as i64 {
                let (_, lon) = lat_lon(key, i, j);
                west |= lon > 3.1;
                east |= lon < -3.1;
            }
        }
        west && east
    };
    let key = (0..4u8)
        .flat_map(|f| {
            (0..64u32).flat_map(move |y| {
                (0..64u32).map(move |x| SurfaceKey::new(4, f, 6, x, (y + 20) % 64).unwrap())
            })
        })
        .find(|k| across(k) && !dry(k))
        .expect("a tile on the 180 degree line");
    check_direction(&key, 1.0, 0.0);
    check_direction(&key, 0.3, -0.9);
}

#[test]
fn a_key_over_land_only_is_empty() {
    // Dry land all round by the state map: no sources, the empty overlay
    // tile flagged ENDS.
    let key = surface("s-4-0-6-50-6");
    let ids = sources(&GRID, &fixture::frame(), 5, &ChunkKey::Surface(key));
    assert!(ids.is_empty());
    assert!(matches!(run(&key, 5, &[]), Overlay::Empty(_)));
    let bytes = compile(
        &GRID,
        &fixture::frame(),
        5,
        &ChunkKey::Surface(key),
        std::iter::empty(),
    )
    .unwrap();
    assert_eq!(bytes, overlay::encode_empty_ends(&key));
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
        assert!(
            &disk == bytes,
            "conformance/waves/{name} differs from what the module computes"
        );
    }
}

#[test]
fn every_answer_passes_the_overlay_layer_check() {
    for v in VECTORS.iter() {
        let answer = v.answer().unwrap();
        assert_eq!(
            validate_for_kind(v.key, &answer, LayerKind::Overlay),
            Ok(()),
            "{}",
            v.name
        );
    }
}

#[test]
fn the_module_is_the_library() {
    for v in VECTORS.iter() {
        let key: ChunkKey = v.key.parse().unwrap();
        if matches!(key, ChunkKey::Frame(_)) {
            continue;
        }
        let ids = sources(&GRID, &fixture::frame(), v.span, &key);
        assert_eq!(v.sources().unwrap(), ids, "{}", v.name);
        let tiles = fixture::tiles(&ids);
        let direct = compile(
            &GRID,
            &fixture::frame(),
            v.span,
            &key,
            tiles.iter().map(|(id, b)| (*id, b.as_slice())),
        )
        .unwrap();
        assert_eq!(v.answer().unwrap(), direct, "{}", v.name);
    }
}

#[test]
fn the_months_of_the_sea_vectors_differ() {
    assert_eq!(VECTORS[0].key, VECTORS[1].key);
    assert_ne!(VECTORS[0].answer().unwrap(), VECTORS[1].answer().unwrap());
}
