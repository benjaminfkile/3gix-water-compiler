//! Properties of the emitted sheet tiles over the fixture world (W5 brief
//! item 7): every tile validates under a sheet layer, a tile and its four
//! children agree on the parent values, two tiles sharing an edge agree on
//! the shared vertices, the listed sources cover every read, and compiling
//! twice gives the same bytes.

use gx_core::key::{ChunkKey, SurfaceKey};
use gx_core::sheet::{
    self, Sheet, SheetTile, PARENT_RHYTHM_SIDE, PARENT_TOP_SIDE, PARENT_VERTICES, RHYTHM_SIDE,
    TILE_VERTICES, TOP_SIDE,
};
use gx_core::validate::LayerKind;
use gx_core::validate_for_kind;
use water_module::cli::Store;
use water_module::sheet::Grids;
use water_module::{compile, fixture, sources};

fn key(s: &str) -> SurfaceKey {
    match s.parse().unwrap() {
        ChunkKey::Surface(k) => k,
        _ => panic!("a surface key"),
    }
}

fn bytes(k: &SurfaceKey) -> Vec<u8> {
    Store::Fixture.compile(&ChunkKey::Surface(*k)).unwrap()
}

fn decode(k: &SurfaceKey) -> Option<SheetTile> {
    match sheet::decode(k, &bytes(k)).unwrap() {
        Sheet::Tile(t) => Some(*t),
        Sheet::Empty(_) => None,
    }
}

fn child(k: &SurfaceKey, dx: u32, dy: u32) -> SurfaceKey {
    SurfaceKey {
        level: k.level + 1,
        x: 2 * k.x + dx,
        y: 2 * k.y + dy,
        ..*k
    }
}

/// Open sea, a coast, and a lake.
const PARENTS: [&str; 3] = ["s-4-0-7-64-58", "s-4-0-11-1400-1224", "s-4-0-10-703-612"];

#[test]
fn children_agree_on_parent_values() {
    for p in PARENTS {
        let pk = key(p);
        let parent = decode(&pk).expect("the parent has water");
        for (dx, dy) in [(0, 0), (1, 0), (0, 1), (1, 1)] {
            let ck = child(&pk, dx, dy);
            let Some(c) = decode(&ck) else { continue };
            let (ox, oy) = (32 * dx as usize, 32 * dy as usize);
            for m in 0..PARENT_VERTICES {
                for k in 0..PARENT_VERTICES {
                    let pv = (ox + k) + TILE_VERTICES * (oy + m);
                    let cp = c.parent_presence[k + PARENT_VERTICES * m];
                    assert_eq!(cp, parent.presence[pv], "{ck} presence {k} {m}");
                    if cp > 0 {
                        let ct = c.parent_top[(k + 1) + PARENT_TOP_SIDE * (m + 1)];
                        let pt = parent.top[(ox + k + 1) + TOP_SIDE * (oy + m + 1)];
                        assert_eq!(ct, pt, "{ck} top {k} {m}");
                    }
                }
            }
            if parent.rhythm_rates.is_empty() || c.rhythm_rates.is_empty() {
                continue;
            }
            for q in 0..PARENT_RHYTHM_SIDE {
                for pp in 0..PARENT_RHYTHM_SIDE {
                    let pv = (ox + 8 * pp) + TILE_VERTICES * (oy + 8 * q);
                    if parent.presence[pv] != 255 {
                        continue;
                    }
                    let ps = (ox / 8 + pp) + RHYTHM_SIDE * (oy / 8 + q);
                    let cs = pp + PARENT_RHYTHM_SIDE * q;
                    for r in 0..parent.rhythm_terms.len() {
                        assert_eq!(
                            c.parent_rhythm_terms[r].cos[cs],
                            parent.rhythm_terms[r].cos[ps]
                        );
                        assert_eq!(
                            c.parent_rhythm_terms[r].sin[cs],
                            parent.rhythm_terms[r].sin[ps]
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn neighbours_agree_on_shared_vertices() {
    for p in PARENTS {
        let a_key = key(p);
        let b_key = SurfaceKey {
            x: a_key.x + 1,
            ..a_key
        };
        let (Some(a), Some(b)) = (decode(&a_key), decode(&b_key)) else {
            continue;
        };
        let last = TILE_VERTICES - 1;
        for j in 0..TILE_VERTICES {
            let (va, vb) = (last + TILE_VERTICES * j, TILE_VERTICES * j);
            assert_eq!(a.presence[va], b.presence[vb], "{p} presence {j}");
            if a.presence[va] > 0 {
                assert_eq!(
                    a.top[last + 1 + TOP_SIDE * (j + 1)],
                    b.top[1 + TOP_SIDE * (j + 1)],
                    "{p} top {j}"
                );
            }
        }
        if a.rhythm_rates.is_empty() || b.rhythm_rates.is_empty() {
            continue;
        }
        for q in 0..RHYTHM_SIDE {
            if a.presence[last + TILE_VERTICES * 8 * q] != 255 {
                continue;
            }
            for r in 0..a.rhythm_terms.len() {
                let (sa, sb) = (RHYTHM_SIDE - 1 + RHYTHM_SIDE * q, RHYTHM_SIDE * q);
                assert_eq!(a.rhythm_terms[r].cos[sa], b.rhythm_terms[r].cos[sb]);
                assert_eq!(a.rhythm_terms[r].sin[sa], b.rhythm_terms[r].sin[sb]);
            }
        }
    }
}

#[test]
fn listed_sources_cover_every_read_and_answers_validate() {
    // Poles, the antimeridian, face corners, and the fine world's region,
    // at several levels. The fixture supplies exactly the listed tiles, so
    // a read outside them fails.
    let keys = [
        "s-4-4-0-0-0",
        "s-4-4-4-7-8",
        "s-4-5-5-15-16",
        "s-4-1-6-31-13",
        "s-4-1-6-32-40",
        "s-4-0-5-0-0",
        "s-4-0-5-31-31",
        "s-4-2-9-511-0",
        "s-4-0-13-5602-4898",
        "s-4-0-14-8192-7480",
    ];
    for k in keys {
        let sk = key(k);
        let frame = fixture::frame();
        // The module's own listing (every fine tile of the region).
        let ids = sources(&frame, &Grids::REAL, None, &ChunkKey::Surface(sk));
        let tiles = fixture::tiles(&ids);
        let a = compile(
            &frame,
            &ChunkKey::Surface(sk),
            tiles.iter().map(|(i, b)| (*i, b.as_slice())),
        )
        .unwrap_or_else(|e| panic!("{k}: {e}"));
        // The stored tiles only, as the state map lists them.
        let b = bytes(&sk);
        assert_eq!(a, b, "{k}");
        assert_eq!(validate_for_kind(k, &a, LayerKind::Sheet), Ok(()), "{k}");
        // Compiling twice gives the same bytes.
        assert_eq!(bytes(&sk), b, "{k}");
    }
}

#[test]
fn a_lake_is_level_and_fresh() {
    let t = decode(&key("s-4-0-11-1406-1225")).unwrap();
    assert!(t.top.iter().all(|&h| h == 312.5));
    assert_eq!((t.density, t.refractive_index), (1000.0, 1.333));
    assert!(t.rhythm_rates.is_empty());
}

#[test]
fn a_coast_keeps_the_sea_level_over_land() {
    let t = decode(&key("s-4-0-12-2801-2449")).unwrap();
    assert!(t.presence.contains(&0) && t.presence.contains(&255));
    assert_eq!(t.rhythm_rates.len(), 16);
    let (lo, hi) = t
        .top
        .iter()
        .fold((f32::MAX, f32::MIN), |(a, b), &h| (a.min(h), b.max(h)));
    assert!(hi - lo < 0.1, "{lo} {hi}");
}
