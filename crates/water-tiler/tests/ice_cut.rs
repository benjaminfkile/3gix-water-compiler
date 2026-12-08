//! The ice sheets cut into the fine pyramid (W3a2 brief item 5), over the
//! synthetic world of `common/ice_world.rs`: every stored sample of every
//! level against an independent computation, which tiles are coarse,
//! stored, and uniform, sampling across the border between stored and
//! coarse places, a stored level 2 tile with a coarse child, determinism,
//! and the ice setting errors.

mod common;

use std::collections::{BTreeMap, BTreeSet};
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

use common::ice_world::{self as world, grid, ice_value, tmp, SLOPE, STEP};
use water_tiler::ice_sheet::{IceSheet, Sheet};
use water_tiler::land_water::{
    band_done_setting, cut_band_ice, fine_grid, fine_tile_path, finish_ice, read_entries,
    read_fine, read_state, write_band, write_fine, IceFiles, Written, FINE_ENTRIES_FILE,
};
use water_tiles::fine::{
    class, sample, stored_at, tiles_for_region, FineKey, FineTile, Stored, FINE_LEVELS,
    FINE_TILE_SAMPLES,
};
use water_tiles::state::{StateMap, TileState};
use water_tiles::Grid;

/// The inputs: raw tiles, a geoid cut, and the ice file.
struct Inputs {
    raw: PathBuf,
    geoid: PathBuf,
    ice: PathBuf,
}

fn inputs() -> &'static Inputs {
    static I: OnceLock<Inputs> = OnceLock::new();
    I.get_or_init(|| {
        let raw = tmp("ic-raw");
        let geoid = tmp("ic-geoid");
        let ice = tmp("ic-ice").join("south.nc");
        world::write_raw(&raw);
        world::write_geoid(&geoid);
        world::write_ice(&ice);
        Inputs { raw, geoid, ice }
    })
}

fn files() -> IceFiles {
    IceFiles {
        south: Some(inputs().ice.clone()),
        north: None,
    }
}

/// Cuts the world into `out` on `threads` threads and finishes it.
fn build(out: &Path, threads: usize) -> Written {
    let i = inputs();
    let g = grid();
    let w = cut_band_ice(&g, 0, &i.raw, &i.geoid, out, None, None, &files(), threads).unwrap();
    finish_ice(out, &g, &files(), threads).unwrap();
    w
}

/// The world cut on four threads, once for every test.
fn built() -> &'static (PathBuf, Written) {
    static B: OnceLock<(PathBuf, Written)> = OnceLock::new();
    B.get_or_init(|| {
        let a = tmp("ic-a");
        let start = std::time::Instant::now();
        let w = build(&a, 4);
        eprintln!(
            "ice world cut and finished on 4 threads in {:.2} s",
            start.elapsed().as_secs_f64()
        );
        (a, w)
    })
}

fn sheet() -> &'static IceSheet {
    static S: OnceLock<IceSheet> = OnceLock::new();
    S.get_or_init(|| IceSheet::open(&inputs().ice, Sheet::South).unwrap())
}

/// A tile of the independent pyramid: uniform, coarse, or full.
#[derive(Clone)]
enum T {
    U(Stored),
    C,
    F(Vec<Stored>),
}

impl T {
    fn get(&self, i: usize) -> Stored {
        match self {
            T::U(s) => *s,
            T::F(v) => v[i],
            T::C => panic!("a coarse tile has no samples of its own"),
        }
    }

    fn settle(v: Vec<Stored>) -> T {
        if v.iter().all(|&s| s == v[0]) {
            T::U(v[0])
        } else {
            T::F(v)
        }
    }

    fn state(&self) -> TileState {
        match self {
            T::C => TileState::Coarse,
            T::U(s) if *s == Stored::default() => TileState::Dry,
            T::U(s) if *s == Stored::OCEAN => TileState::Ocean,
            _ => TileState::Stored,
        }
    }
}

/// The independent level 4 sample of a coarse place: the ice there.
fn level4(g: &Grid, r: u32, c: u32) -> Stored {
    let (lat, lon) = g.center(FINE_LEVELS, r, c);
    ice_value(sheet(), lat, lon).expect("ice at a coarse place")
}

/// The independent level 0.
fn level0(g: &Grid) -> BTreeMap<(u32, u32), T> {
    let n = g.tile_size();
    let m4 = i64::from(n >> FINE_LEVELS);
    let pd = f64::from(g.rows()) / 180.0;
    let mut m = BTreeMap::new();
    for r in 0..g.tile_rows(0) {
        for c in 0..g.tile_cols(0) {
            if r < 14 {
                m.insert((r, c), T::U(Stored::OCEAN));
                continue;
            }
            let glo: Vec<Stored> = (0..FINE_TILE_SAMPLES as u32)
                .map(|i| world::glo30(r * n + i / n, c * n + i % n))
                .collect();
            let uniform = glo
                .iter()
                .all(|&s| s == glo[0] && (s == Stored::default() || s == Stored::OCEAN));
            let (r0, c0) = (i64::from(r) * m4, i64::from(c) * m4);
            let covered = (r0 - 1..=r0 + m4).all(|rr| {
                (c0 - 1..=c0 + m4).all(|cc| {
                    let rr = rr.clamp(0, i64::from(g.lattice_rows(4)) - 1) as u32;
                    let cc = cc.rem_euclid(i64::from(g.lattice_cols(4))) as u32;
                    let (lat, lon) = g.center(4, rr, cc);
                    ice_value(sheet(), lat, lon).is_some()
                })
            });
            if uniform && covered {
                m.insert((r, c), T::C);
                continue;
            }
            let v = glo
                .into_iter()
                .enumerate()
                .map(|(i, s)| {
                    let i = i as u32;
                    let lat = 90.0 - (f64::from(r * n + i / n) + 0.5) / pd;
                    let lon = -180.0 + (f64::from(c * n + i % n) + 0.5) / pd;
                    ice_value(sheet(), lat.to_radians(), lon.to_radians()).unwrap_or(s)
                })
                .collect();
            m.insert((r, c), T::settle(v));
        }
    }
    m
}

/// The independent coarser depth (as in `fine_states.rs`).
fn naive_depth(four: &[Stored; 4]) -> u16 {
    let known: Vec<&Stored> = four
        .iter()
        .filter(|s| s.class != class::OCEAN && s.depth != 0)
        .collect();
    let w: f64 = known.iter().map(|s| f64::from(s.fraction)).sum();
    if w == 0.0 {
        return 0;
    }
    let m = known
        .iter()
        .map(|s| f64::from(s.fraction) * f64::from(s.depth))
        .sum::<f64>()
        / w;
    (m.round() as u16).max(1)
}

/// An independent coarser sample from four finer samples.
fn naive_coarse(four: [Stored; 4]) -> Stored {
    let fraction = (four.iter().map(|s| f64::from(s.fraction)).sum::<f64>() / 4.0).round() as u8;
    if fraction == 0 {
        return Stored::default();
    }
    let wet: Vec<&Stored> = four.iter().filter(|s| s.class != class::OCEAN).collect();
    let w: f64 = wet.iter().map(|s| f64::from(s.fraction)).sum();
    let mean = |f: &dyn Fn(&Stored) -> f64| {
        if w == 0.0 {
            0.0
        } else {
            (wet.iter()
                .map(|s| f64::from(s.fraction) * f(s))
                .sum::<f64>()
                / w)
                .round()
        }
    };
    let mut best = (0u8, 0u32);
    for k in 0..7u8 {
        let sum: u32 = four
            .iter()
            .filter(|s| s.class == k)
            .map(|s| u32::from(s.fraction))
            .sum();
        if sum > best.1 {
            best = (k, sum);
        }
    }
    Stored {
        class: best.0,
        fraction,
        surface: mean(&|s| f64::from(s.surface)) as i32,
        depth: naive_depth(&four),
    }
}

/// The independent level `level` from the level below: a coarse child's
/// quadrant reads level 4 under each sample.
fn coarser(g: &Grid, level: u8, below: &BTreeMap<(u32, u32), T>) -> BTreeMap<(u32, u32), T> {
    let n = g.tile_size();
    let mut m = BTreeMap::new();
    for r in 0..g.tile_rows(level) {
        for c in 0..g.tile_cols(level) {
            if level <= FINE_LEVELS {
                let kids: Vec<&T> = (0..4)
                    .map(|k| &below[&(2 * r + k / 2, 2 * c + k % 2)])
                    .collect();
                if level < FINE_LEVELS && kids.iter().all(|k| matches!(k, T::C)) {
                    m.insert((r, c), T::C);
                    continue;
                }
                if let T::U(s) = kids[0] {
                    if kids.iter().all(|k| matches!(k, T::U(v) if v == s)) {
                        m.insert((r, c), T::U(naive_coarse([*s; 4])));
                        continue;
                    }
                }
                let d = FINE_LEVELS - level;
                let mut v = Vec::with_capacity(FINE_TILE_SAMPLES);
                for i in 0..n {
                    for j in 0..n {
                        let kid = kids[((i / (n / 2)) * 2 + j / (n / 2)) as usize];
                        let (row, col) = (r * n + i, c * n + j);
                        v.push(match kid {
                            T::C => level4(g, row >> d, col >> d),
                            k => {
                                let (ci, cj) = (2 * (i % (n / 2)), 2 * (j % (n / 2)));
                                let at = |a: u32, b: u32| k.get((a * n + b) as usize);
                                naive_coarse([
                                    at(ci, cj),
                                    at(ci, cj + 1),
                                    at(ci + 1, cj),
                                    at(ci + 1, cj + 1),
                                ])
                            }
                        });
                    }
                }
                m.insert((r, c), T::settle(v));
                continue;
            }
            let at =
                |rr: u32, cc: u32| below[&(rr / n, cc / n)].get(((rr % n) * n + cc % n) as usize);
            let mut v = Vec::with_capacity(FINE_TILE_SAMPLES);
            for i in 0..n {
                let row = r * n + i;
                let sr = [g.finer_row(level, row, 0), g.finer_row(level, row, 1)];
                for j in 0..n {
                    let col = c * n + j;
                    let sc = [g.finer_col(level, col, 0), g.finer_col(level, col, 1)];
                    v.push(naive_coarse([
                        at(sr[0], sc[0]),
                        at(sr[0], sc[1]),
                        at(sr[1], sc[0]),
                        at(sr[1], sc[1]),
                    ]));
                }
            }
            m.insert((r, c), T::settle(v));
        }
    }
    m
}

#[test]
fn every_level_against_an_independent_pyramid() {
    let g = grid();
    let (a, w) = built();
    let listed: BTreeSet<u64> = read_entries(&a.join(FINE_ENTRIES_FILE))
        .unwrap()
        .iter()
        .map(|e| e.id)
        .collect();
    let mut m = level0(&g);
    let states: Vec<TileState> = m.values().map(T::state).collect();
    assert_eq!(read_state(a).unwrap().level0(), &states[..]);
    assert_eq!(w.states.iter().map(|&(_, s)| s).collect::<Vec<_>>(), states);
    let count = |s: TileState| states.iter().filter(|&&x| x == s).count();
    let (coarse, stored) = (count(TileState::Coarse), count(TileState::Stored));
    let uniform = count(TileState::Dry) + count(TileState::Ocean);
    eprintln!("level 0: {coarse} coarse, {stored} stored, {uniform} uniform");
    assert_eq!((coarse, stored, uniform), (30, 34, 448));
    // The interior is coarse; the island's and the lake's tiles and the
    // edge's row are stored.
    assert_eq!(m[&(15, 0)].state(), TileState::Coarse);
    for k in [(15, 17), (15, 18), (14, 3), (14, 18), (14, 25)] {
        assert_eq!(m[&k].state(), TileState::Stored, "{k:?}");
    }
    for level in 0..=g.top_level() {
        if level > 0 {
            m = coarser(&g, level, &m);
        }
        for (&(row, col), t) in &m {
            let key = FineKey { level, row, col };
            let path = fine_tile_path(a, key);
            match t {
                T::C | T::U(_) if level < FINE_LEVELS => {
                    assert!(!path.exists(), "{key:?} is on disk");
                    assert!(!listed.contains(&key.id()), "{key:?} is listed");
                }
                _ => {
                    assert!(listed.contains(&key.id()), "{key:?} is not listed");
                    let f = read_fine(a, key).unwrap();
                    for i in 0..FINE_TILE_SAMPLES {
                        assert_eq!(f.get(i), t.get(i), "{key:?} sample {i}");
                    }
                }
            }
        }
    }
}

/// The tiles of `dir` [`sample`] needs on `level` around a point, loaded.
fn load(dir: &Path, map: &StateMap, level: u8, lat: f64, lon: f64) -> BTreeMap<u64, FineTile> {
    let d = 0.6f64.to_radians();
    tiles_for_region(map, level, lat - d, lat + d, lon - d, lon + d)
        .into_iter()
        .map(|id| (id, read_fine(dir, FineKey::from_id(id).unwrap()).unwrap()))
        .collect()
}

#[test]
fn sampling_across_stored_and_coarse_is_continuous() {
    let (a, _) = built();
    let map = read_state(a).unwrap();
    let step = f64::from(STEP) * SLOPE;
    // Across the east edge of the island's stored tile (15, 18) at 80 S,
    // and across the edge between rows 14 (stored) and 15 (coarse) at
    // 100 E.
    let lines: [((f64, f64), (f64, f64)); 2] = [
        ((-80.0, 33.25), (-80.0, 34.25)),
        ((-78.5, 100.0), (-79.0, 100.0)),
    ];
    for level in 0..FINE_LEVELS {
        for &((la0, lo0), (la1, lo1)) in &lines {
            let (mla, mlo) = (
                (0.5 * (la0 + la1)).to_radians(),
                (0.5 * (lo0 + lo1)).to_radians(),
            );
            let tiles = load(a, &map, level, mla, mlo);
            let k = 400;
            let mut last: Option<f64> = None;
            for i in 0..=k {
                let t = f64::from(i) / f64::from(k);
                let (lat, lon) = (la0 + t * (la1 - la0), lo0 + t * (lo1 - lo0));
                let s = sample(level, lat.to_radians(), lon.to_radians(), &tiles, &map).unwrap();
                assert_eq!(s.class, class::LAND_ICE, "level {level} at {lat} {lon}");
                assert!((s.fraction - 1.0).abs() < 1e-12);
                if let Some(p) = last {
                    assert!(
                        (s.surface - p).abs() <= step,
                        "level {level} at {lat} {lon}: {} after {p}",
                        s.surface
                    );
                }
                last = Some(s.surface);
            }
        }
    }
}

#[test]
fn reads_of_the_world() {
    let (a, _) = built();
    let map = read_state(a).unwrap();
    let at = |lat: f64, lon: f64| {
        let (la, lo) = (lat.to_radians(), lon.to_radians());
        let tiles = load(a, &map, 0, la, lo);
        sample(0, la, lo, &tiles, &map).unwrap()
    };
    // The lake on the ice reads ice; the lake off it reads lake.
    assert_eq!(at(-84.0, 20.0).class, class::LAND_ICE);
    assert_eq!(at(-70.0, 30.0).class, class::LAKE);
    // The island is bare rock; the sea edge floats; past the land edge,
    // inside GLO-30, is dry land.
    assert_eq!(at(-85.0, 28.125).class, class::NONE);
    assert_eq!(at(-78.0, -90.0).class, class::FLOATING_ICE);
    assert_eq!(at(-75.0, 20.0).class, class::NONE);
    assert_eq!(at(-75.0, -90.0).class, class::OCEAN);
    assert!(at(-89.0, 0.0).depth > 1000.0);
}

#[test]
fn same_bytes_on_one_thread_and_on_a_second_run_and_setting_errors() {
    let g = grid();
    let (a, w) = built();
    let b = tmp("ic-b");
    let start = std::time::Instant::now();
    let wb = build(&b, 1);
    eprintln!(
        "ice world cut and finished on 1 thread in {:.2} s",
        start.elapsed().as_secs_f64()
    );
    assert_eq!(&wb, w);
    let entries = |d: &Path| fs::read(d.join(FINE_ENTRIES_FILE)).unwrap();
    assert_eq!(entries(&b), entries(a));
    // A second run of b gives the same.
    assert_eq!(build(&b, 4), wb);
    assert_eq!(entries(&b), entries(a));
    let i = inputs();
    // A done band with another ice setting is an error, and so is a finish.
    let none = IceFiles::none();
    let e = cut_band_ice(&g, 0, &i.raw, &i.geoid, &b, None, None, &none, 2).unwrap_err();
    assert!(e.0.contains("fresh directory"), "{e}");
    let hashes = files().hashes().unwrap();
    assert!(band_done_setting(&b, 0, None, &hashes).unwrap());
    assert!(band_done_setting(&b, 0, None, &none.hashes().unwrap()).is_err());
    let both = IceFiles {
        south: Some(i.ice.clone()),
        north: Some(i.ice.clone()),
    };
    for other in [&none, &both] {
        let e = finish_ice(&b, &g, other, 2).unwrap_err();
        assert!(e.0.contains("ice setting"), "{e}");
    }
    fs::remove_dir_all(&b).unwrap();
}

#[test]
fn a_stored_level_2_tile_with_a_coarse_child() {
    // A hand-built pyramid on the grid of 46080 rows: level 0 tiles (46, 0),
    // (46, 1), (47, 0), (47, 1) at the pole are coarse, so level 1 tile
    // (23, 0) is; (46, 2) is stored, so level 1 tile (23, 1) and level 2
    // tile (11, 0) are stored.
    let g = fine_grid(46_080, 92_160).unwrap();
    let out = tmp("ic-level2");
    let hashes = files().hashes().unwrap();
    let lake = Stored {
        class: class::LAKE,
        fraction: 255,
        surface: 1_234_000,
        depth: 50,
    };
    let stored = write_fine(
        &out,
        &FineTile::filled(
            FineKey {
                level: 0,
                row: 46,
                col: 2,
            },
            lake,
        ),
    )
    .unwrap();
    for band in 0..3u32 {
        let mut w = Written {
            ice: hashes,
            ..Written::default()
        };
        for r in band * 16..(band + 1) * 16 {
            for c in 0..g.tile_cols(0) {
                let s = match (r, c) {
                    (46 | 47, 0 | 1) => TileState::Coarse,
                    (46, 2) => TileState::Stored,
                    _ => TileState::Dry,
                };
                w.states.push(((r, c), s));
            }
        }
        if band == 2 {
            w.entries.push(stored);
        }
        write_band(&out, band, &w).unwrap();
    }
    finish_ice(&out, &g, &files(), 2).unwrap();
    let map = read_state(&out).unwrap();
    assert_eq!(map.state(1, 23, 0), TileState::Coarse);
    assert_eq!(map.state(1, 23, 1), TileState::Stored);
    assert_eq!(map.state(2, 11, 0), TileState::Stored);
    assert!(!fine_tile_path(
        &out,
        FineKey {
            level: 1,
            row: 23,
            col: 0
        }
    )
    .exists());
    let t2 = read_fine(
        &out,
        FineKey {
            level: 2,
            row: 11,
            col: 0,
        },
    )
    .unwrap();
    let mut tiles: BTreeMap<u64, FineTile> = BTreeMap::new();
    for k in [
        FineKey {
            level: 4,
            row: 2,
            col: 0,
        },
        FineKey {
            level: 4,
            row: 2,
            col: 5,
        },
    ] {
        tiles.insert(k.id(), read_fine(&out, k).unwrap());
    }
    let n = g.tile_size();
    // The coarse quadrant: rows 480 to 959, columns 0 to 479.
    for i in n / 2..n {
        for j in 0..n / 2 {
            let (r, c) = (11 * n + i, j);
            let mine = t2.get((i * n + j) as usize);
            // The sampler's rule in a coarse place: level 1's lattice
            // sample there reads level 4.
            let s1 = stored_at(&tiles, &map, 1, 2 * i64::from(r), 2 * i64::from(c)).unwrap();
            assert_eq!(mine, s1, "level 2 sample {r} {c}");
            assert_eq!(mine.class, class::LAND_ICE);
            // At each level 4 center, the sampler at level 1 (a coarse
            // place) gives exactly this sample.
            if r % 4 == 1 && c % 4 == 1 && i > n / 2 && j > 0 && j < n / 2 - 4 {
                let (lat, lon) = g.center(4, r >> 2, c >> 2);
                let s = sample(1, lat, lon, &tiles, &map).unwrap();
                assert_eq!(s.class, mine.class);
                assert!((s.surface - f64::from(mine.surface) * 0.001).abs() < 1e-9);
                assert!((s.depth - f64::from(mine.depth) * 0.1).abs() < 1e-9);
            }
        }
    }
    // The stored child's quadrant is level 1 coarsened as before.
    let t1 = read_fine(
        &out,
        FineKey {
            level: 1,
            row: 23,
            col: 1,
        },
    )
    .unwrap();
    assert_eq!(t2.get((600 * n + 600) as usize), {
        let (ci, cj) = (2 * (600 - n / 2), 2 * (600 - n / 2));
        let at = |a: u32, b: u32| t1.get((a * n + b) as usize);
        naive_coarse([
            at(ci, cj),
            at(ci, cj + 1),
            at(ci + 1, cj),
            at(ci + 1, cj + 1),
        ])
    });
    fs::remove_dir_all(&out).unwrap();
}
