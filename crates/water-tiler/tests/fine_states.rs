//! The whole fine pyramid on a small fine grid of the same layout
//! (W2a2 brief item 4): synthetic raw tiles in the raw GLO-30 layout with
//! dry land, open ocean (where no raw tile is, and inside raw tiles), a
//! coast, a lake, and a river; every band cut whole, then the fine finish.
//! Every level against an independent in-memory pyramid, uniform tiles
//! absent from disk and from the manifest, the state map against the
//! independent states, resuming, and thread independence.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use gx_core::manifest::decode;
use tiff::encoder::{colortype, TiffEncoder};
use tiff::tags::Tag;
use water_tiler::land_water::{
    band_done, bands, cut_band, fine_grid, fine_tile_path, finish, read_entries, read_fine,
    read_state, tile_name, FINE_ENTRIES_FILE, STATE_FILE,
};
use water_tiler::pyramid::{finish as pyramid_finish, write_tile, Options};
use water_tiles::coarse::{Tile, GEOID};
use water_tiles::fine::{class, FineKey, Stored, FINE_TILE_SAMPLES};
use water_tiles::state::{TileState, STATE_ID};
use water_tiles::{Grid, TileKey};

/// Raw pixels per raw tile: small, the layout is what matters.
const RR: usize = 40;
const RC: usize = 30;
const GEOID_M: f64 = 17.25;
/// Raw tiles: south edges 37 to 48 degrees, west edges 0 to 14 degrees.
const LATS: std::ops::RangeInclusive<i32> = 37..=48;
const LONS: std::ops::RangeInclusive<i32> = 0..=14;
/// The small grid: 3 bands of 60 degrees, level 0 tiles of 3.75 degrees,
/// 256 samples per degree.
const ROWS: u32 = 46_080;

fn grid() -> Grid {
    fine_grid(ROWS, 2 * ROWS).unwrap()
}

fn has_raw(lat: i32, lon: i32) -> bool {
    LATS.contains(&lat) && LONS.contains(&lon)
}

fn tmp(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

/// The synthetic mask at a pixel's place (degrees): ocean in the south
/// west corner (a coast), a lake, a river, land elsewhere.
fn mask(lat: f64, lon: f64) -> u8 {
    let (dy, dx) = (lat - 46.5, lon - 2.0);
    if lon < 1.0 && lat < 41.0 {
        1
    } else if dy * dy + dx * dx < 0.5 * 0.5 {
        2
    } else if lon > 4.0 && lon < 7.0 && (lat - 42.5 - 0.1 * (lon - 4.0)).abs() < 0.05 {
        3
    } else {
        0
    }
}

/// The synthetic height at a pixel's place (degrees), whole or half meters
/// on water so the expected millimeters round the same way everywhere.
fn height(lat: f64, lon: f64) -> f32 {
    match mask(lat, lon) {
        1 => 0.0,
        2 => 100.5,
        3 => (40.0 + (lon - 4.0).floor()) as f32,
        _ => (300.0 + lat) as f32,
    }
}

fn pixel_place(lat: i32, lon: i32, i: usize, j: usize) -> (f64, f64) {
    (
        f64::from(lat + 1) - i as f64 / RR as f64,
        f64::from(lon) + j as f64 / RC as f64,
    )
}

fn write_raw(dir: &Path) {
    for lat in LATS {
        for lon in LONS {
            let mut dem = Vec::with_capacity(RR * RC);
            let mut wbm = Vec::with_capacity(RR * RC);
            for i in 0..RR {
                for j in 0..RC {
                    let (pl, po) = pixel_place(lat, lon, i, j);
                    dem.push(height(pl, po));
                    wbm.push(mask(pl, po));
                }
            }
            let tie = [0.0, 0.0, 0.0, f64::from(lon), f64::from(lat + 1), 0.0];
            let name = tile_name(lat, lon);
            let f = fs::File::create(dir.join(format!("{name}_DEM.tif"))).unwrap();
            let mut enc = TiffEncoder::new(f).unwrap();
            let mut img = enc
                .new_image::<colortype::Gray32Float>(RC as u32, RR as u32)
                .unwrap();
            img.encoder()
                .write_tag(Tag::ModelTiepointTag, &tie[..])
                .unwrap();
            img.write_data(&dem).unwrap();
            let f = fs::File::create(dir.join(format!("{name}_WBM.tif"))).unwrap();
            let mut enc = TiffEncoder::new(f).unwrap();
            let mut img = enc
                .new_image::<colortype::Gray8>(RC as u32, RR as u32)
                .unwrap();
            img.encoder()
                .write_tag(Tag::ModelTiepointTag, &tie[..])
                .unwrap();
            img.write_data(&wbm).unwrap();
        }
    }
}

/// A constant geoid cut: every base level tile of kind 1.
fn write_geoid(dir: &Path) {
    let g = Grid::WATER;
    let level = g.base_level(GEOID.base_level);
    let v = GEOID.channels[0].from_si(GEOID_M);
    for row in 0..g.tile_rows(level) {
        for col in 0..g.tile_cols(level) {
            let key = TileKey {
                kind: GEOID.id,
                level,
                row,
                col,
            };
            let t = Tile::from_values(key, &vec![v; water_tiles::grid::TILE_SAMPLES]).unwrap();
            write_tile(dir, &t).unwrap();
        }
    }
}

/// The expected level 0 sample at row `r`, column `c` of the small grid:
/// the nearest raw pixel, computed from the synthetic functions.
fn expected(r: u32, c: u32) -> Stored {
    let pd = f64::from(ROWS) / 180.0;
    let lat = 90.0 - (f64::from(r) + 0.5) / pd;
    let lon = -180.0 + (f64::from(c) + 0.5) / pd;
    let (la, lo) = (lat.floor() as i32, lon.floor() as i32);
    if !has_raw(la, lo) {
        return Stored::OCEAN;
    }
    let mut i = ((f64::from(la + 1) - lat) * RR as f64).round() as usize;
    let mut tla = la;
    if i == RR {
        // The tile to the south is read only inside the band (30 to 90).
        if has_raw(la - 1, lo) && la > 30 {
            tla = la - 1;
            i = 0;
        } else {
            i = RR - 1;
        }
    }
    let mut j = ((lon - f64::from(lo)) * RC as f64).round() as usize;
    if j == RC {
        if has_raw(tla, lo + 1) {
            return value(tla, lo + 1, i, 0);
        }
        j = RC - 1;
    }
    value(tla, lo, i, j)
}

fn value(lat: i32, lon: i32, i: usize, j: usize) -> Stored {
    let (pl, po) = pixel_place(lat, lon, i, j);
    match mask(pl, po) {
        1 => Stored::OCEAN,
        m @ (2 | 3) => Stored {
            class: m,
            fraction: 255,
            surface: ((f64::from(height(pl, po)) + GEOID_M) * 1000.0).round() as i32,
            depth: 0,
        },
        _ => Stored::default(),
    }
}

/// The independent coarser depth: the fraction-weighted mean of the
/// known depths (not 0) of the samples that are not ocean, 0 when none is
/// known, at least 1 otherwise.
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

/// A tile of the independent pyramid.
#[derive(Clone)]
enum T {
    U(Stored),
    F(Vec<Stored>),
}

impl T {
    fn get(&self, i: usize) -> Stored {
        match self {
            T::U(s) => *s,
            T::F(v) => v[i],
        }
    }

    fn settle(v: Vec<Stored>) -> T {
        if v.iter().all(|&s| s == v[0]) {
            T::U(v[0])
        } else {
            T::F(v)
        }
    }
}

fn uniform_state(s: Stored) -> TileState {
    if s == Stored::default() {
        TileState::Dry
    } else if s == Stored::OCEAN {
        TileState::Ocean
    } else {
        TileState::Stored
    }
}

/// The independent level 0: tiles away from every raw tile are open ocean.
fn level0(g: &Grid) -> BTreeMap<(u32, u32), T> {
    let n = g.tile_size();
    let span = 3.75;
    let mut m = BTreeMap::new();
    for r in 0..g.tile_rows(0) {
        for c in 0..g.tile_cols(0) {
            let north = 90.0 - span * f64::from(r);
            let west = -180.0 + span * f64::from(c);
            let near = north - span < 49.0 && north > 37.0 && west < 15.0 && west + span > 0.0;
            let t = if near {
                T::settle(
                    (0..FINE_TILE_SAMPLES as u32)
                        .map(|i| expected(r * n + i / n, c * n + i % n))
                        .collect(),
                )
            } else {
                T::U(Stored::OCEAN)
            };
            m.insert((r, c), t);
        }
    }
    m
}

/// The independent level `level` from the level below.
fn coarser(g: &Grid, level: u8, below: &BTreeMap<(u32, u32), T>) -> BTreeMap<(u32, u32), T> {
    let n = g.tile_size();
    let mut m = BTreeMap::new();
    for r in 0..g.tile_rows(level) {
        for c in 0..g.tile_cols(level) {
            if level <= 4 {
                let kids: Vec<&T> = (0..4)
                    .map(|k| &below[&(2 * r + k / 2, 2 * c + k % 2)])
                    .collect();
                if let T::U(s) = kids[0] {
                    if kids.iter().all(|k| matches!(k, T::U(v) if v == s)) {
                        m.insert((r, c), T::U(naive_coarse([*s; 4])));
                        continue;
                    }
                }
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

fn mtimes(dir: &Path, ids: &[u64]) -> Vec<std::time::SystemTime> {
    ids.iter()
        .map(|&id| {
            fs::metadata(fine_tile_path(dir, FineKey::from_id(id).unwrap()))
                .unwrap()
                .modified()
                .unwrap()
        })
        .collect()
}

#[test]
fn small_grid_pyramid_and_state_map() {
    let g = grid();
    assert_eq!(bands(&g), 3);
    let raw = tmp("fs-raw");
    let geoid = tmp("fs-geoid");
    write_raw(&raw);
    write_geoid(&geoid);
    let a = tmp("fs-a");
    let b = tmp("fs-b");

    // Whole band cuts on one and three threads.
    let mut cut = Vec::new();
    for band in 0..bands(&g) {
        let start = std::time::Instant::now();
        let wa = cut_band(&g, band, &raw, &geoid, &a, None, None, 1).unwrap();
        let secs = start.elapsed().as_secs_f64();
        let wb = cut_band(&g, band, &raw, &geoid, &b, None, None, 3).unwrap();
        assert_eq!(wa, wb);
        assert!(band_done(&a, band) && band_done(&b, band));
        assert_eq!(wa.states.len() as u32, 16 * g.tile_cols(0));
        let bytes: u64 = wa.entries.iter().map(|e| e.length).sum();
        println!(
            "band {band}: {} level 0 tiles, {} written, {bytes} bytes, {secs:.2} s",
            wa.states.len(),
            wa.entries.len()
        );
        cut.push(wa);
    }
    // The bands without raw tiles are all ocean and write nothing.
    for w in &cut[1..] {
        assert!(w.entries.is_empty());
        assert!(w.states.iter().all(|(_, s)| *s == TileState::Ocean));
    }

    // Resuming: a done band cut again rewrites nothing.
    let ids: Vec<u64> = cut[0].entries.iter().map(|e| e.id).collect();
    let before = mtimes(&a, &ids);
    assert_eq!(
        cut_band(&g, 0, &raw, &geoid, &a, None, None, 2).unwrap(),
        cut[0]
    );
    assert_eq!(mtimes(&a, &ids), before);

    // The fine finish on two thread counts gives the same bytes.
    let start = std::time::Instant::now();
    let fa = finish(&a, &g, 2).unwrap();
    println!(
        "finish: {} tiles, {} bytes, state map {} bytes, level 0 {:?}, {:.2} s",
        fa.tiles,
        fa.bytes,
        fa.state_bytes,
        fa.level0,
        start.elapsed().as_secs_f64()
    );
    let fb = finish(&b, &g, 1).unwrap();
    assert_eq!((fa.tiles, fa.bytes), (fb.tiles, fb.bytes));
    for f in [FINE_ENTRIES_FILE, STATE_FILE] {
        assert_eq!(fs::read(a.join(f)).unwrap(), fs::read(b.join(f)).unwrap());
    }

    // The manifest of the directory.
    pyramid_finish(&a, Grid::WATER, Options::default()).unwrap();
    let manifest = decode(&fs::read(a.join("manifest.bin")).unwrap()).unwrap();
    let entries = read_entries(&a.join(FINE_ENTRIES_FILE)).unwrap();
    assert_eq!(manifest.entries().len(), entries.len());
    // The state map is written but is not a source tile.
    assert!(manifest.lookup(STATE_ID).is_none());
    assert!(a.join(STATE_FILE).exists());

    // The state map round trips and is of the small grid.
    let map = read_state(&a).unwrap();
    assert_eq!(*map.grid(), g);
    assert_eq!(
        water_tiles::state::StateMap::decode(&map.encode()).unwrap(),
        map
    );

    // Every level against the independent pyramid.
    let mut level = level0(&g);
    let mut states: BTreeMap<(u32, u32), TileState> = level
        .iter()
        .map(|(&k, t)| {
            let s = match t {
                T::U(s) => uniform_state(*s),
                T::F(_) => TileState::Stored,
            };
            (k, s)
        })
        .collect();
    let mut seen = [0u64; 3];
    for l in g.levels() {
        if l > 0 {
            let next = coarser(&g, l, &level);
            if l < 4 {
                states = next
                    .keys()
                    .map(|&(r, c)| {
                        let kids: Vec<TileState> = (0..4)
                            .filter_map(|k| states.get(&(2 * r + k / 2, 2 * c + k % 2)).copied())
                            .collect();
                        ((r, c), TileState::parent(&kids))
                    })
                    .collect();
            }
            level = next;
        }
        for (&(row, col), t) in &level {
            let key = FineKey { level: l, row, col };
            let st = if l < 4 {
                states[&(row, col)]
            } else {
                TileState::Stored
            };
            assert_eq!(map.state(l, row, col), st, "{key}");
            if l < 4 {
                seen[st as usize] += 1;
            }
            let on_disk = fine_tile_path(&a, key).exists();
            assert_eq!(on_disk, st == TileState::Stored, "{key}");
            assert_eq!(manifest.lookup(key.id()).is_some(), on_disk, "{key}");
            match st {
                TileState::Stored => {
                    let got = read_fine(&a, key).unwrap();
                    let differ = (0..FINE_TILE_SAMPLES)
                        .filter(|&i| got.get(i) != t.get(i))
                        .count();
                    assert_eq!(differ, 0, "{key}");
                }
                s => {
                    let want = if s == TileState::Dry {
                        Stored::default()
                    } else {
                        Stored::OCEAN
                    };
                    assert!(matches!(t, T::U(v) if *v == want), "{key}");
                }
            }
        }
    }
    // The world has every state on levels 0 to 3, and a dry level 1 tile.
    assert!(seen.iter().all(|&n| n > 0), "{seen:?}");
    assert_eq!(map.state(1, 6, 25), TileState::Dry);
    assert_eq!(map.state(0, 11, 49), TileState::Dry);
    assert_eq!(map.state(0, 11, 48), TileState::Stored);
    assert_eq!(fa.level0[2], cut[0].stored() as u64);
    for d in [raw, geoid, a, b] {
        fs::remove_dir_all(d).unwrap();
    }
}

#[test]
fn synth_builds_a_whole_small_fine_pyramid() {
    use water_tiler::synth::{fine_region_on, synth_fine};
    let g = grid();
    let a = tmp("fs-synth-a");
    let b = tmp("fs-synth-b");
    let fa = synth_fine(&a, &g, 1).unwrap();
    let fb = synth_fine(&b, &g, 3).unwrap();
    assert_eq!((fa.tiles, fa.bytes), (fb.tiles, fb.bytes));
    for f in [FINE_ENTRIES_FILE, STATE_FILE] {
        assert_eq!(fs::read(a.join(f)).unwrap(), fs::read(b.join(f)).unwrap());
    }
    // One level 0 tile holds the whole made-up region; the rest is dry.
    assert_eq!(fine_region_on(&g), vec![(21, 53)]);
    assert_eq!(fa.level0, [g.tile_count(0) - 1, 0, 1, 0]);
    let map = read_state(&a).unwrap();
    let entries = read_entries(&a.join(FINE_ENTRIES_FILE)).unwrap();
    let ids: std::collections::BTreeSet<u64> = entries.iter().map(|e| e.id).collect();
    assert!(!ids.contains(&STATE_ID));
    let t = read_fine(
        &a,
        FineKey {
            level: 0,
            row: 21,
            col: 53,
        },
    )
    .unwrap();
    assert_eq!(t, water_tiles::fixture::fine_tile_on(&g, 21, 53));
    for level in g.levels() {
        for row in 0..g.tile_rows(level) {
            for col in 0..g.tile_cols(level) {
                let key = FineKey { level, row, col };
                let stored = level >= 4 || (row, col) == (21 >> level, 53 >> level);
                let want = if stored {
                    TileState::Stored
                } else {
                    TileState::Dry
                };
                assert_eq!(map.state(level, row, col), want, "{key}");
                assert_eq!(fine_tile_path(&a, key).exists(), stored, "{key}");
                assert_eq!(ids.contains(&key.id()), stored, "{key}");
            }
        }
    }
    // Far from the region every level 4 sample is dry.
    let far = read_fine(
        &a,
        FineKey {
            level: 4,
            row: 2,
            col: 0,
        },
    )
    .unwrap();
    assert!((0..FINE_TILE_SAMPLES).all(|i| far.get(i) == Stored::default()));
    for d in [a, b] {
        fs::remove_dir_all(d).unwrap();
    }
}

#[test]
fn finish_over_a_coarse_tile_without_ice_is_an_error() {
    // A coarse place takes its level 4 samples from the ice sheets: with
    // none given, there is nothing to take them from.
    let g = grid();
    let out = tmp("finish-coarse");
    for band in 0..water_tiler::land_water::bands(&g) {
        let mut w = water_tiler::land_water::Written::default();
        for r in band * 16..(band + 1) * 16 {
            for c in 0..g.tile_cols(0) {
                let s = if (r, c) == (5, 7) {
                    TileState::Coarse
                } else {
                    TileState::Dry
                };
                w.states.push(((r, c), s));
            }
        }
        water_tiler::land_water::write_band(&out, band, &w).unwrap();
    }
    let e = water_tiler::land_water::finish(&out, &g, 1).unwrap_err();
    assert!(e.0.contains("coarse place"), "{e}");
}
