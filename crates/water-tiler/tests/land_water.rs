//! The fine tile cut of `water-tiler land-water-band` (W2a brief item 4) on
//! synthetic raw tiles written by the test in the raw GLO-30 layout
//! (GeoTIFF, `f32` heights and a `u8` water body mask, pixel is point, the
//! tiepoint at the tile's north west corner, 3600 rows and fewer columns),
//! with a missing tile that must read as ocean. Compared sample by sample
//! with an independent computation; a tile is written exactly when it is
//! neither all dry nor all ocean; the level above against an independent
//! pyramid; resuming and thread independence.

use std::collections::BTreeMap;
use std::fs;
use std::path::{Path, PathBuf};

use tiff::encoder::{colortype, TiffEncoder};
use tiff::tags::Tag;
use water_tiler::land_water::{band_done, cut_band, fine_tile_path, read_fine, tile_name};
use water_tiler::pyramid::write_tile;
use water_tiler::source::Region;
use water_tiles::coarse::{Tile, GEOID};
use water_tiles::fine::{class, coarsen_tile, FineKey, FineTile, Stored, FINE_TILE_SAMPLES};
use water_tiles::state::TileState;
use water_tiles::{Grid, TileKey};

const ROWS: usize = 3600;
/// Narrower than 3600, as raw tiles are away from the equator.
const COLS: usize = 2400;
const GEOID_M: f64 = 17.25;
/// Band 7: latitudes 58 to 62.
const BAND: u32 = 7;
/// The raw tiles written: (59, 10) and (58, 10). (59, 11) and (58, 11) are
/// missing: ocean.
const TILES: [(i32, i32); 2] = [(59, 10), (58, 10)];

fn tmp(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

/// The synthetic mask at a pixel's place (degrees).
fn mask(lat: f64, lon: f64) -> u8 {
    let (dy, dx) = (lat - 59.0, lon - 10.6);
    if lon > 10.9 {
        1
    } else if dy * dy + dx * dx < 0.15 * 0.15 {
        2
    } else if (lat - 58.8).abs() < 0.01 {
        3
    } else {
        0
    }
}

/// The synthetic height at a pixel's place (degrees).
fn height(lat: f64, lon: f64) -> f32 {
    match mask(lat, lon) {
        1 => 0.0,
        2 => 100.5,
        3 => (40.0 + 10.0 * (lon - 10.0)) as f32,
        _ => (300.0 + lat) as f32,
    }
}

fn pixel_place(lat: i32, lon: i32, i: usize, j: usize) -> (f64, f64) {
    (
        f64::from(lat + 1) - i as f64 / ROWS as f64,
        f64::from(lon) + j as f64 / COLS as f64,
    )
}

fn write_raw(dir: &Path) {
    for &(lat, lon) in &TILES {
        let mut dem = Vec::with_capacity(ROWS * COLS);
        let mut wbm = Vec::with_capacity(ROWS * COLS);
        for i in 0..ROWS {
            for j in 0..COLS {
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
            .new_image::<colortype::Gray32Float>(COLS as u32, ROWS as u32)
            .unwrap();
        img.encoder()
            .write_tag(Tag::ModelTiepointTag, &tie[..])
            .unwrap();
        img.write_data(&dem).unwrap();
        let f = fs::File::create(dir.join(format!("{name}_WBM.tif"))).unwrap();
        let mut enc = TiffEncoder::new(f).unwrap();
        let mut img = enc
            .new_image::<colortype::Gray8>(COLS as u32, ROWS as u32)
            .unwrap();
        img.encoder()
            .write_tag(Tag::ModelTiepointTag, &tie[..])
            .unwrap();
        img.write_data(&wbm).unwrap();
    }
}

/// A constant geoid cut: every base level tile of kind 1 the band reads.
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

/// The expected level 0 sample at row `r`, column `c` of the fine grid:
/// the nearest raw pixel, computed from the synthetic functions.
fn expected(r: u32, c: u32) -> Stored {
    let lat = 90.0 - (f64::from(r) + 0.5) / 3840.0;
    let lon = -180.0 + (f64::from(c) + 0.5) / 3840.0;
    let (la, lo) = (lat.floor() as i32, lon.floor() as i32);
    if !TILES.contains(&(la, lo)) {
        return Stored::OCEAN;
    }
    let mut i = ((f64::from(la + 1) - lat) * ROWS as f64).round() as usize;
    let mut tla = la;
    if i == ROWS {
        if TILES.contains(&(la - 1, lo)) {
            tla = la - 1;
            i = 0;
        } else {
            i = ROWS - 1;
        }
    }
    let mut j = ((lon - f64::from(lo)) * COLS as f64).round() as usize;
    let mut tlo = lo;
    if j == COLS {
        if TILES.contains(&(tla, lo + 1)) {
            tlo = lo + 1;
            j = 0;
        } else {
            j = COLS - 1;
        }
    }
    let (pl, po) = pixel_place(tla, tlo, i, j);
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

/// Level 0 tiles of the box: rows 123 to 125 (59.25 to 58.5 degrees),
/// columns 762 to 764 (10.5 to 11.25 degrees).
fn region() -> Region {
    Region {
        lat_min: 58.55,
        lat_max: 59.2,
        lon_min: 10.55,
        lon_max: 11.2,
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

/// An independent level 1 sample from four level 0 samples.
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
    let surface = mean(&|s| f64::from(s.surface)) as i32;
    let depth = naive_depth(&four);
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
        surface,
        depth,
    }
}

#[test]
fn band_cut_matches_an_independent_computation() {
    let raw = tmp("lw-raw");
    let geoid = tmp("lw-geoid");
    write_raw(&raw);
    write_geoid(&geoid);
    let a = tmp("lw-a");
    let b = tmp("lw-b");
    let start = std::time::Instant::now();
    let wa = cut_band(
        &Grid::FINE,
        BAND,
        &raw,
        &geoid,
        &a,
        Some(&region()),
        None,
        1,
    )
    .unwrap();
    let secs = start.elapsed().as_secs_f64();
    let bytes: u64 = wa.entries.iter().map(|e| e.length).sum();
    println!(
        "box cut: {} tiles, {bytes} bytes, {secs:.2} s on one thread",
        wa.entries.len()
    );
    let wb = cut_band(
        &Grid::FINE,
        BAND,
        &raw,
        &geoid,
        &b,
        Some(&region()),
        None,
        3,
    )
    .unwrap();
    assert_eq!(wa, wb);
    assert!(!band_done(&a, BAND));

    // Every tile of the box, written or not, against the independent
    // computation; a tile is written exactly when it is neither all dry nor
    // all ocean.
    let mut decoded: BTreeMap<(u32, u32), FineTile> = BTreeMap::new();
    let (mut seen_lake, mut seen_river, mut seen_ocean, mut seen_land) = (0, 0, 0, 0);
    for row in 123..=125u32 {
        for col in 762..=764u32 {
            let key = FineKey { level: 0, row, col };
            let want: Vec<Stored> = (0..FINE_TILE_SAMPLES as u32)
                .map(|i| expected(row * 960 + i / 960, col * 960 + i % 960))
                .collect();
            let state = if want.iter().all(|&s| s == Stored::default()) {
                TileState::Dry
            } else if want.iter().all(|&s| s == Stored::OCEAN) {
                TileState::Ocean
            } else {
                TileState::Stored
            };
            let wet = state == TileState::Stored;
            assert_eq!(fine_tile_path(&a, key).exists(), wet, "{key}");
            assert!(wa.states.contains(&((row, col), state)), "{key}");
            let got = if wet {
                let t = read_fine(&a, key).unwrap();
                assert_eq!(
                    fs::read(fine_tile_path(&a, key)).unwrap(),
                    fs::read(fine_tile_path(&b, key)).unwrap()
                );
                t
            } else if state == TileState::Ocean {
                FineTile::filled(key, Stored::OCEAN)
            } else {
                FineTile::filled(key, Stored::default())
            };
            for (i, w) in want.iter().enumerate() {
                let g = got.get(i);
                assert_eq!(
                    (g.class, g.fraction, g.depth),
                    (w.class, w.fraction, w.depth)
                );
                assert!((g.surface - w.surface).abs() <= 1, "{key} {i}: {g:?} {w:?}");
                match g.class {
                    class::LAKE => seen_lake += 1,
                    class::RIVER => seen_river += 1,
                    class::OCEAN => seen_ocean += 1,
                    _ => seen_land += 1,
                }
            }
            decoded.insert((row, col), got);
        }
    }
    assert!(seen_lake > 0 && seen_river > 0 && seen_ocean > 0 && seen_land > 0);
    // A lake sample's surface is its raw height plus the geoid.
    let lake = decoded[&(124, 762)].get(10);
    assert_eq!(lake.class, class::LAKE);
    assert_eq!(lake.surface, 117_750);

    // The level 1 tile over rows 124, 125 and columns 762, 763 against an
    // independent pyramid.
    let kids = [(124, 762), (124, 763), (125, 762), (125, 763)].map(|k| &decoded[&k]);
    let key1 = FineKey {
        level: 1,
        row: 62,
        col: 381,
    };
    let one = coarsen_tile(key1, kids);
    let mut differ = 0;
    for i in 0..960usize {
        for j in 0..960usize {
            let (r, c) = (2 * i, 2 * j);
            let s = |rr: usize, cc: usize| {
                let t = kids[(rr / 960) * 2 + cc / 960];
                t.get((rr % 960) * 960 + cc % 960)
            };
            let want = naive_coarse([s(r, c), s(r, c + 1), s(r + 1, c), s(r + 1, c + 1)]);
            let got = one.get(i * 960 + j);
            if got != want {
                differ += 1;
            }
        }
    }
    assert_eq!(differ, 0);

    // Resuming: running again rewrites nothing and lists the same tiles.
    let before: Vec<_> = wa
        .entries
        .iter()
        .map(|e| {
            let k = FineKey::from_id(e.id).unwrap();
            fs::metadata(fine_tile_path(&a, k))
                .unwrap()
                .modified()
                .unwrap()
        })
        .collect();
    let again = cut_band(
        &Grid::FINE,
        BAND,
        &raw,
        &geoid,
        &a,
        Some(&region()),
        None,
        2,
    )
    .unwrap();
    assert_eq!(again, wa);
    let after: Vec<_> = wa
        .entries
        .iter()
        .map(|e| {
            let k = FineKey::from_id(e.id).unwrap();
            fs::metadata(fine_tile_path(&a, k))
                .unwrap()
                .modified()
                .unwrap()
        })
        .collect();
    assert_eq!(before, after);
    for d in [raw, geoid, a, b] {
        fs::remove_dir_all(d).unwrap();
    }
}
