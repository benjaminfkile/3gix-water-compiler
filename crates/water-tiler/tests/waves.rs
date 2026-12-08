//! The ERA5 waves reader and cut (W8 brief item 4) on a small synthetic
//! file of the layout: 5 degree cells, a land patch with no value in any
//! month, and a month where part of the sea has no value. Base samples
//! against an independent computation, the longitude wrap, and the same
//! bytes with 1 and 4 threads.

use std::fs;
use std::path::{Path, PathBuf};

use ndarray::{Array1, Array3};
use water_tiler::pyramid::read_tile;
use water_tiler::waves;
use water_tiles::coarse::{waves as ch, VALID, WAVES};
use water_tiles::grid::TILE_SIZE;
use water_tiles::{Grid, TileKey};

/// 480 by 960 samples: the wave kinds' base level is level 1, one row of
/// two tiles of 0.75 degree samples.
fn grid() -> Grid {
    Grid::new(480, 960).unwrap()
}

fn tmp(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("waves");
    fs::create_dir_all(&dir).unwrap();
    let p = dir.join(name);
    let _ = fs::remove_dir_all(&p);
    let _ = fs::remove_file(&p);
    p
}

const ROWS: usize = 37;
const COLS: usize = 72;
const STEP: f64 = 5.0;

/// No value in any month: rows 10 to 13, columns 20 to 24 (land).
fn land(i: usize, j: usize) -> bool {
    (10..14).contains(&i) && (20..25).contains(&j)
}

/// No value in month 3 only: rows 25 to 29, columns 40 to 49 (ice).
fn ice(m: usize, i: usize, j: usize) -> bool {
    m == 3 && (25..30).contains(&i) && (40..50).contains(&j)
}

/// The made-up value of variable `v` at cell `(i, j)` in month `m`, or NaN.
fn value(v: usize, m: usize, i: usize, j: usize) -> f32 {
    if land(i, j) || ice(m, i, j) {
        return f32::NAN;
    }
    let (a, b, mm) = (i as f32, j as f32, m as f32);
    match v {
        0 => 0.5 + 0.05 * a + 0.03 * b + 0.1 * mm,
        1 => 4.0 + 0.1 * a + 0.02 * b + 0.2 * mm,
        2 => 0.9 - 0.02 * a - 0.001 * b,
        _ => -0.5 + 0.02 * a + 0.002 * b + 0.01 * mm,
    }
}

fn write(path: &Path) {
    let f = hdf5::File::create(path).unwrap();
    let lat: Array1<f64> = (0..ROWS).map(|i| 90.0 - i as f64 * STEP).collect();
    let lon: Array1<f64> = (0..COLS).map(|j| j as f64 * STEP).collect();
    f.new_dataset_builder()
        .with_data(&lat)
        .create("latitude")
        .unwrap();
    f.new_dataset_builder()
        .with_data(&lon)
        .create("longitude")
        .unwrap();
    for (v, name) in waves::VARIABLES.iter().enumerate() {
        let a = Array3::from_shape_fn((12, ROWS, COLS), |(m, i, j)| value(v, m, i, j));
        f.new_dataset_builder().with_data(&a).create(*name).unwrap();
    }
    let count = Array3::from_shape_fn((12, ROWS, COLS), |(m, i, j)| {
        if value(0, m, i, j).is_nan() {
            0i32
        } else {
            720
        }
    });
    f.new_dataset_builder()
        .with_data(&count)
        .create("count")
        .unwrap();
}

/// The expected values at `lat`, `lon` (degrees) in month `m`, computed
/// apart from the reader: bilinear over the cells with a value, weights
/// scaled to sum to 1.
fn expected(m: usize, lat: f64, lon: f64) -> Option<[f64; 4]> {
    let lon = if lon < 0.0 { lon + 360.0 } else { lon };
    let y = (90.0 - lat) / STEP;
    let x = lon / STEP;
    let (i0, j0) = (y.floor() as usize, x.floor() as usize);
    let (ty, tx) = (y - y.floor(), x - x.floor());
    let mut acc = [0.0; 4];
    let mut ws = 0.0;
    for (di, wy) in [(0, 1.0 - ty), (1, ty)] {
        for (dj, wx) in [(0, 1.0 - tx), (1, tx)] {
            let (i, j) = (i0 + di, (j0 + dj) % COLS);
            if i >= ROWS || value(0, m, i, j).is_nan() || wy * wx <= 0.0 {
                continue;
            }
            ws += wy * wx;
            for (v, a) in acc.iter_mut().enumerate() {
                *a += wy * wx * f64::from(value(v, m, i, j));
            }
        }
    }
    (ws > 0.0).then(|| acc.map(|a| a / ws))
}

/// The stored channels of base level sample `(r, c)` of month `m` in
/// `out`.
fn stored(out: &Path, m: usize, r: u32, c: u32) -> [i32; 5] {
    let g = grid();
    let key = TileKey {
        kind: WAVES[m].id,
        level: g.base_level(WAVES[m].base_level),
        row: r / TILE_SIZE,
        col: c / TILE_SIZE,
    };
    let (t, _) = read_tile(out, key).unwrap();
    let i = ((r % TILE_SIZE) * TILE_SIZE + c % TILE_SIZE) as usize;
    [0, 1, 2, 3, 4].map(|ch| t.value(ch, i))
}

#[test]
fn cut_matches_an_independent_computation() {
    let file = tmp("waves.nc");
    write(&file);
    let f = waves::read(&file).unwrap();
    assert_eq!((f.rows, f.cols), (ROWS, COLS));
    let g = grid();
    let level = g.base_level(WAVES[0].base_level);
    let out = tmp("cut-1");
    waves::cut(&out, g, &f, None, 1).unwrap();
    let (rows, cols) = (g.data_rows(level), g.wrap_cols(level));
    let (mut valid, mut not_valid) = (0, 0);
    for m in [0usize, 3, 11] {
        for r in (0..rows).step_by(7) {
            for c in (0..cols).step_by(5).chain([0, cols - 1]) {
                let (lat, lon) = g.center(level, r, c);
                let s = stored(&out, m, r, c);
                match expected(m, lat.to_degrees(), lon.to_degrees()) {
                    Some(e) => {
                        valid += 1;
                        assert_eq!(s[ch::VALID], VALID);
                        for (k, e) in e.iter().enumerate() {
                            let want = WAVES[m].channels[k].from_si(*e);
                            assert!((s[k] - want).abs() <= 1, "{m} {r} {c} {k} {} {want}", s[k]);
                        }
                    }
                    None => {
                        not_valid += 1;
                        assert_eq!(s, [0; 5], "{m} {r} {c}");
                    }
                }
            }
        }
    }
    assert!(valid > 1000 && not_valid > 0, "{valid} {not_valid}");

    // The land patch has no value in any month; the ice patch none in
    // month 3 only. Centers of cells (11, 22) and (27, 45).
    let at = |lat: f64, lon: f64| {
        let p = g.position(level, lat.to_radians(), lon.to_radians());
        (p.y.floor() as u32, p.x.floor() as u32)
    };
    let (r, c) = at(90.0 - 11.5 * STEP, 22.5 * STEP);
    for m in 0..12 {
        assert_eq!(stored(&out, m, r, c)[ch::VALID], 0, "land in month {m}");
    }
    let (r, c) = at(90.0 - 27.5 * STEP, 45.5 * STEP - 360.0);
    assert_eq!(stored(&out, 3, r, c)[ch::VALID], 0);
    assert_eq!(stored(&out, 2, r, c)[ch::VALID], VALID);
    assert_eq!(stored(&out, 4, r, c)[ch::VALID], VALID);
}

#[test]
fn longitude_wraps() {
    let file = tmp("wrap.nc");
    write(&file);
    let f = waves::read(&file).unwrap();
    let month = f.month(0).unwrap();
    // Just west of longitude 0: between column 71 (355 degrees) and
    // column 0.
    let lat = (90.0 - 2.0 * STEP).to_radians();
    let lon = (-1.25f64).to_radians();
    let got = month.sample(lat, lon).unwrap();
    let a = f64::from(value(0, 0, 2, 71));
    let b = f64::from(value(0, 0, 2, 0));
    let want = a * 0.25 + b * 0.75;
    assert!((got[0] - want).abs() < 1e-6, "{} {want}", got[0]);
    assert_eq!(Some(got), expected(0, 90.0 - 2.0 * STEP, -1.25));
}

#[test]
fn the_thread_count_changes_nothing() {
    let file = tmp("threads.nc");
    write(&file);
    let f = waves::read(&file).unwrap();
    let (a, b) = (tmp("threads-1"), tmp("threads-4"));
    waves::cut(&a, grid(), &f, None, 1).unwrap();
    waves::cut(&b, grid(), &f, None, 4).unwrap();
    let g = grid();
    for kind in WAVES.iter() {
        let level = g.base_level(kind.base_level);
        for col in 0..g.tile_cols(level) {
            for row in 0..g.tile_rows(level) {
                let key = TileKey {
                    kind: kind.id,
                    level,
                    row,
                    col,
                };
                let (x, _) = read_tile(&a, key).unwrap();
                let (y, _) = read_tile(&b, key).unwrap();
                assert_eq!(x.encode(), y.encode());
            }
        }
    }
}
