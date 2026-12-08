//! The sea ice reader and cut (W3c brief item 6) on synthetic files of the
//! layout of the NOAA/NSIDC record, a few dozen cells a side: the month
//! means, the fit, the cut, and its independence of the thread count.

use std::fs;
use std::path::{Path, PathBuf};

use ndarray::{Array1, Array2, Array3};
use water_tiler::ice_sheet::{project, Polar};
use water_tiler::pyramid::read_tile;
use water_tiler::sea_ice::{
    self, days_from_civil, evaluate, month_middle, signed_amount, Fit, Layout, SeaIceGrid,
};
use water_tiles::coarse::{sea_ice as ch, SEA_ICE, VALID};
use water_tiles::grid::{TILE_SAMPLES, TILE_SIZE};
use water_tiles::{Grid, TileKey};

/// 480 by 960 samples: the sea ice base level is level 1, two tiles.
fn grid() -> Grid {
    Grid::new(480, 960).unwrap()
}

fn tmp(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("sea-ice");
    fs::create_dir_all(&dir).unwrap();
    let p = dir.join(name);
    let _ = fs::remove_dir_all(&p);
    let _ = fs::remove_file(&p);
    p
}

/// Cells a side.
const N: usize = 30;

/// Cell spacing, meters.
const STEP: f64 = 250_000.0;

/// The cell of the north grid placed on a base level sample's center.
const CENTER_CELL: (usize, usize) = (10, 14);

/// The base level sample `(row, col)` the north grid's [`CENTER_CELL`] is
/// placed on: near 70 N, 30 E.
fn center_sample(g: &Grid) -> (u32, u32) {
    let level = g.base_level(SEA_ICE.base_level);
    let s = 180.0 / f64::from(g.rows() >> level);
    (((90.0 - 70.0) / s) as u32, ((180.0 + 30.0) / s) as u32)
}

/// The synthetic layout of a hemisphere: [`N`] cells a side of [`STEP`];
/// the north one with [`CENTER_CELL`] at [`center_sample`]'s center.
fn layout(north: bool) -> Layout {
    if north {
        let g = grid();
        let level = g.base_level(SEA_ICE.base_level);
        let (r, c) = center_sample(&g);
        let (lat, lon) = g.center(level, r, c);
        let (x, y) = project(&Polar::NSIDC_NORTH, lat, lon);
        Layout {
            rows: N,
            cols: N,
            x0: x - CENTER_CELL.1 as f64 * STEP,
            y0: y + CENTER_CELL.0 as f64 * STEP,
            step: STEP,
            polar: Polar::NSIDC_NORTH,
            full: 2.0,
        }
    } else {
        let h = (N as f64 - 1.0) / 2.0 * STEP;
        Layout {
            rows: N,
            cols: N,
            x0: -h,
            y0: h,
            step: STEP,
            polar: Polar::NSIDC_SOUTH,
            full: 1.0,
        }
    }
}

/// Cells with a special role, `(row, col)`.
const ALL_YEAR: (usize, usize) = (20, 3);
const WINTER: (usize, usize) = (21, 4);
const NEVER: (usize, usize) = (22, 5);
const GAP: (usize, usize) = (23, 6);

/// The surface type of cell `(i, j)`: land along row 0, coast and lake on
/// row 1, the pole hole (north only) around the pole, ocean elsewhere.
fn mask(l: &Layout, north: bool, i: usize, j: usize) -> u8 {
    let (x, y) = (l.x0 + j as f64 * l.step, l.y0 - i as f64 * l.step);
    if i == 0 {
        250
    } else if i == 1 {
        if j.is_multiple_of(2) {
            200
        } else {
            75
        }
    } else if north && x * x + y * y < 300_000.0 * 300_000.0 {
        100
    } else {
        50
    }
}

/// The concentration of an ocean cell in a month (1 to 12) of the years
/// averaged, percent.
fn conc(i: usize, j: usize, month: u32) -> u8 {
    let m = month as usize;
    match (i, j) {
        ALL_YEAR => 95,
        // North winter: ice December to April, none June to September.
        WINTER => match month {
            12 | 1..=4 => 90,
            6..=9 => 0,
            _ => 50,
        },
        NEVER => 0,
        _ => ((i * 7 + j * 3 + m * 11) % 101) as u8,
    }
}

/// The stored value of cell `(i, j)` in `year`, `month`: 100 outside the
/// years averaged, fill in March 2000 at [`GAP`], [`conc`] otherwise.
fn stored(i: usize, j: usize, year: i64, month: u32) -> u8 {
    if !(1991..=2020).contains(&year) {
        100
    } else if (i, j) == GAP && year == 2000 && month == 3 {
        255
    } else {
        conc(i, j, month)
    }
}

/// Writes a synthetic file of `l`, months from November 1988 to March
/// 2022, at `path`.
fn write(path: &Path, l: &Layout, north: bool) {
    let mut months = Vec::new();
    let (mut y, mut m) = (1988i64, 11u32);
    while (y, m) <= (2022, 3) {
        months.push((y, m));
        (y, m) = if m == 12 { (y + 1, 1) } else { (y, m + 1) };
    }
    let f = hdf5::File::create(path).unwrap();
    let xs: Array1<f64> = (0..l.cols).map(|j| l.x0 + j as f64 * l.step).collect();
    let ys: Array1<f64> = (0..l.rows).map(|i| l.y0 - i as f64 * l.step).collect();
    let ts: Array1<f64> = months
        .iter()
        .map(|&(y, m)| days_from_civil(y, m) as f64)
        .collect();
    f.new_dataset_builder().with_data(&xs).create("x").unwrap();
    f.new_dataset_builder().with_data(&ys).create("y").unwrap();
    f.new_dataset_builder()
        .with_data(&ts)
        .create("time")
        .unwrap();
    let mk = Array2::from_shape_fn((l.rows, l.cols), |(i, j)| mask(l, north, i, j));
    let c = Array3::from_shape_fn((months.len(), l.rows, l.cols), |(t, i, j)| {
        if mk[(i, j)] == 50 {
            stored(i, j, months[t].0, months[t].1)
        } else {
            255
        }
    });
    let ds = f
        .new_dataset_builder()
        .chunk((1, l.rows, l.cols))
        .deflate(4)
        .with_data(&c)
        .create(sea_ice::CONCENTRATION)
        .unwrap();
    ds.new_attr::<f32>()
        .create("scale_factor")
        .unwrap()
        .write_scalar(&0.01f32)
        .unwrap();
    ds.new_attr::<u8>()
        .create("_FillValue")
        .unwrap()
        .write_scalar(&255u8)
        .unwrap();
    let g = f.create_group(sea_ice::SUPPLEMENTARY).unwrap();
    g.new_dataset_builder()
        .with_data(&mk)
        .create(sea_ice::SURFACE_TYPE)
        .unwrap();
}

/// Writes and reads the file of a hemisphere, named for the test `name`.
fn read(name: &str, north: bool) -> SeaIceGrid {
    let l = layout(north);
    let path = tmp(&format!(
        "{name}-{}.nc",
        if north { "north" } else { "south" }
    ));
    write(&path, &l, north);
    sea_ice::read(&path, l).unwrap()
}

/// The terms expected of twelve mean concentrations (percent).
fn expected(c: [f64; 12], full: f64) -> [f64; 5] {
    Fit::new().terms(&c.map(|c| signed_amount(c * 0.01, full)))
}

fn close(a: &[f64; 5], b: &[f64; 5], tol: f64) -> bool {
    a.iter().zip(b).all(|(x, y)| (x - y).abs() <= tol)
}

#[test]
fn month_means_and_masks() {
    for north in [true, false] {
        let g = read("means", north);
        let l = g.layout;
        for i in 0..N {
            for j in 0..N {
                let t = g.terms[i * N + j];
                match mask(&l, north, i, j) {
                    50 => {
                        // Outside the years averaged every value is 100,
                        // and the fill at GAP is skipped: the means are
                        // exactly conc().
                        let c = std::array::from_fn(|m| f64::from(conc(i, j, m as u32 + 1)));
                        let want = expected(c, l.full);
                        assert!(close(&t.unwrap(), &want, 1e-12), "{i} {j}");
                    }
                    100 => {
                        let want = expected([100.0; 12], l.full);
                        let t = t.unwrap();
                        assert!(close(&t, &want, 1e-12));
                        assert!((t[0] - l.full).abs() < 1e-12);
                    }
                    _ => assert_eq!(t, None, "{i} {j}"),
                }
            }
        }
        // No ice at all is still valid: mean -H 0.15 / 0.85, no terms.
        let t = g.terms[NEVER.0 * N + NEVER.1].unwrap();
        assert!((t[0] + l.full * 0.15 / 0.85).abs() < 1e-12);
        assert!(t[1..].iter().all(|v| v.abs() < 1e-12));
    }
    // The pole hole is there in the north.
    let g = read("hole", true);
    let l = g.layout;
    assert!((0..N * N).any(|k| mask(&l, true, k / N, k % N) == 100));
}

#[test]
fn fit_recovers_and_signs() {
    let fit = Fit::new();
    let made_up = [0.3, -0.7, 0.45, 0.12, -0.08];
    let g: [f64; 12] =
        std::array::from_fn(|m| evaluate(&made_up, month_middle(2005, m as u32 + 1)));
    let got = fit.terms(&g);
    assert!(close(&got, &made_up, 1e-9), "{got:?}");

    let g = read("fit", true);
    let all = g.terms[ALL_YEAR.0 * N + ALL_YEAR.1].unwrap();
    assert!(all[0] > 0.0);
    assert!(all[1..].iter().all(|v| v.abs() < 1e-9), "{all:?}");
    let winter = g.terms[WINTER.0 * N + WINTER.1].unwrap();
    for year in [2005, 2010, 2030] {
        assert!(evaluate(&winter, month_middle(year, 1)) > 0.0);
        assert!(evaluate(&winter, month_middle(year, 2)) > 0.0);
        assert!(evaluate(&winter, month_middle(year, 7)) < 0.0);
        assert!(evaluate(&winter, month_middle(year, 8)) < 0.0);
    }
}

#[test]
fn cut_samples_tropics_and_threads() {
    let (north, south) = (read("cut", true), read("cut", false));
    let g = grid();
    let level = g.base_level(SEA_ICE.base_level);
    let a = tmp("cut-1");
    let b = tmp("cut-4");
    sea_ice::cut(&a, g, &north, &south, None, 1).unwrap();
    sea_ice::cut(&b, g, &north, &south, None, 4).unwrap();
    let mut valid = [0usize; 2];
    for row in 0..g.tile_rows(level) {
        for col in 0..g.tile_cols(level) {
            let key = TileKey {
                kind: SEA_ICE.id,
                level,
                row,
                col,
            };
            let (ta, ea) = read_tile(&a, key).unwrap();
            let (tb, eb) = read_tile(&b, key).unwrap();
            assert_eq!(ea.sha256, eb.sha256);
            assert_eq!(ta, tb);
            for k in 0..TILE_SAMPLES {
                let r = row * TILE_SIZE + k as u32 / TILE_SIZE;
                let (lat, _) = g.center(level, r.min(g.data_rows(level) - 1), 0);
                let v = ta.value(ch::VALID, k);
                if lat.to_degrees().abs() < 15.0 {
                    assert_eq!(v, 0, "tropics");
                }
                if v == VALID {
                    valid[usize::from(lat < 0.0)] += 1;
                } else {
                    assert!((0..5).all(|c| ta.value(c, k) == 0));
                }
            }
        }
    }
    assert!(valid[0] > 100 && valid[1] > 100, "{valid:?}");

    // At a cell center the sample is the cell's terms within the step.
    let (r, c) = center_sample(&g);
    let n = TILE_SIZE;
    let key = TileKey {
        kind: SEA_ICE.id,
        level,
        row: r / n,
        col: c / n,
    };
    let (t, _) = read_tile(&a, key).unwrap();
    let k = ((r % n) * n + c % n) as usize;
    let want = north.terms[CENTER_CELL.0 * N + CENTER_CELL.1].unwrap();
    assert_eq!(t.value(ch::VALID, k), VALID);
    for (chan, w) in want.iter().enumerate() {
        let step = SEA_ICE.channels[chan].step;
        assert!((t.si(chan, k) - w).abs() < step, "{chan}");
    }
}

#[test]
fn refusals() {
    let l = layout(false);
    let path = tmp("refused.nc");
    write(&path, &l, false);
    let mut other = l;
    other.x0 += 5000.0;
    assert!(sea_ice::read(&path, other).is_err());
    let mut other = l;
    other.rows += 1;
    assert!(sea_ice::read(&path, other).is_err());
}
