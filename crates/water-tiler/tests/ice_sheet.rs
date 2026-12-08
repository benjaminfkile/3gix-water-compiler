//! The ice sheet reader (W3a brief items 3 and 4): the projection against
//! fixed points and along the edge of each grid, and the reader over
//! synthetic files of each layout.

use std::fs;
use std::path::{Path, PathBuf};

use ndarray::Array2;
use water_tiler::ice_sheet::{project, IceSheet, Polar, Sheet, A, F};
use water_tiles::fine::class;

fn tmp(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("ice-sheet");
    fs::create_dir_all(&dir).unwrap();
    dir.join(name)
}

#[test]
fn projection_matches_the_table() {
    let table = [
        (Sheet::South, -75.0f64, 123.5f64, 1366558.108, -904505.080),
        (Sheet::South, -66.25, -60.5, -2277370.680, 1288474.337),
        (Sheet::South, -71.0, 0.0, 0.000, 2082760.109),
        (Sheet::South, -90.0, 0.0, 0.0, 0.0),
        (Sheet::North, 72.58, -38.46, 216534.546, -1888774.828),
        (Sheet::North, 60.1, -43.2, 104019.316, -3309948.310),
        (Sheet::North, 83.5, -30.0, 182429.434, -680835.915),
        (Sheet::North, 70.0, -45.0, 0.000, -2187927.649),
    ];
    for (sheet, lat, lon, x, y) in table {
        let (px, py) = project(&sheet.projection(), lat.to_radians(), lon.to_radians());
        assert!(
            (px - x).abs() < 1e-3 && (py - y).abs() < 1e-3,
            "{sheet:?} {lat} {lon}: {px:.4} {py:.4}"
        );
    }
}

#[test]
fn projection_of_the_sea_ice_grids() {
    let (n, s) = (Polar::NSIDC_NORTH, Polar::NSIDC_SOUTH);
    let table = [
        (n, 70.0f64, -45.0f64, 0.000, -2187973.819),
        (n, 85.0, 10.0, 443962.486, -310865.880),
        (n, 60.0, -170.0, -2722231.073, 1906126.718),
        (n, 75.5, 100.25, 899955.294, 1297280.196),
        (s, -70.0, 0.0, 0.000, 2187973.819),
        (s, -85.0, 10.0, 94113.513, 533744.256),
        (s, -60.0, -170.0, -577072.924, -3272743.180),
        (s, -75.5, 100.25, 1553680.115, -280951.132),
    ];
    for (p, lat, lon, x, y) in table {
        let (px, py) = project(&p, lat.to_radians(), lon.to_radians());
        assert!(
            (px - x).abs() < 1e-3 && (py - y).abs() < 1e-3,
            "{lat} {lon}: {px:.4} {py:.4}"
        );
    }
}

/// The inverse projection by Snyder's iteration (equations 21-39 and 7-9),
/// with the standard library's functions: an independent check.
fn inverse(sheet: Sheet, x: f64, y: f64) -> (f64, f64) {
    let e2 = F * (2.0 - F);
    let e = e2.sqrt();
    let (pc, l0) = match sheet {
        Sheet::South => (71f64.to_radians(), 0.0),
        Sheet::North => (70f64.to_radians(), -45f64.to_radians()),
    };
    let (x, y) = match sheet {
        Sheet::North => (x, y),
        Sheet::South => (-x, -y),
    };
    let t_of = |p: f64| {
        let s = p.sin();
        (std::f64::consts::FRAC_PI_4 - p / 2.0).tan()
            / ((1.0 - e * s) / (1.0 + e * s)).powf(e / 2.0)
    };
    let mc = pc.cos() / (1.0 - e2 * pc.sin() * pc.sin()).sqrt();
    let rho = (x * x + y * y).sqrt();
    let t = rho * t_of(pc) / (A * mc);
    let mut phi = std::f64::consts::FRAC_PI_2 - 2.0 * t.atan();
    for _ in 0..50 {
        let s = phi.sin();
        phi = std::f64::consts::FRAC_PI_2
            - 2.0 * (t * ((1.0 - e * s) / (1.0 + e * s)).powf(e / 2.0)).atan();
    }
    let dl = x.atan2(-y);
    match sheet {
        Sheet::North => (phi, l0 + dl),
        Sheet::South => (-phi, -(dl) + l0),
    }
}

#[test]
fn projection_round_the_edge_of_each_grid() {
    let grids = [
        (
            Sheet::South,
            -3_333_000.0,
            3_333_000.0,
            -3_333_000.0,
            3_333_000.0,
        ),
        (
            Sheet::North,
            -652_925.0,
            879_625.0,
            -3_384_425.0,
            -632_675.0,
        ),
    ];
    for (sheet, x0, x1, y0, y1) in grids {
        for k in 0..=40 {
            let u = f64::from(k) / 40.0;
            for (x, y) in [
                (x0 + u * (x1 - x0), y0),
                (x0 + u * (x1 - x0), y1),
                (x0, y0 + u * (y1 - y0)),
                (x1, y0 + u * (y1 - y0)),
            ] {
                let (lat, lon) = inverse(sheet, x, y);
                let (px, py) = project(&sheet.projection(), lat, lon);
                assert!(
                    (px - x).abs() < 1e-3 && (py - y).abs() < 1e-3,
                    "{sheet:?} {x} {y}: {px} {py}"
                );
            }
        }
    }
}

const N: usize = 24;

/// The synthetic layout: `(x0, y0, step)` of each sheet.
fn layout(sheet: Sheet) -> (i32, i32, i32) {
    match sheet {
        Sheet::South => (1_000_000, -500_000, 500),
        Sheet::North => (100_000, -2_000_000, 150),
    }
}

/// The mask by column: ocean, bare land, grounded ice, floating ice, class
/// 4, grounded ice again (whose row 0 is fill).
fn mask(j: usize) -> i8 {
    match j {
        0..4 => 0,
        4..8 => 1,
        8..14 => 2,
        14..18 => 3,
        18..21 => 4,
        _ => 2,
    }
}

fn surface(i: usize, j: usize) -> f32 {
    if j >= 21 && i == 0 {
        -9999.0
    } else {
        1000.0 + i as f32 + 3.0 * j as f32
    }
}

fn thickness(i: usize, j: usize) -> f32 {
    500.0 + 2.0 * i as f32 + j as f32
}

fn geoid(_i: usize, j: usize) -> f32 {
    10.0 + 0.25 * j as f32
}

fn firn(i: usize, _j: usize) -> f32 {
    5.0 + 0.5 * i as f32
}

/// Writes a synthetic file of `sheet`'s layout: `N` cells a side, the real
/// variable names and types, `y` descending.
fn write(sheet: Sheet) -> PathBuf {
    let path = tmp(match sheet {
        Sheet::South => "south.nc",
        Sheet::North => "north.nc",
    });
    let _ = fs::remove_file(&path);
    let (x0, y0, step) = layout(sheet);
    let f = hdf5::File::create(&path).unwrap();
    let xs: Vec<i32> = (0..N as i32).map(|j| x0 + j * step).collect();
    let ys: Vec<i32> = (0..N as i32).map(|i| y0 - i * step).collect();
    f.new_dataset_builder().with_data(&xs).create("x").unwrap();
    f.new_dataset_builder().with_data(&ys).create("y").unwrap();
    let m = Array2::from_shape_fn((N, N), |(_, j)| mask(j));
    f.new_dataset_builder()
        .with_data(&m)
        .create("mask")
        .unwrap();
    let put = |name: &str, v: fn(usize, usize) -> f32, attr: bool| {
        let a = Array2::from_shape_fn((N, N), |(i, j)| v(i, j));
        let ds = f.new_dataset_builder().with_data(&a).create(name).unwrap();
        if attr {
            ds.new_attr::<f32>()
                .shape(())
                .create("_FillValue")
                .unwrap()
                .write_scalar(&-9999.0f32)
                .unwrap();
        }
    };
    let north = sheet == Sheet::North;
    put("surface", surface, !north);
    put("thickness", thickness, !north);
    put("bed", |i, j| thickness(i, j) - 2000.0, true);
    put("geoid", geoid, false);
    if !north {
        put("firn", firn, true);
    }
    path
}

/// The latitude and longitude of the point at fractional row `i` and
/// column `j` of `sheet`'s synthetic grid.
fn at(sheet: Sheet, i: f64, j: f64) -> (f64, f64) {
    let (x0, y0, step) = layout(sheet);
    let step = f64::from(step);
    inverse(sheet, f64::from(x0) + j * step, f64::from(y0) - i * step)
}

fn top(sheet: Sheet, i: usize, j: usize) -> f64 {
    let f = if sheet == Sheet::South {
        firn(i, j)
    } else {
        0.0
    };
    f64::from(surface(i, j) + geoid(i, j) + f)
}

fn thick(sheet: Sheet, i: usize, j: usize) -> f64 {
    let f = if sheet == Sheet::South {
        firn(i, j)
    } else {
        0.0
    };
    f64::from(thickness(i, j) + f)
}

#[test]
fn reader_over_synthetic_files() {
    for sheet in [Sheet::South, Sheet::North] {
        let ice = IceSheet::open(&write(sheet), sheet).unwrap();
        assert_eq!((ice.rows, ice.cols), (N, N));
        let s = |i: f64, j: f64| {
            let (lat, lon) = at(sheet, i, j);
            ice.sample(lat, lon)
        };
        let close = |a: f64, b: f64| (a - b).abs() < 1e-3;
        // Cell centers give the stored values.
        for i in [1usize, 7, 23] {
            for j in [8usize, 13] {
                let v = s(i as f64, j as f64).unwrap();
                assert_eq!(v.class, class::LAND_ICE);
                assert!(close(v.top, top(sheet, i, j)), "{sheet:?} {v:?}");
                assert!(close(v.thickness, thick(sheet, i, j)));
            }
            let v = s(i as f64, 15.0).unwrap();
            assert_eq!(v.class, class::FLOATING_ICE);
            assert!(close(v.top, top(sheet, i, 15)));
            // Ocean and bare land: no ice, but inside the grid.
            for j in [1.0, 5.0] {
                let v = s(i as f64, j).unwrap();
                assert_eq!((v.class, v.top, v.thickness), (class::NONE, 0.0, 0.0));
            }
            // Class 4: a lake under the ice in the south, land outside
            // the sheet in the north.
            let v = s(i as f64, 19.0).unwrap();
            if sheet == Sheet::South {
                assert_eq!(v.class, class::LAND_ICE);
                assert!(close(v.thickness, thick(sheet, i, 19)));
            } else {
                assert_eq!(v.class, class::NONE);
            }
        }
        // Fill holds no ice.
        assert_eq!(s(0.0, 22.0).unwrap().class, class::NONE);
        // Between an ice cell and one without: the ice cell's values.
        let v = s(5.0, 7.6).unwrap();
        assert_eq!(v.class, class::LAND_ICE);
        assert!(close(v.top, top(sheet, 5, 8)), "{v:?}");
        assert!(close(v.thickness, thick(sheet, 5, 8)));
        // Between two ice cells: bilinear.
        let v = s(5.0, 9.25).unwrap();
        let want = 0.75 * top(sheet, 5, 9) + 0.25 * top(sheet, 5, 10);
        assert!(close(v.top, want), "{v:?} {want}");
        // Outside the grid: none.
        assert!(s(-1.0, 10.0).is_none());
        assert!(s(10.0, N as f64 + 0.5).is_none());
        assert!(s(N as f64, 3.0).is_none());
        // Firn is added in the south and absent in the north.
        let v = s(4.0, 10.0).unwrap();
        let bare = f64::from(surface(4, 10) + geoid(4, 10));
        if sheet == Sheet::South {
            assert!(close(v.top - bare, f64::from(firn(4, 10))));
        } else {
            assert!(close(v.top, bare));
        }
    }
}

#[test]
fn uneven_axes_are_refused() {
    let path = tmp("uneven.nc");
    let _ = fs::remove_file(&path);
    let f = hdf5::File::create(&path).unwrap();
    let xs: Vec<i32> = vec![0, 150, 300, 451];
    let ys: Vec<i32> = vec![0, -150, -300, -450];
    f.new_dataset_builder().with_data(&xs).create("x").unwrap();
    f.new_dataset_builder().with_data(&ys).create("y").unwrap();
    drop(f);
    assert!(IceSheet::open(&path, Sheet::North).is_err());
}
