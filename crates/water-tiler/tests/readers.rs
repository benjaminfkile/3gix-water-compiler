//! The readers of measured datasets on synthetic files of the real layouts
//! (W1b brief): each file cut and compared sample by sample with an
//! independent computation, the refusals, the nearest point fill on a
//! synthetic coast, `--box`, resuming, and thread independence.

use std::f64::consts::PI;
use std::fs;
use std::path::{Path, PathBuf};

use ndarray::{Array1, Array2};
use water_tiler::pyramid::{read_tile, tile_path};
use water_tiler::source::{cut, Region, SourceGrid};
use water_tiler::{geoid, optics, sea_surface, tides};
use water_tiles::coarse::{CONSTITUENTS, GEOID, SEA_SURFACE, TIDES, VALID, WATER_OPTICS};
use water_tiles::grid::{TILE_SAMPLES, TILE_SIZE};
use water_tiles::{Grid, Kind, TileKey};

/// 480 by 960 samples: every kind's base level is level 1, two tiles.
fn grid() -> Grid {
    Grid::new(480, 960).unwrap()
}

fn tmp(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

/// The geometry of a source grid, degrees: point `(i, j)` at
/// `lat0 + i dlat`, `lon0 + j dlon`.
#[derive(Copy, Clone)]
struct Geo {
    rows: usize,
    cols: usize,
    lat0: f64,
    dlat: f64,
    lon0: f64,
    dlon: f64,
}

/// The expected values of every sample of base level tile `(0, col)` of
/// `kind`, computed directly from the source values `v(ch, i, j)` (already
/// filled) and `has(i, j)`.
fn expected(
    kind: &Kind,
    geo: Geo,
    col: u32,
    v: &dyn Fn(usize, usize, usize) -> f64,
    has: &dyn Fn(usize, usize) -> bool,
) -> Vec<i32> {
    let g = grid();
    let level = g.base_level(kind.base_level);
    let mut out = vec![0; kind.channels.len() * TILE_SAMPLES];
    for i in 0..TILE_SIZE {
        for j in 0..TILE_SIZE {
            let r = i.min(g.data_rows(level) - 1);
            let c = (col * TILE_SIZE + j) % g.wrap_cols(level);
            let (lat, lon) = g.center(level, r, c);
            let (lat, lon) = (lat * 180.0 / PI, lon * 180.0 / PI);
            let y = (lat - geo.lat0) / geo.dlat;
            let x = (lon - geo.lon0) / geo.dlon;
            let (y0, x0) = (y.floor(), x.floor());
            let (fy, fx) = (y - y0, x - x0);
            let row = |k: f64| (k as i64).clamp(0, geo.rows as i64 - 1) as usize;
            let column = |k: f64| (k as i64).rem_euclid(geo.cols as i64) as usize;
            let (ra, rb) = (row(y0), row(y0 + 1.0));
            let (ca, cb) = (column(x0), column(x0 + 1.0));
            let at = (i * TILE_SIZE + j) as usize;
            for (ch, channel) in kind.channels.iter().enumerate() {
                out[ch * TILE_SAMPLES + at] = if kind.valid == Some(ch) {
                    if has(ra, ca) && has(ra, cb) && has(rb, ca) && has(rb, cb) {
                        VALID
                    } else {
                        0
                    }
                } else {
                    let top = (1.0 - fx) * v(ch, ra, ca) + fx * v(ch, ra, cb);
                    let bottom = (1.0 - fx) * v(ch, rb, ca) + fx * v(ch, rb, cb);
                    channel.from_si((1.0 - fy) * top + fy * bottom)
                };
            }
        }
    }
    out
}

fn key(kind: &Kind, col: u32) -> TileKey {
    TileKey {
        kind: kind.id,
        level: grid().base_level(kind.base_level),
        row: 0,
        col,
    }
}

/// Cuts `src` into `out` and compares both tiles with `expected`.
fn cut_and_compare(
    out: &Path,
    kind: &Kind,
    src: &SourceGrid,
    geo: Geo,
    v: &dyn Fn(usize, usize, usize) -> f64,
    has: &dyn Fn(usize, usize) -> bool,
) {
    let (w, s) = cut(out, grid(), kind, src, None, 2).unwrap();
    assert_eq!((w, s), (2, 0));
    for col in 0..2 {
        let (tile, _) = read_tile(out, key(kind, col)).unwrap();
        let want = expected(kind, geo, col, v, has);
        for ch in 0..kind.channels.len() {
            let got = tile.channel_values(ch);
            let diff = got
                .iter()
                .zip(&want[ch * TILE_SAMPLES..(ch + 1) * TILE_SAMPLES])
                .filter(|(a, b)| a != b)
                .count();
            assert_eq!(diff, 0, "{} tile {col} channel {ch}", kind.name);
        }
    }
}

/// Great circle distance between two points, degrees in, radians out.
fn arc(a: (f64, f64), b: (f64, f64)) -> f64 {
    let r = PI / 180.0;
    let (p1, p2) = (a.0 * r, b.0 * r);
    let dl = (b.1 - a.1) * r;
    let h = ((p2 - p1) / 2.0).sin().powi(2) + p1.cos() * p2.cos() * (dl / 2.0).sin().powi(2);
    2.0 * h.sqrt().min(1.0).asin()
}

/// For every point, the point whose values it takes: itself when it has a
/// value, else the nearest one that has one by brute force (distances
/// within 1e-12 radians are ties, broken by the lower row then column).
fn nearest_map(geo: Geo, has: &dyn Fn(usize, usize) -> bool) -> Vec<(usize, usize)> {
    let pos = |i: usize, j: usize| {
        (
            geo.lat0 + i as f64 * geo.dlat,
            geo.lon0 + j as f64 * geo.dlon,
        )
    };
    let valid: Vec<(usize, usize)> = (0..geo.rows)
        .flat_map(|i| (0..geo.cols).map(move |j| (i, j)))
        .filter(|&(i, j)| has(i, j))
        .collect();
    let mut map = Vec::with_capacity(geo.rows * geo.cols);
    for i in 0..geo.rows {
        for j in 0..geo.cols {
            if has(i, j) {
                map.push((i, j));
                continue;
            }
            let p = pos(i, j);
            let mut best = (f64::INFINITY, (0, 0));
            for &(a, b) in &valid {
                let d = arc(p, pos(a, b));
                if d < best.0 - 1e-12 {
                    best = (d, (a, b));
                }
            }
            map.push(best.1);
        }
    }
    map
}

// ---------------------------------------------------------------- geoid

const GEOID_SMALL: geoid::Layout = geoid::Layout { rows: 37, cols: 72 };

fn geoid_value(i: usize, j: usize) -> f32 {
    ((i * 7 + j * 13) % 50) as f32 - 25.0 + 0.125 * (j % 8) as f32
}

fn write_geoid(path: &Path, layout: geoid::Layout) {
    let mut b = Vec::new();
    for i in 0..layout.rows {
        let marker = (4 * layout.cols) as i32;
        b.extend_from_slice(&marker.to_le_bytes());
        for j in 0..layout.cols {
            b.extend_from_slice(&geoid_value(i, j).to_le_bytes());
        }
        b.extend_from_slice(&marker.to_le_bytes());
    }
    fs::write(path, b).unwrap();
}

fn geoid_geo() -> Geo {
    Geo {
        rows: 37,
        cols: 72,
        lat0: 90.0,
        dlat: -5.0,
        lon0: 0.0,
        dlon: 5.0,
    }
}

#[test]
fn geoid_cut_matches_independent_bilinear() {
    let dir = tmp("geoid-cut");
    let file = dir.join("geoid.bin");
    write_geoid(&file, GEOID_SMALL);
    let src = geoid::read(&file, GEOID_SMALL).unwrap();
    assert_eq!((src.rows, src.cols), (37, 72));
    // Row 0 is +90, column 0 longitude 0.
    assert_eq!(src.channels[0][0], geoid_value(0, 0));
    cut_and_compare(
        &dir.join("out"),
        &GEOID,
        &src,
        geoid_geo(),
        &|_, i, j| f64::from(geoid_value(i, j)),
        &|_, _| true,
    );
}

#[test]
fn geoid_refusals() {
    let dir = tmp("geoid-refuse");
    let file = dir.join("geoid.bin");
    write_geoid(&file, GEOID_SMALL);
    // The wrong shape: the file is not of the published layout.
    let e = geoid::read(&file, geoid::Layout::EGM2008_2_5).unwrap_err();
    assert!(e.0.contains("bytes"), "{e}");
    // A broken record marker.
    let mut b = fs::read(&file).unwrap();
    let rec = 8 + 4 * GEOID_SMALL.cols;
    b[3 * rec] = 0;
    let e = geoid::parse(&b, GEOID_SMALL).unwrap_err();
    assert!(e.0.contains("record 3"), "{e}");
    // A layout that is not twice as wide as tall less one row.
    let e = geoid::parse(&b, geoid::Layout { rows: 37, cols: 70 }).unwrap_err();
    assert!(e.0.contains("columns"), "{e}");
}

/// `--box` then a whole cut that resumes, on any reader's source.
fn box_and_resume(name: &str, kind: &Kind, src: &SourceGrid) {
    let out = tmp(name);
    // Western hemisphere only: tile column 0.
    let region = Region::parse("10,20,-100,-90").unwrap();
    assert_eq!(
        cut(&out, grid(), kind, src, Some(&region), 2).unwrap(),
        (1, 0)
    );
    assert!(tile_path(&out, key(kind, 0)).is_file());
    assert!(!tile_path(&out, key(kind, 1)).exists());
    // The whole cut resumes: the tile already there is kept.
    assert_eq!(cut(&out, grid(), kind, src, None, 2).unwrap(), (1, 1));
    let before = fs::read(tile_path(&out, key(kind, 1))).unwrap();
    assert_eq!(cut(&out, grid(), kind, src, None, 1).unwrap(), (0, 2));
    fs::remove_file(tile_path(&out, key(kind, 1))).unwrap();
    assert_eq!(cut(&out, grid(), kind, src, None, 3).unwrap(), (1, 1));
    assert_eq!(fs::read(tile_path(&out, key(kind, 1))).unwrap(), before);
}

#[test]
fn geoid_box_and_resume() {
    let dir = tmp("geoid-box");
    let file = dir.join("geoid.bin");
    write_geoid(&file, GEOID_SMALL);
    let src = geoid::read(&file, GEOID_SMALL).unwrap();
    box_and_resume("geoid-box-out", &GEOID, &src);
    // Longitudes east of 180 given as 0 to 360, and the box edges.
    let g = grid();
    let region = Region::parse("10,20,250,260").unwrap();
    assert!(!region.touches(&g, 1, 0, 1) && region.touches(&g, 1, 0, 0));
    let region = Region::parse("10,20,90,100").unwrap();
    assert!(region.touches(&g, 1, 0, 1) && !region.touches(&g, 1, 0, 0));
    assert!(Region::parse("1,2,3").is_err());
    assert!(Region::parse("2,1,3,4").is_err());
}

#[test]
fn sample_reads_a_cut_back() {
    let dir = tmp("geoid-sample");
    let file = dir.join("geoid.bin");
    write_geoid(&file, GEOID_SMALL);
    let src = geoid::read(&file, GEOID_SMALL).unwrap();
    let out = dir.join("out");
    cut(&out, grid(), &GEOID, &src, None, 1).unwrap();
    // At a source grid point (35 N, 240 E: row 11, column 48) the cut
    // reads a value between those of the source points around it.
    let v = water_tiler::probe::sample_point(&out, grid(), &GEOID, 35.0, -120.0).unwrap();
    let around: Vec<f64> = (10..=12)
        .flat_map(|i| (47..=49).map(move |j| f64::from(geoid_value(i, j))))
        .collect();
    let lo = around.iter().copied().fold(f64::INFINITY, f64::min);
    let hi = around.iter().copied().fold(f64::NEG_INFINITY, f64::max);
    assert!(
        lo - 0.005 <= v[0] && v[0] <= hi + 0.005,
        "{} not in {lo} to {hi}",
        v[0]
    );
}

// ---------------------------------------------------------- sea surface

const SEA_SMALL: sea_surface::Layout = sea_surface::Layout {
    rows: 90,
    cols: 180,
};

fn sea_raw(i: usize, j: usize) -> i32 {
    ((i * 1009 + j * 37 + i * j * 3) % 400_000) as i32 - 200_000
}

fn put_attr(loc: &hdf5::Location, name: &str, v: f64) {
    loc.new_attr::<f64>()
        .create(name)
        .unwrap()
        .write_scalar(&v)
        .unwrap();
}

fn put_attr32(loc: &hdf5::Location, name: &str, v: f32) {
    loc.new_attr::<f32>()
        .create(name)
        .unwrap()
        .write_scalar(&v)
        .unwrap();
}

fn put_coord(file: &hdf5::File, name: &str, v: Vec<f64>) {
    let a: Array1<f64> = v.into();
    file.new_dataset_builder()
        .with_data(&a)
        .create(name)
        .unwrap();
}

/// A synthetic DTU21 file; `variant` breaks one thing.
fn write_sea(path: &Path, variant: &str) {
    let (rows, cols) = (SEA_SMALL.rows, SEA_SMALL.cols);
    let s = 180.0 / rows as f64;
    let file = hdf5::File::create(path).unwrap();
    put_attr(&file, "semi_major_axis", 6378137.0);
    let inv_f = if variant == "flattening" {
        298.257222101
    } else {
        298.257223563
    };
    put_attr(&file, "inverse_flattening", inv_f);
    put_coord(
        &file,
        "lat",
        (0..rows).map(|i| -90.0 + (i as f64 + 0.5) * s).collect(),
    );
    put_coord(
        &file,
        "lon",
        (0..cols).map(|j| (j as f64 + 0.5) * s).collect(),
    );
    let data = Array2::from_shape_fn((rows, cols), |(i, j)| sea_raw(i, j));
    let ds = if variant == "type" {
        let d16 = data.mapv(|v| (v / 100) as i16);
        file.new_dataset_builder()
            .with_data(&d16)
            .create(sea_surface::VARIABLE)
            .unwrap()
    } else {
        file.new_dataset_builder()
            .chunk((32, 64))
            .shuffle()
            .deflate(4)
            .with_data(&data)
            .create(sea_surface::VARIABLE)
            .unwrap()
    };
    let scale = if variant == "scale" { 0.001 } else { 0.0001 };
    put_attr(&ds, "scale_factor", scale);
}

#[test]
fn sea_surface_cut_matches_independent_bilinear() {
    let dir = tmp("sea-cut");
    let file = dir.join("mss.nc");
    write_sea(&file, "");
    let src = sea_surface::read(&file, SEA_SMALL).unwrap();
    let geo = Geo {
        rows: 90,
        cols: 180,
        lat0: -89.0,
        dlat: 2.0,
        lon0: 1.0,
        dlon: 2.0,
    };
    cut_and_compare(
        &dir.join("out"),
        &SEA_SURFACE,
        &src,
        geo,
        &|_, i, j| f64::from((f64::from(sea_raw(i, j)) * 0.0001) as f32),
        &|_, _| true,
    );
}

#[test]
fn sea_surface_box_and_resume() {
    let dir = tmp("sea-box");
    let file = dir.join("mss.nc");
    write_sea(&file, "");
    let src = sea_surface::read(&file, SEA_SMALL).unwrap();
    box_and_resume("sea-box-out", &SEA_SURFACE, &src);
}

#[test]
fn sea_surface_refusals() {
    let dir = tmp("sea-refuse");
    let good = dir.join("good.nc");
    write_sea(&good, "");
    let e = sea_surface::read(&good, sea_surface::Layout::DTU21_1MIN).unwrap_err();
    assert!(e.0.contains("shape"), "{e}");
    for (variant, words) in [
        ("flattening", "inverse_flattening"),
        ("scale", "scale_factor"),
        ("type", "32-bit"),
    ] {
        let f = dir.join(format!("{variant}.nc"));
        write_sea(&f, variant);
        let e = sea_surface::read(&f, SEA_SMALL).unwrap_err();
        assert!(e.0.contains(words), "{variant}: {e}");
    }
}

// ---------------------------------------------------------------- tides

const TIDE_SMALL: tides::Layout = tides::Layout { rows: 37, cols: 73 };

fn tide_geo() -> Geo {
    Geo {
        rows: 37,
        cols: 72,
        lat0: -90.0,
        dlat: 5.0,
        lon0: 0.0,
        dlon: 5.0,
    }
}

/// Land: a block of the grid and a one point inlet.
fn tide_land(i: usize, j: usize) -> bool {
    ((15..22).contains(&i) && (10..20).contains(&j)) || (i == 30 && j == 40) || i == 0
}

fn tide_cm(k: usize, part: usize, i: usize, j: usize) -> f64 {
    ((k * 31 + part * 17 + i * 5 + j * 3) % 97) as f64 - 48.0 + 0.25
}

fn write_tides(dir: &Path, skip: Option<&str>) {
    let (rows, cols) = (TIDE_SMALL.rows, TIDE_SMALL.cols);
    for (k, c) in CONSTITUENTS.iter().enumerate() {
        if Some(*c) == skip {
            continue;
        }
        let file = hdf5::File::create(dir.join(tides::file_name(c))).unwrap();
        put_coord(
            &file,
            "lat",
            (0..rows).map(|i| -90.0 + 5.0 * i as f64).collect(),
        );
        put_coord(&file, "lon", (0..cols).map(|j| 5.0 * j as f64).collect());
        for (part, name) in ["real", "imag"].iter().enumerate() {
            let a = Array2::from_shape_fn((rows, cols), |(i, j)| {
                if j == cols - 1 {
                    // The repeated column 360, deliberately wrong.
                    9999.0
                } else if tide_land(i, j) {
                    0.0
                } else {
                    tide_cm(k, part, i, j)
                }
            });
            file.new_dataset_builder()
                .chunk((16, 32))
                .deflate(4)
                .with_data(&a)
                .create(*name)
                .unwrap();
        }
    }
}

#[test]
fn tides_fill_and_cut_match_independent_computation() {
    let dir = tmp("tides-cut");
    let input = dir.join("in");
    fs::create_dir_all(&input).unwrap();
    write_tides(&input, None);
    let src = tides::read(&input, TIDE_SMALL, 3).unwrap();
    let geo = tide_geo();
    let map = nearest_map(geo, &|i, j| !tide_land(i, j));
    // The fill on the synthetic coast, point by point.
    for i in 0..geo.rows {
        for j in 0..geo.cols {
            let (a, b) = map[i * geo.cols + j];
            for (ch, v) in src.channels.iter().enumerate() {
                let want = (tide_cm(ch / 2, ch % 2, a, b) / 100.0) as f32;
                assert_eq!(v[i * geo.cols + j], want, "point {i} {j} channel {ch}");
            }
        }
    }
    let v = |ch: usize, i: usize, j: usize| {
        let (a, b) = map[i * geo.cols + j];
        f64::from((tide_cm(ch / 2, ch % 2, a, b) / 100.0) as f32)
    };
    let out = dir.join("out");
    cut_and_compare(&out, &TIDES, &src, geo, &v, &|i, j| !tide_land(i, j));
    // The south pole row is land: the valid channel is 0 along the
    // southern edge of the lattice and 255 somewhere at sea.
    let (tile, _) = read_tile(&out, key(&TIDES, 0)).unwrap();
    let valid = tile.channel_values(34);
    assert!(valid.contains(&0) && valid.contains(&VALID));
    // Thread count does not change the bytes.
    let src1 = tides::read(&input, TIDE_SMALL, 1).unwrap();
    assert_eq!(src1, src);
    let out1 = dir.join("out1");
    cut(&out1, grid(), &TIDES, &src1, None, 1).unwrap();
    for col in 0..2 {
        assert_eq!(
            fs::read(tile_path(&out, key(&TIDES, col))).unwrap(),
            fs::read(tile_path(&out1, key(&TIDES, col))).unwrap()
        );
    }
}

#[test]
fn tides_box_and_resume() {
    let dir = tmp("tides-box");
    write_tides(&dir, None);
    let src = tides::read(&dir, TIDE_SMALL, 2).unwrap();
    box_and_resume("tides-box-out", &TIDES, &src);
}

#[test]
fn tides_refuse_a_missing_constituent_or_shape() {
    let dir = tmp("tides-refuse");
    write_tides(&dir, Some("MF"));
    let e = tides::read(&dir, TIDE_SMALL, 1).unwrap_err();
    assert!(e.0.contains("MF_ocean_eot20.nc"), "{e}");
    write_tides(&dir, None);
    let e = tides::read(&dir, tides::Layout::EOT20, 1).unwrap_err();
    assert!(e.0.contains("lat"), "{e}");
}

// -------------------------------------------------------- water optics

const OPT_SMALL: optics::Layout = optics::Layout {
    rows: 90,
    cols: 180,
};

fn optics_geo() -> Geo {
    Geo {
        rows: 90,
        cols: 180,
        lat0: 89.0,
        dlat: -2.0,
        lon0: -179.0,
        dlon: 2.0,
    }
}

fn opt_land(i: usize, j: usize) -> bool {
    (30..45).contains(&i) && (60..95).contains(&j)
}

/// A cell where only band 2 is fill.
fn opt_band2_gap(i: usize, j: usize) -> bool {
    i == 70 && j == 120
}

fn opt_raw(k: usize, i: usize, j: usize) -> i32 {
    let h = ((k * 101 + i * 13 + j * 7 + i * j) % 3000) as i32;
    match k {
        0 => h,              // chlorophyll, thousandths of mg/m^3
        1 => h * 3 + 10,     // Kd_490 raw
        _ => h * 7 - 26_000, // Rrs raw: some reflectances negative
    }
}

fn opt_si(k: usize, i: usize, j: usize) -> f64 {
    let r = f64::from(opt_raw(k, i, j));
    match k {
        0 => f64::from((r / 1000.0) as f32) * 1e-6,
        1 => r * 0.0002,
        _ => r * 0.000002 + 0.05,
    }
}

fn write_optics(dir: &Path, variant: &str) {
    let (rows, cols) = (OPT_SMALL.rows, OPT_SMALL.cols);
    let s = 2.0;
    for (k, product) in optics::PRODUCTS.iter().enumerate() {
        if variant == "missing" && k == 3 {
            continue;
        }
        let suite = match k {
            0 => "CHL",
            1 => "KD",
            _ => "RRS",
        };
        let name = format!("AQUA_MODIS.20020704_20250131.L3m.CU.{suite}.{product}.4km.nc");
        let file = hdf5::File::create(dir.join(&name)).unwrap();
        if variant == "doubled" && k == 1 {
            let other = name.replace("20250131", "20240131");
            fs::write(dir.join(other), b"").unwrap();
        }
        put_coord(
            &file,
            "lat",
            (0..rows).map(|i| 90.0 - (i as f64 + 0.5) * s).collect(),
        );
        put_coord(
            &file,
            "lon",
            (0..cols).map(|j| -180.0 + (j as f64 + 0.5) * s).collect(),
        );
        let missing = |i, j| opt_land(i, j) || (k == 4 && opt_band2_gap(i, j));
        if k == 0 {
            let a = Array2::from_shape_fn((rows, cols), |(i, j)| {
                if missing(i, j) {
                    -32767.0f32
                } else {
                    (f64::from(opt_raw(0, i, j)) / 1000.0) as f32
                }
            });
            let ds = file
                .new_dataset_builder()
                .with_data(&a)
                .create(*product)
                .unwrap();
            put_attr32(&ds, "_FillValue", -32767.0);
        } else {
            let a = Array2::from_shape_fn((rows, cols), |(i, j)| {
                if missing(i, j) {
                    -32767i16
                } else {
                    opt_raw(k, i, j) as i16
                }
            });
            let ds = file
                .new_dataset_builder()
                .chunk((32, 64))
                .deflate(4)
                .with_data(&a)
                .create(*product)
                .unwrap();
            if k == 1 {
                put_attr32(&ds, "scale_factor", 0.0002);
            } else {
                put_attr32(&ds, "scale_factor", 0.000002);
                let off = if variant == "offset" { 0.0 } else { 0.05 };
                put_attr32(&ds, "add_offset", off);
            }
        }
    }
}

#[test]
fn optics_fill_and_cut_match_independent_computation() {
    let dir = tmp("optics-cut");
    let input = dir.join("in");
    fs::create_dir_all(&input).unwrap();
    write_optics(&input, "");
    let src = optics::read(&input, OPT_SMALL, 2).unwrap();
    let geo = optics_geo();
    let has = |i, j| !opt_land(i, j) && !opt_band2_gap(i, j);
    let map = nearest_map(geo, &has);
    let v = |ch: usize, i: usize, j: usize| {
        let (a, b) = map[i * geo.cols + j];
        f64::from(opt_si(ch, a, b) as f32)
    };
    for i in 0..geo.rows {
        for j in 0..geo.cols {
            for (ch, c) in src.channels.iter().enumerate() {
                assert_eq!(f64::from(c[i * geo.cols + j]), v(ch, i, j), "{i} {j} {ch}");
            }
        }
    }
    let out = dir.join("out");
    cut_and_compare(&out, &WATER_OPTICS, &src, geo, &v, &has);
    // Negative reflectances are stored as 0.
    let (tile, _) = read_tile(&out, key(&WATER_OPTICS, 0)).unwrap();
    assert!(tile.channel_values(2).contains(&0));
}

#[test]
fn optics_box_and_resume() {
    let dir = tmp("optics-box");
    write_optics(&dir, "");
    let src = optics::read(&dir, OPT_SMALL, 2).unwrap();
    box_and_resume("optics-box-out", &WATER_OPTICS, &src);
}

#[test]
fn optics_refusals() {
    for (variant, words) in [
        ("missing", "no file of Rrs_547"),
        ("doubled", "2 files of Kd_490"),
        ("offset", "add_offset"),
    ] {
        let dir = tmp(&format!("optics-{variant}"));
        write_optics(&dir, variant);
        let e = optics::read(&dir, OPT_SMALL, 1).unwrap_err();
        assert!(e.0.contains(words), "{variant}: {e}");
    }
    let dir = tmp("optics-shape");
    write_optics(&dir, "");
    let e = optics::read(&dir, optics::Layout::MODIS_4KM, 1).unwrap_err();
    assert!(e.0.contains("lat"), "{e}");
}
