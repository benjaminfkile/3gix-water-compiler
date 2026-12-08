//! Glaciers cut into the bands (W3b2 brief items 2 and 3), on a fine grid
//! of two bands (30720 rows: bands of 90 degrees, level 0 tiles of 5.625
//! degrees) with synthetic shapefile pairs: a glacier inside one tile, one
//! across four tiles and both bands, two overlapping glaciers in two
//! region files, a glacier over a GLO-30 lake and over the sea, one over no
//! raw tile, and one inside a synthetic ice sheet's ice. Every sample of
//! every tile they or the raw tiles reach is checked against an
//! independent computation; then determinism and the setting errors.

mod common;

use std::collections::BTreeSet;
use std::fs;
use std::path::{Path, PathBuf};
use std::sync::OnceLock;

use common::ice_world::{ice_value, tmp, write_geoid, GEOID_M};
use ndarray::Array2;
use tiff::encoder::{colortype, TiffEncoder};
use tiff::tags::Tag;
use water_tiler::glaciers::{rasterize, GlacierDir, GlacierRaster};
use water_tiler::ice_sheet::{IceSheet, Sheet};
use water_tiler::land_water::{
    band_done_glaciers, cut_band_glaciers, fine_grid, finish_glaciers, read_fine, tile_name,
    IceFiles, Written,
};
use water_tiles::fine::{class, uniform_sample, FineKey, Stored};
use water_tiles::state::TileState;
use water_tiles::Grid;

const ROWS: u32 = 30_720;
/// Raw pixels per raw tile side.
const RP: usize = 8;

fn grid() -> Grid {
    fine_grid(ROWS, 2 * ROWS).unwrap()
}

type Ring = Vec<[f64; 2]>;

fn square(w: f64, s: f64, e: f64, n: f64) -> Ring {
    vec![[w, s], [w, n], [e, n], [e, s], [w, s]]
}

// Raw tiles: an equator block and a block near the south pole.
fn has_raw(lat: i32, lon: i32) -> bool {
    ((-2..=1).contains(&lat) && (5..=12).contains(&lon)) || (lat == -89 && (24..=26).contains(&lon))
}

/// The water body mask at a pixel's place (degrees): a lake and a sea
/// under the glacier `G5`.
fn mask(lat: f64, lon: f64) -> u8 {
    if (0.875..=1.125).contains(&lat) && (8.75..=9.0).contains(&lon) {
        2
    } else if lon >= 9.25 && (0.5..=1.75).contains(&lat) {
        1
    } else {
        0
    }
}

fn height(lat: f64, lon: f64) -> f32 {
    match mask(lat, lon) {
        2 => 120.5,
        1 => 0.0,
        _ => (300.0 + 10.0 * lat + 3.0 * lon) as f32,
    }
}

fn pixel_place(lat: i32, lon: i32, i: usize, j: usize) -> (f64, f64) {
    (
        f64::from(lat + 1) - i as f64 / RP as f64,
        f64::from(lon) + j as f64 / RP as f64,
    )
}

fn write_raw(dir: &Path) {
    for lat in -90..90 {
        for lon in -180..180 {
            if !has_raw(lat, lon) {
                continue;
            }
            let (mut dem, mut wbm) = (Vec::new(), Vec::new());
            for i in 0..RP {
                for j in 0..RP {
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
                .new_image::<colortype::Gray32Float>(RP as u32, RP as u32)
                .unwrap();
            img.encoder()
                .write_tag(Tag::ModelTiepointTag, &tie[..])
                .unwrap();
            img.write_data(&dem).unwrap();
            let f = fs::File::create(dir.join(format!("{name}_WBM.tif"))).unwrap();
            let mut enc = TiffEncoder::new(f).unwrap();
            let mut img = enc
                .new_image::<colortype::Gray8>(RP as u32, RP as u32)
                .unwrap();
            img.encoder()
                .write_tag(Tag::ModelTiepointTag, &tie[..])
                .unwrap();
            img.write_data(&wbm).unwrap();
        }
    }
}

/// A small south sheet: 21 cells of 20 km, grounded ice within 180 km of
/// the pole, ocean beyond.
fn write_ice(path: &Path) {
    let _ = fs::remove_file(path);
    let (n, step) = (21usize, 20_000i32);
    let h = step * (n as i32 - 1) / 2;
    let f = hdf5::File::create(path).unwrap();
    let xs: Vec<i32> = (0..n as i32).map(|j| -h + j * step).collect();
    let ys: Vec<i32> = (0..n as i32).map(|i| h - i * step).collect();
    f.new_dataset_builder().with_data(&xs).create("x").unwrap();
    f.new_dataset_builder().with_data(&ys).create("y").unwrap();
    let rho = |i: usize, j: usize| {
        let (x, y) = (f64::from(xs[j]), f64::from(ys[i]));
        (x * x + y * y).sqrt()
    };
    let m = Array2::from_shape_fn((n, n), |(i, j)| if rho(i, j) < 180_000.0 { 2i8 } else { 0 });
    f.new_dataset_builder()
        .with_data(&m)
        .create("mask")
        .unwrap();
    let put = |name: &str, v: &dyn Fn(usize, usize) -> f32| {
        let a = Array2::from_shape_fn((n, n), |(i, j)| v(i, j));
        f.new_dataset_builder().with_data(&a).create(name).unwrap();
    };
    put("surface", &|i, j| (2000.0 - 0.001 * rho(i, j)) as f32);
    put("thickness", &|_, _| 1500.0);
    put("bed", &|_, _| -100.0);
    put("geoid", &|_, _| -20.0);
    put("firn", &|_, _| 8.0);
}

/// The glaciers by region file, in file name order.
/// A region file's name and its glaciers, id and rings.
type Region = (&'static str, Vec<(&'static str, Vec<Ring>)>);

fn regions() -> Vec<Region> {
    vec![
        (
            "RGI2000-v7.0-G-01_a",
            vec![
                // Inside one tile.
                ("G1", vec![square(6.0, 1.0, 6.4, 1.4)]),
                // The first of two that overlap: it wins.
                ("G3", vec![square(7.0, -1.0, 7.5, -0.5)]),
                // Across four tiles and both bands.
                (
                    "G2",
                    vec![vec![
                        [10.9, -0.4],
                        [11.6, -0.3],
                        [11.5, 0.35],
                        [11.0, 0.3],
                        [10.9, -0.4],
                    ]],
                ),
            ],
        ),
        (
            "RGI2000-v7.0-G-02_b",
            vec![
                ("G4", vec![square(7.3, -0.8, 7.8, -0.3)]),
                // Over a lake and the sea.
                ("G5", vec![square(8.5, 0.5, 9.5, 1.5)]),
                // Inside the ice sheet's ice.
                ("G6", vec![square(25.0, -88.8, 26.0, -88.6)]),
                // Over no raw tile: stays ocean.
                ("G7", vec![square(100.0, 30.0, 100.3, 30.2)]),
            ],
        ),
    ]
}

fn bbox(rings: &[Ring]) -> [f64; 4] {
    let mut b = [f64::INFINITY, f64::INFINITY, -f64::INFINITY, -f64::INFINITY];
    for p in rings.iter().flatten() {
        b = [
            b[0].min(p[0]),
            b[1].min(p[1]),
            b[2].max(p[0]),
            b[3].max(p[1]),
        ];
    }
    b
}

fn shp_bytes(recs: &[(&str, Vec<Ring>)]) -> Vec<u8> {
    let mut body = Vec::new();
    for (i, (_, rings)) in recs.iter().enumerate() {
        let mut c = Vec::new();
        c.extend(15i32.to_le_bytes());
        for v in bbox(rings) {
            c.extend(v.to_le_bytes());
        }
        let n: usize = rings.iter().map(Vec::len).sum();
        c.extend((rings.len() as i32).to_le_bytes());
        c.extend((n as i32).to_le_bytes());
        let mut at = 0i32;
        for ring in rings {
            c.extend(at.to_le_bytes());
            at += ring.len() as i32;
        }
        for p in rings.iter().flatten() {
            c.extend(p[0].to_le_bytes());
            c.extend(p[1].to_le_bytes());
        }
        for _ in 0..2 {
            c.extend(0f64.to_le_bytes());
            c.extend(1000f64.to_le_bytes());
            for _ in 0..n {
                c.extend(500f64.to_le_bytes());
            }
        }
        body.extend((i as i32 + 1).to_be_bytes());
        body.extend((c.len() as i32 / 2).to_be_bytes());
        body.extend(c);
    }
    let mut h = vec![0u8; 100];
    h[0..4].copy_from_slice(&9994i32.to_be_bytes());
    h[24..28].copy_from_slice(&(((100 + body.len()) / 2) as i32).to_be_bytes());
    h[28..32].copy_from_slice(&1000i32.to_le_bytes());
    h[32..36].copy_from_slice(&15i32.to_le_bytes());
    h.extend(body);
    h
}

/// The area of a ring in km2 on a sphere, roughly: only the estimate's
/// input, any value will do.
fn area_km2(rings: &[Ring]) -> f64 {
    let b = bbox(rings);
    (b[2] - b[0]) * (b[3] - b[1]) * 111.2 * 111.2 * ((b[1] + b[3]) / 2.0).to_radians().cos()
}

fn dbf_bytes(recs: &[(&str, Vec<Ring>)]) -> Vec<u8> {
    let fields: [(&str, u8); 2] = [("rgi_id", 30), ("area_km2", 24)];
    let header = 32 + 32 * fields.len() + 1;
    let reclen = 1 + fields.iter().map(|f| f.1 as usize).sum::<usize>();
    let mut b = vec![0u8; 32];
    b[0] = 3;
    b[4..8].copy_from_slice(&(recs.len() as u32).to_le_bytes());
    b[8..10].copy_from_slice(&(header as u16).to_le_bytes());
    b[10..12].copy_from_slice(&(reclen as u16).to_le_bytes());
    for (k, (name, len)) in fields.iter().enumerate() {
        let mut d = [0u8; 32];
        d[..name.len()].copy_from_slice(name.as_bytes());
        d[11] = if k == 0 { b'C' } else { b'N' };
        d[16] = *len;
        b.extend(d);
    }
    b.push(0x0D);
    for (id, rings) in recs {
        b.push(b' ');
        b.extend(format!("{id:<30}").as_bytes());
        b.extend(format!("{:>24}", format!("{:.6}", area_km2(rings))).as_bytes());
    }
    b.push(0x1A);
    b
}

fn write_glaciers(dir: &Path) {
    for (name, recs) in regions() {
        fs::write(dir.join(format!("{name}.shp")), shp_bytes(&recs)).unwrap();
        fs::write(dir.join(format!("{name}.dbf")), dbf_bytes(&recs)).unwrap();
    }
    // Other files beside the pairs are not read.
    fs::write(dir.join("README.txt"), b"not a region").unwrap();
}

struct Inputs {
    raw: PathBuf,
    geoid: PathBuf,
    ice: PathBuf,
    glaciers: PathBuf,
}

fn inputs() -> &'static Inputs {
    static I: OnceLock<Inputs> = OnceLock::new();
    I.get_or_init(|| {
        let raw = tmp("gc-raw");
        let geoid = tmp("gc-geoid");
        let ice = tmp("gc-ice").join("south.nc");
        let glaciers = tmp("gc-glaciers");
        write_raw(&raw);
        write_geoid(&geoid);
        write_ice(&ice);
        write_glaciers(&glaciers);
        Inputs {
            raw,
            geoid,
            ice,
            glaciers,
        }
    })
}

fn ice_files() -> IceFiles {
    IceFiles {
        south: Some(inputs().ice.clone()),
        north: None,
    }
}

fn dir() -> GlacierDir {
    GlacierDir::open(&inputs().glaciers).unwrap()
}

/// Cuts both bands into `out` on `threads` threads.
fn cut(out: &Path, threads: usize) -> Vec<Written> {
    let i = inputs();
    let g = grid();
    (0..2)
        .map(|band| {
            cut_band_glaciers(
                &g,
                band,
                &i.raw,
                &i.geoid,
                out,
                None,
                None,
                &ice_files(),
                Some(&dir()),
                threads,
            )
            .unwrap()
        })
        .collect()
}

fn built() -> &'static (PathBuf, Vec<Written>) {
    static B: OnceLock<(PathBuf, Vec<Written>)> = OnceLock::new();
    B.get_or_init(|| {
        let out = tmp("gc-four");
        let start = std::time::Instant::now();
        let w = cut(&out, 4);
        println!(
            "two bands with glaciers cut on 4 threads in {:.2} s",
            start.elapsed().as_secs_f64()
        );
        (out, w)
    })
}

/// The independent level 0 sample by GLO-30 alone: the nearest raw pixel
/// as height and mask value, `None` where no raw tile is.
fn glo30(r: u32, c: u32) -> Option<(f32, u8)> {
    let pd = f64::from(ROWS) / 180.0;
    let lat = 90.0 - (f64::from(r) + 0.5) / pd;
    let lon = -180.0 + (f64::from(c) + 0.5) / pd;
    let (la, lo) = (lat.floor() as i32, lon.floor() as i32);
    if !has_raw(la, lo) {
        return None;
    }
    let mut i = ((f64::from(la + 1) - lat) * RP as f64).round() as usize;
    let mut tla = la;
    if i == RP {
        // The tile to the south counts only in the same band (bands of 90
        // degrees: south edges 0 and up, and below 0).
        if has_raw(la - 1, lo) && (la > 0) == (la >= 0) {
            tla = la - 1;
            i = 0;
        } else {
            i = RP - 1;
        }
    }
    let mut j = ((lon - f64::from(lo)) * RP as f64).round() as usize;
    let mut tlo = lo;
    if j == RP {
        if has_raw(tla, lo + 1) {
            tlo = lo + 1;
            j = 0;
        } else {
            j = RP - 1;
        }
    }
    let (pl, po) = pixel_place(tla, tlo, i, j);
    Some((height(pl, po), mask(pl, po)))
}

/// Every glacier rasterized on its own, in file and record order.
fn rasters() -> &'static Vec<(String, GlacierRaster)> {
    static R: OnceLock<Vec<(String, GlacierRaster)>> = OnceLock::new();
    R.get_or_init(|| {
        let g = grid();
        dir()
            .pairs
            .iter()
            .flat_map(|(s, d)| water_tiler::glaciers::read_region(s, d).unwrap())
            .map(|gl| (gl.id.clone(), rasterize(&gl, &g).unwrap()))
            .collect()
    })
}

/// The glacier and its thickness in steps at level 0 sample `(r, c)`: the
/// first raster in order that has the sample inside.
fn glacier_at(r: u32, c: u32) -> Option<(&'static str, u16)> {
    rasters().iter().find_map(|(id, g)| {
        if r < g.row || r >= g.row + g.rows || c < g.col || c >= g.col + g.cols {
            return None;
        }
        let k = ((r - g.row) * g.cols + (c - g.col)) as usize;
        g.mask[k].then(|| {
            let steps = (f64::from(g.thickness[k]) / 0.1).round().max(1.0) as u16;
            (id.as_str(), steps)
        })
    })
}

fn sheet() -> &'static IceSheet {
    static S: OnceLock<IceSheet> = OnceLock::new();
    S.get_or_init(|| IceSheet::open(&inputs().ice, Sheet::South).unwrap())
}

/// The independent level 0 sample `(r, c)`, with the glacier that gave it.
fn expected(r: u32, c: u32) -> (Stored, Option<&'static str>) {
    let pd = f64::from(ROWS) / 180.0;
    let lat = 90.0 - (f64::from(r) + 0.5) / pd;
    let lon = -180.0 + (f64::from(c) + 0.5) / pd;
    if let Some(v) = ice_value(sheet(), lat.to_radians(), lon.to_radians()) {
        return (v, None);
    }
    match glo30(r, c) {
        None | Some((_, 1)) => (Stored::OCEAN, None),
        Some((h, m @ (2 | 3))) => (
            Stored {
                class: m,
                fraction: 255,
                surface: ((f64::from(h) + GEOID_M) * 1000.0).round() as i32,
                depth: 0,
            },
            None,
        ),
        Some((h, _)) => match glacier_at(r, c) {
            Some((id, steps)) => (
                Stored {
                    class: class::LAND_ICE,
                    fraction: 255,
                    surface: ((f64::from(h) + GEOID_M) * 1000.0).round() as i32,
                    depth: steps,
                },
                Some(id),
            ),
            None => (Stored::default(), None),
        },
    }
}

/// The level 0 tiles any glacier window or raw tile reaches.
fn tiles_of_interest() -> BTreeSet<(u32, u32)> {
    let g = grid();
    let n = g.tile_size();
    let pd = f64::from(ROWS) / 180.0;
    let mut out = BTreeSet::new();
    for (_, r) in rasters() {
        if r.rows == 0 {
            continue;
        }
        for row in r.row / n..=(r.row + r.rows - 1) / n {
            for col in r.col / n..=(r.col + r.cols - 1) / n {
                out.insert((row, col));
            }
        }
    }
    for lat in -90..90 {
        for lon in -180..180 {
            if has_raw(lat, lon) {
                let r0 = ((90.0 - f64::from(lat + 1)) * pd) as u32 / n;
                let r1 = (((90.0 - f64::from(lat)) * pd) as u32 - 1) / n;
                let c0 = ((f64::from(lon) + 180.0) * pd) as u32 / n;
                let c1 = (((f64::from(lon) + 181.0) * pd) as u32 - 1) / n;
                for row in r0..=r1 {
                    for col in c0..=c1 {
                        out.insert((row, col));
                    }
                }
            }
        }
    }
    out
}

#[test]
fn every_sample_against_an_independent_computation() {
    let (out, written) = built();
    let g = grid();
    let n = g.tile_size();
    let states: std::collections::BTreeMap<(u32, u32), TileState> =
        written.iter().flat_map(|w| w.states.clone()).collect();
    assert_eq!(states.len(), (g.tile_rows(0) * g.tile_cols(0)) as usize);
    let mut seen: std::collections::BTreeMap<&str, usize> = Default::default();
    // The samples of G2 on each side of the border between the bands.
    let border = g.tile_rows(0) / 2 * n;
    let (mut north_of, mut south_of) = (0, 0);
    for &(row, col) in &tiles_of_interest() {
        let state = states[&(row, col)];
        let tile = match uniform_sample(state) {
            Some(_) => None,
            None => {
                assert_eq!(state, TileState::Stored, "tile {row} {col}");
                Some(read_fine(out, FineKey { level: 0, row, col }).unwrap())
            }
        };
        for i in 0..n {
            for j in 0..n {
                let (r, c) = (row * n + i, col * n + j);
                let (want, id) = expected(r, c);
                let got = match &tile {
                    Some(t) => t.get((i * n + j) as usize),
                    None => uniform_sample(state).unwrap(),
                };
                assert_eq!(got, want, "tile {row} {col} sample {i} {j}");
                if let Some(id) = id {
                    *seen.entry(id).or_default() += 1;
                    if id == "G2" && r == border - 1 {
                        north_of += 1;
                    }
                    if id == "G2" && r == border {
                        south_of += 1;
                    }
                }
            }
        }
    }
    // Every case is present: G4 only where G3 is not, G5 not on its lake
    // or sea, G6 nowhere (the ice sheet wins), G7 nowhere (no raw tile).
    for id in ["G1", "G2", "G3", "G4", "G5"] {
        assert!(seen.get(id).copied().unwrap_or(0) > 100, "{id}: {seen:?}");
    }
    assert!(!seen.contains_key("G6") && !seen.contains_key("G7"));
    assert!(north_of > 10 && south_of > 10, "{north_of} {south_of}");
    // G3 wins where they overlap: a sample inside both.
    let pd = f64::from(ROWS) / 180.0;
    let (r, c) = (((90.0 + 0.6) * pd) as u32, ((180.0 + 7.4) * pd) as u32);
    assert_eq!(expected(r, c).1, Some("G3"));
    // G6's place is the sheet's ice.
    let (r, c) = (((90.0 + 88.7) * pd) as u32, ((180.0 + 25.5) * pd) as u32);
    let (v, id) = expected(r, c);
    assert_eq!((v.class, id), (class::LAND_ICE, None));
    assert!(v.depth > 15_000, "{v:?}");
    // The lake and the sea inside G5 stay.
    let (r, c) = (((90.0 - 1.0) * pd) as u32, ((180.0 + 8.875) * pd) as u32);
    assert_eq!(expected(r, c).0.class, class::LAKE);
    let (r, c) = (((90.0 - 1.0) * pd) as u32, ((180.0 + 9.4) * pd) as u32);
    assert_eq!(expected(r, c).0, Stored::OCEAN);
}

#[test]
fn same_bytes_on_one_thread_and_on_a_second_run_and_setting_errors() {
    let (four, w4) = built();
    let one = tmp("gc-one");
    let w1 = cut(&one, 1);
    assert_eq!(&w1, w4);
    for band in 0..2 {
        let f = |d: &Path| fs::read(d.join("fine-bands").join(format!("{band}.entries"))).unwrap();
        assert_eq!(f(&one), f(four));
    }
    for e in w4.iter().flat_map(|w| &w.entries) {
        let key = FineKey::from_id(e.id).unwrap();
        let path = water_tiler::land_water::fine_tile_path(four, key);
        assert_eq!(
            fs::read(&path).unwrap(),
            fs::read(water_tiler::land_water::fine_tile_path(&one, key)).unwrap()
        );
    }
    // A second run rewrites nothing and gives the same.
    assert_eq!(&cut(&one, 2), w4);
    assert!(w4[0].glaciers.is_some() && w4[0].glaciers == w4[1].glaciers);

    let i = inputs();
    let g = grid();
    let hash = dir().sha256().unwrap();
    let ice = ice_files().hashes().unwrap();
    assert!(band_done_glaciers(&one, 0, None, &ice, Some(hash)).unwrap());
    // Without glaciers, or with other glacier files: an error.
    let e = band_done_glaciers(&one, 0, None, &ice, None).unwrap_err().0;
    assert!(
        e.contains("fresh directory") && e.contains("no glaciers"),
        "{e}"
    );
    let e = cut_band_glaciers(
        &g,
        1,
        &i.raw,
        &i.geoid,
        &one,
        None,
        None,
        &ice_files(),
        None,
        2,
    )
    .unwrap_err()
    .0;
    assert!(e.contains("fresh directory"), "{e}");
    let other = tmp("gc-glaciers-other");
    for (s, d) in &dir().pairs {
        fs::copy(s, other.join(s.file_name().unwrap())).unwrap();
        fs::copy(d, other.join(d.file_name().unwrap())).unwrap();
    }
    let other_dir = GlacierDir::open(&other).unwrap();
    // The same names and bytes: the same setting.
    assert_eq!(other_dir.sha256().unwrap(), hash);
    let dbf = &other_dir.pairs[1].1;
    let mut b = fs::read(dbf).unwrap();
    let last = b.len() - 2;
    b[last] = if b[last] == b'1' { b'2' } else { b'1' };
    fs::write(dbf, &b).unwrap();
    let e = cut_band_glaciers(
        &g,
        0,
        &i.raw,
        &i.geoid,
        &one,
        None,
        None,
        &ice_files(),
        Some(&other_dir),
        2,
    )
    .unwrap_err()
    .0;
    assert!(e.contains("fresh directory"), "{e}");
    // A file renamed is another setting too.
    let renamed = tmp("gc-glaciers-renamed");
    for (k, (s, d)) in dir().pairs.iter().enumerate() {
        fs::copy(s, renamed.join(format!("region{k}.shp"))).unwrap();
        fs::copy(d, renamed.join(format!("region{k}.dbf"))).unwrap();
    }
    assert_ne!(GlacierDir::open(&renamed).unwrap().sha256().unwrap(), hash);
    // A .shp without its .dbf, and a directory without pairs.
    fs::remove_file(renamed.join("region0.dbf")).unwrap();
    assert!(GlacierDir::open(&renamed).is_err());
    assert!(GlacierDir::open(&tmp("gc-empty")).is_err());

    // The finish takes and checks the setting.
    let e = finish_glaciers(&one, &g, &ice_files(), None, 2)
        .unwrap_err()
        .0;
    assert!(e.contains("glacier setting"), "{e}");
    finish_glaciers(&one, &g, &ice_files(), Some(&dir()), 2).unwrap();
}
