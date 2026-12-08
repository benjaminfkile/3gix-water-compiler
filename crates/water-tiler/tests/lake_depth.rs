//! Lake depth from GLOBathy (W2b brief item 4) on synthetic rasters written
//! by the test in the GLOBathy layout (one band of `f32`, LZW, one or more rows per
//! strip, pixel scale 1/3600 degree, the tiepoint at pixel (0, 0)): the
//! index, the pixel rule at the edges and across the 180 degree line, a
//! small grid band whose every sample's depth is compared with an
//! independent computation, thread independence, and the error on cutting
//! a done band with the other setting.

use std::fs;
use std::path::{Path, PathBuf};

use tiff::encoder::{colortype, Compression, TiffEncoder};
use tiff::tags::Tag;
use water_tiler::lake_depth::{build_index, IndexEntry, LakeDepth, NODATA};
use water_tiler::land_water::{
    band_done, band_done_with, cut_band, fine_grid, fine_tile_path, read_fine, tile_name,
};
use water_tiler::pyramid::write_tile;
use water_tiles::coarse::{Tile, GEOID};
use water_tiles::fine::{class, FineKey, Stored, FINE_TILE_SAMPLES};
use water_tiles::state::TileState;
use water_tiles::{Grid, TileKey};

fn tmp(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

/// Writes a raster in the GLOBathy layout with pixel scale `scale`.
fn write_raster(path: &Path, west: f64, north: f64, w: u32, h: u32, v: &[f32], scale: f64) {
    fs::create_dir_all(path.parent().unwrap()).unwrap();
    let f = fs::File::create(path).unwrap();
    let mut enc = TiffEncoder::new(f)
        .unwrap()
        .with_compression(Compression::Lzw);
    let mut img = enc.new_image::<colortype::Gray32Float>(w, h).unwrap();
    // Real files have one row a strip (the largest lakes) or several: the
    // rasters of these tests cover both.
    img.rows_per_strip(1 + (w + h) % 4).unwrap();
    img.encoder()
        .write_tag(Tag::ModelPixelScaleTag, &[scale, scale, 0.0][..])
        .unwrap();
    img.encoder()
        .write_tag(
            Tag::ModelTiepointTag,
            &[0.0, 0.0, 0.0, west, north, 0.0][..],
        )
        .unwrap();
    img.write_data(v).unwrap();
}

const SCALE: f64 = 1.0 / 3600.0;

#[test]
fn index_sorted_deterministic_and_checked() {
    let dir = tmp("ld-index");
    let lakes = [
        ("b1/1_100/42_bathymetry.tif", 42u64, 10.5, 45.25, 3u32, 2u32),
        ("b1/1_100/7_bathymetry.tif", 7, -179.995, -10.0, 5, 4),
        (
            "b2/101_200/150_bathymetry.tif",
            150,
            0.1,
            0.30000000000000004,
            2,
            6,
        ),
    ];
    for (p, _, w, n, cols, rows) in lakes {
        let v = vec![1.5f32; (cols * rows) as usize];
        write_raster(&dir.join(p), w, n, cols, rows, &v, SCALE);
    }
    fs::write(dir.join("b1/readme.txt"), "not a raster").unwrap();
    let out = dir.join("index-a.txt");
    assert_eq!(build_index(&dir, &out).unwrap(), 3);
    let text = fs::read_to_string(&out).unwrap();
    let got: Vec<IndexEntry> = text
        .lines()
        .map(|l| IndexEntry::parse(l).unwrap())
        .collect();
    let ids: Vec<u64> = got.iter().map(|e| e.id).collect();
    assert_eq!(ids, [7, 42, 150]);
    for e in &got {
        let (p, _, w, n, cols, rows) = lakes.iter().find(|l| l.1 == e.id).unwrap();
        assert_eq!(
            (e.path.as_str(), e.west, e.north, e.width, e.height),
            (*p, *w, *n, *cols, *rows)
        );
    }
    let out_b = dir.join("index-b.txt");
    build_index(&dir, &out_b).unwrap();
    assert_eq!(fs::read(&out).unwrap(), fs::read(&out_b).unwrap());

    // A wrong pixel scale fails the run, is named, and writes no index.
    let bad = "b2/101_200/160_bathymetry.tif";
    write_raster(&dir.join(bad), 1.0, 1.0, 2, 2, &[1.0; 4], 1.0 / 1200.0);
    let out_c = dir.join("index-c.txt");
    let errors = build_index(&dir, &out_c).unwrap_err();
    assert_eq!(errors.len(), 1, "{errors:?}");
    assert!(errors[0].contains("160_bathymetry.tif"), "{errors:?}");
    assert!(!out_c.exists());
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn pixel_rule_at_the_edges_and_across_180() {
    let e = IndexEntry {
        id: 1,
        west: 10.0,
        north: 50.0,
        width: 4,
        height: 3,
        path: String::new(),
    };
    let p = |k: f64| k / 3600.0;
    // Sample centers exactly on pixel edges pick the pixel east and south.
    assert_eq!(e.pixel(50.0, 10.0), Some((0, 0)));
    assert_eq!(e.pixel(50.0 - p(1.0), 10.0 + p(1.0)), Some((1, 1)));
    // The last pixel at both ends, and one pixel outside.
    assert_eq!(e.pixel(50.0 - p(2.0), 10.0 + p(3.0)), Some((2, 3)));
    assert_eq!(e.pixel(50.0 - p(3.0), 10.0), None);
    assert_eq!(e.pixel(50.0, 10.0 + p(4.0)), None);
    assert_eq!(e.pixel(50.0 + p(1.0), 10.0), None);
    assert_eq!(e.pixel(50.0, 10.0 - p(1.0)), None);
    // A quarter pixel inside a pixel stays in it.
    assert_eq!(e.pixel(50.0 - p(0.7), 10.0 + p(3.7)), Some((0, 3)));

    // A raster across the 180 degree line: 72 columns from 179.99.
    let x = IndexEntry {
        id: 2,
        west: 179.99,
        north: 1.0,
        width: 72,
        height: 2,
        path: String::new(),
    };
    let col = |lon: f64| x.pixel(1.0, lon).map(|(_, c)| c);
    assert_eq!(col(179.995), Some(18));
    assert_eq!(col(-179.995), Some(54));
    // Longitudes outside -180 to 180 wrap.
    assert_eq!(col(180.005), Some(54));
    assert_eq!(col(-180.005), Some(18));
    assert_eq!(col(179.995 + 720.0), Some(18));
    assert_eq!(col(-179.98), None);
    // And it is a candidate for a box on either side of the line.
    let dir = tmp("ld-wrap");
    let index = dir.join("index.txt");
    fs::write(&index, format!("{}\n{}\n", e.line(), x.line())).unwrap();
    let d = LakeDepth::load(&index, None).unwrap();
    assert_eq!(d.candidates(None, 0.0, 2.0, -180.0, -179.99), vec![1]);
    assert_eq!(d.candidates(None, 0.0, 2.0, 179.0, 180.0), vec![1]);
    assert_eq!(d.candidates(None, 49.0, 50.0, 9.0, 10.5), vec![0]);
    assert!(d.candidates(None, 0.0, 2.0, 0.0, 1.0).is_empty());
    fs::remove_dir_all(dir).unwrap();
}

// The small grid band: 256 samples per degree, band 0 (30 to 90 degrees).
const ROWS: u32 = 46_080;
const RR: usize = 40;
const RC: usize = 30;
const LATS: std::ops::RangeInclusive<i32> = 44..=45;
const LONS: std::ops::RangeInclusive<i32> = 0..=1;

/// The synthetic mask: lake A (two overlapping rasters) around 45.5 N
/// 0.5 E, lake C (no raster) around 44.6 N 1.5 E, a river along 44.3 N.
fn mask(lat: f64, lon: f64) -> u8 {
    let d = |a: f64, b: f64| (lat - a) * (lat - a) + (lon - b) * (lon - b);
    if d(45.5, 0.5) < 0.3 * 0.3 || d(44.6, 1.5) < 0.2 * 0.2 {
        2
    } else if (lat - 44.3).abs() < 0.05 {
        3
    } else {
        0
    }
}

fn write_raw(dir: &Path) {
    for lat in LATS {
        for lon in LONS {
            let mut dem = Vec::with_capacity(RR * RC);
            let mut wbm = Vec::with_capacity(RR * RC);
            for i in 0..RR {
                for j in 0..RC {
                    let pl = f64::from(lat + 1) - i as f64 / RR as f64;
                    let po = f64::from(lon) + j as f64 / RC as f64;
                    let m = mask(pl, po);
                    dem.push(if m == 0 { 300.0 } else { 100.0 });
                    wbm.push(m);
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

fn write_geoid(dir: &Path) {
    let g = Grid::WATER;
    let level = g.base_level(GEOID.base_level);
    let v = GEOID.channels[0].from_si(10.0);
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

/// A synthetic raster held in memory too, for the independent computation.
struct Raster {
    id: u64,
    west: f64,
    north: f64,
    w: u32,
    h: u32,
    v: Vec<f32>,
}

/// Values with nodata, NaN, zero, and negative pixels among positive ones.
fn raster(id: u64, west: f64, north: f64, w: u32, h: u32) -> Raster {
    let mut v = Vec::with_capacity((w * h) as usize);
    for r in 0..h {
        for c in 0..w {
            let k = r * 7 + c * 3 + id as u32;
            v.push(match k % 23 {
                0 => NODATA,
                1 => -2.5,
                2 => 0.0,
                3 => f32::NAN,
                _ => 0.04 + id as f32 + 0.013 * r as f32 + 0.007 * c as f32,
            });
        }
    }
    Raster {
        id,
        west,
        north,
        w,
        h,
        v,
    }
}

/// The rasters: lakes 9 and 3 overlap over lake A; 12 lies over the river.
/// Lake C has none.
fn rasters() -> Vec<Raster> {
    vec![
        raster(9, 0.30, 45.70, 900, 720),
        raster(3, 0.45, 45.62, 700, 600),
        raster(12, 0.20, 44.34, 1000, 290),
    ]
}

/// The value of raster `r` at `lat`, `lon`: `None` outside it, else the
/// depth steps of its pixel, 0 where it has no value above 0.
fn one(r: &Raster, lat: f64, lon: f64) -> Option<u16> {
    let col = ((lon - r.west) * 3600.0 + 0.25).floor();
    let row = ((r.north - lat) * 3600.0 + 0.25).floor();
    if col < 0.0 || row < 0.0 || col >= f64::from(r.w) || row >= f64::from(r.h) {
        return None;
    }
    let m = r.v[row as usize * r.w as usize + col as usize];
    Some(if m.is_finite() && m != NODATA && m > 0.0 {
        (f64::from(m) / 0.1).round().clamp(1.0, 65535.0) as u16
    } else {
        0
    })
}

/// The independent depth of a lake or river sample at `lat`, `lon`.
fn independent(rs: &[Raster], lat: f64, lon: f64) -> u16 {
    let mut by_id: Vec<&Raster> = rs.iter().collect();
    by_id.sort_by_key(|r| r.id);
    by_id
        .iter()
        .filter_map(|r| one(r, lat, lon))
        .find(|&d| d > 0)
        .unwrap_or(0)
}

#[test]
fn band_with_depth_matches_an_independent_computation() {
    let g = fine_grid(ROWS, 2 * ROWS).unwrap();
    let raw = tmp("ld-raw");
    let geoid = tmp("ld-geoid");
    let bathy = tmp("ld-bathy");
    write_raw(&raw);
    write_geoid(&geoid);
    let rs = rasters();
    for r in &rs {
        let p = bathy.join(format!("b1/1_100/{}_bathymetry.tif", r.id));
        write_raster(&p, r.west, r.north, r.w, r.h, &r.v, SCALE);
    }
    let index = bathy.join("index.txt");
    build_index(&bathy, &index).unwrap();
    let depth = LakeDepth::load(&index, None).unwrap();

    let (a, b, plain) = (tmp("ld-a"), tmp("ld-b"), tmp("ld-plain"));
    let start = std::time::Instant::now();
    let wa = cut_band(&g, 0, &raw, &geoid, &a, None, Some(&depth), 1).unwrap();
    println!(
        "band with depth: {} level 0 tiles, {} written, {:.2} s on one thread",
        wa.states.len(),
        wa.entries.len(),
        start.elapsed().as_secs_f64()
    );
    let wb = cut_band(&g, 0, &raw, &geoid, &b, None, Some(&depth), 4).unwrap();
    assert_eq!(wa, wb);
    let wp = cut_band(&g, 0, &raw, &geoid, &plain, None, None, 2).unwrap();
    assert_eq!(wa.states, wp.states);
    assert_eq!(wa.depth, Some(depth.sha256()));
    assert_eq!(wp.depth, None);

    let pd = f64::from(ROWS) / 180.0;
    let n = g.tile_size();
    let (mut overlap, mut empty, mut no_raster, mut river, mut known) = (0, 0, 0, 0, 0);
    for &((row, col), s) in &wa.states {
        if s != TileState::Stored {
            continue;
        }
        let key = FineKey { level: 0, row, col };
        assert_eq!(
            fs::read(fine_tile_path(&a, key)).unwrap(),
            fs::read(fine_tile_path(&b, key)).unwrap()
        );
        let t = read_fine(&a, key).unwrap();
        let p = read_fine(&plain, key).unwrap();
        assert_ne!(t, p, "a cut with depth writes different tiles");
        for i in 0..FINE_TILE_SAMPLES {
            let (got, base) = (t.get(i), p.get(i));
            // Everything but depth is the cut without it.
            assert_eq!(
                Stored { depth: 0, ..got },
                base,
                "{key} {i}: only depth changes"
            );
            let r = row * n + i as u32 / n;
            let c = col * n + i as u32 % n;
            let lat = 90.0 - (f64::from(r) + 0.5) / pd;
            let lon = -180.0 + (f64::from(c) + 0.5) / pd;
            let want = if got.class == class::LAKE || got.class == class::RIVER {
                independent(&rs, lat, lon)
            } else {
                0
            };
            assert_eq!(got.depth, want, "{key} {i} at {lat} {lon}");
            if want > 0 {
                known += 1;
                if got.class == class::RIVER {
                    river += 1;
                }
            }
            if got.class == class::LAKE {
                let by = |id: u64| one(rs.iter().find(|r| r.id == id).unwrap(), lat, lon);
                let (d3, d9) = (by(3).unwrap_or(0), by(9).unwrap_or(0));
                if d3 > 0 && d9 > 0 && d3 != d9 {
                    // Lowest id wins in the overlap.
                    assert_eq!(got.depth, d3);
                    overlap += 1;
                }
                if (lat - 44.6).powi(2) + (lon - 1.5).powi(2) < 0.04 {
                    assert_eq!(got.depth, 0);
                    no_raster += 1;
                }
            }
            if (got.class == class::LAKE || got.class == class::RIVER)
                && want == 0
                && rs.iter().any(|x| one(x, lat, lon).is_some())
            {
                // Under a raster, but nodata or not above 0: not known.
                empty += 1;
            }
        }
    }
    println!(
        "known {known}, river {river}, overlap {overlap}, empty {empty}, no raster {no_raster}"
    );
    assert!(known > 0 && river > 0 && overlap > 0 && empty > 0 && no_raster > 0);

    // A done band cut again with the other setting is an error.
    assert!(band_done(&a, 0) && band_done(&plain, 0));
    let e = cut_band(&g, 0, &raw, &geoid, &a, None, None, 2).unwrap_err();
    assert!(e.to_string().contains("fresh directory"), "{e}");
    let e = cut_band(&g, 0, &raw, &geoid, &plain, None, Some(&depth), 2).unwrap_err();
    assert!(e.to_string().contains("fresh directory"), "{e}");
    assert!(band_done_with(&a, 0, None).is_err());
    assert!(band_done_with(&a, 0, Some(depth.sha256())).unwrap());
    // The same setting again rewrites nothing and gives the same result.
    assert_eq!(
        cut_band(&g, 0, &raw, &geoid, &a, None, Some(&depth), 3).unwrap(),
        wa
    );
    for d in [raw, geoid, bathy, a, b, plain] {
        fs::remove_dir_all(d).unwrap();
    }
}

/// The cost of reading rows of a large lake: one level 0 tile of the fine
/// grid (900 by 900 raster pixels) wholly inside a raster 20000 pixels
/// wide, every sample a lake.
#[test]
fn one_tile_inside_a_wide_raster() {
    let dir = tmp("ld-wide");
    let (w, h) = (20_000u32, 1_000u32);
    let v: Vec<f32> = (0..w * h).map(|k| 1.0 + (k % 977) as f32 * 0.01).collect();
    // West edge 9 degrees, north edge 46 degrees.
    write_raster(
        &dir.join("b/1_2/1_bathymetry.tif"),
        9.0,
        46.0,
        w,
        h,
        &v,
        SCALE,
    );
    let index = dir.join("index.txt");
    build_index(&dir, &index).unwrap();
    let depth = LakeDepth::load(&index, None).unwrap();
    // Fine grid level 0: 0.9375 arcseconds; tile row 46 * 3840 / 960 ...
    // the tile whose north west sample is just inside the raster.
    let pd = 3840.0;
    let (row, col) = (
        ((90.0 - 46.0) * pd / 960.0) as u32,
        ((180.0 + 12.0) * pd / 960.0) as u32,
    );
    let lat = |i: usize| 90.0 - (f64::from(row * 960) + i as f64 + 0.5) / pd;
    let lon = |j: usize| -180.0 + (f64::from(col * 960) + j as f64 + 0.5) / pd;
    let lake = Stored {
        class: class::LAKE,
        fraction: 255,
        surface: 0,
        depth: 0,
    };
    let mut samples = vec![lake; FINE_TILE_SAMPLES];
    let start = std::time::Instant::now();
    let c = depth.candidates(None, lat(959), lat(0), lon(0), lon(959));
    depth.fill(&mut samples, 960, lat, lon, &c).unwrap();
    println!(
        "one level 0 tile inside a raster 20000 pixels wide: {:.3} s",
        start.elapsed().as_secs_f64()
    );
    assert!(samples.iter().all(|s| s.depth > 0));
    fs::remove_dir_all(dir).unwrap();
}
