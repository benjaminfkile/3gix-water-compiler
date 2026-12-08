//! A synthetic world with an ice sheet over the south pole (W3a2 brief
//! item 5), shared by the tiler's tests (`tests/ice_cut.rs`) and the
//! module's (`water-module/tests/ice_cut.rs`).
//!
//! On the fine grid of 15360 rows (one band, level 0 tiles of 11.25
//! degrees, level 4 samples of 0.1875 degrees): raw GLO-30 tiles of 8 by 8
//! pixels with south edges -90 to -69 and west edges 0 to 44 degrees, land
//! with a lake under the ice (84 S 20 E) and a lake off it (70 S 30 E);
//! ocean wherever no raw tile is. A BedMachine file of the south layout
//! with cells 20 km wide: grounded ice within 1300 km of the pole east of
//! the central meridian (`x >= 0`) with bare land beyond, and west of it
//! grounded ice to 1270 km, floating ice to 1340 km, and ocean beyond; a
//! bare rock island 30 km across at 85 S 28.125 E.

#![allow(dead_code)]

use std::fs;
use std::path::{Path, PathBuf};

use ndarray::Array2;
use tiff::encoder::{colortype, TiffEncoder};
use tiff::tags::Tag;
use water_tiler::ice_sheet::{project, IceSheet, Sheet};
use water_tiler::land_water::{fine_grid, ice_stored, tile_name};
use water_tiler::pyramid::write_tile;
use water_tiles::coarse::{Tile, GEOID};
use water_tiles::fine::{class, Stored};
use water_tiles::{Grid, TileKey};

/// Rows of the fine grid.
pub const ROWS: u32 = 15_360;
/// Raw pixels per raw tile side.
pub const RR: usize = 8;
pub const RC: usize = 8;
/// The geoid height everywhere, meters.
pub const GEOID_M: f64 = -12.5;
/// Cells of the ice sheet grid per side, and their width in meters.
pub const CELLS: usize = 141;
pub const STEP: i32 = 20_000;
/// The rise of the ice top per meter toward the pole: with [`STEP`], the
/// data's step in surface is `SLOPE * STEP` meters.
pub const SLOPE: f64 = 0.001;

pub fn grid() -> Grid {
    fine_grid(ROWS, 2 * ROWS).unwrap()
}

pub fn tmp(name: &str) -> PathBuf {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    dir
}

pub fn has_raw(lat: i32, lon: i32) -> bool {
    (-90..=-69).contains(&lat) && (0..=44).contains(&lon)
}

/// The synthetic water body mask at a pixel's place (degrees).
fn mask(lat: f64, lon: f64) -> u8 {
    if ((lat + 84.0).abs() < 0.5 && (lon - 20.0).abs() < 2.0)
        || ((lat + 70.0).abs() < 0.5 && (lon - 30.0).abs() < 2.0)
    {
        2
    } else {
        0
    }
}

fn height(lat: f64, lon: f64) -> f32 {
    match mask(lat, lon) {
        2 if lat < -80.0 => 2500.5,
        2 => 100.5,
        _ => 1000.0,
    }
}

fn pixel_place(lat: i32, lon: i32, i: usize, j: usize) -> (f64, f64) {
    (
        f64::from(lat + 1) - i as f64 / RR as f64,
        f64::from(lon) + j as f64 / RC as f64,
    )
}

pub fn write_raw(dir: &Path) {
    for lat in -90..=-69 {
        for lon in 0..=44 {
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
pub fn write_geoid(dir: &Path) {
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

/// The island's center on the grid, meters.
fn island() -> (f64, f64) {
    project(
        &Sheet::South.projection(),
        (-85.0f64).to_radians(),
        28.125f64.to_radians(),
    )
}

/// The cell center of row `i`, column `j`, meters.
fn cell(i: usize, j: usize) -> (f64, f64) {
    let h = f64::from(STEP) * (CELLS as f64 - 1.0) / 2.0;
    (
        -h + j as f64 * f64::from(STEP),
        h - i as f64 * f64::from(STEP),
    )
}

fn ice_mask(i: usize, j: usize) -> i8 {
    let (x, y) = cell(i, j);
    let rho = (x * x + y * y).sqrt();
    let (ix, iy) = island();
    if ((x - ix) * (x - ix) + (y - iy) * (y - iy)).sqrt() < 15_000.0 {
        return 1;
    }
    match (x >= 0.0, rho) {
        (true, r) if r < 1_300_000.0 => 2,
        (true, _) => 1,
        (false, r) if r < 1_270_000.0 => 2,
        (false, r) if r < 1_340_000.0 => 3,
        _ => 0,
    }
}

/// Writes the synthetic BedMachine file of the south layout at `path`.
pub fn write_ice(path: &Path) {
    let _ = fs::remove_file(path);
    let f = hdf5::File::create(path).unwrap();
    let h = STEP * (CELLS as i32 - 1) / 2;
    let xs: Vec<i32> = (0..CELLS as i32).map(|j| -h + j * STEP).collect();
    let ys: Vec<i32> = (0..CELLS as i32).map(|i| h - i * STEP).collect();
    f.new_dataset_builder().with_data(&xs).create("x").unwrap();
    f.new_dataset_builder().with_data(&ys).create("y").unwrap();
    let m = Array2::from_shape_fn((CELLS, CELLS), |(i, j)| ice_mask(i, j));
    f.new_dataset_builder()
        .with_data(&m)
        .create("mask")
        .unwrap();
    let put = |name: &str, v: &dyn Fn(usize, usize) -> f32| {
        let a = Array2::from_shape_fn((CELLS, CELLS), |(i, j)| v(i, j));
        f.new_dataset_builder().with_data(&a).create(name).unwrap();
    };
    let rho = |i: usize, j: usize| {
        let (x, y) = cell(i, j);
        (x * x + y * y).sqrt()
    };
    put("surface", &|i, j| match ice_mask(i, j) {
        3 => 60.0,
        2 => (3000.0 - SLOPE * rho(i, j)) as f32,
        _ => 0.0,
    });
    put("thickness", &|i, j| match ice_mask(i, j) {
        3 => 500.0,
        2 => (2500.0 - 1.5 * SLOPE * rho(i, j)) as f32,
        _ => 0.0,
    });
    put("bed", &|_, _| -100.0);
    put("geoid", &|_, j| -20.0 + 0.01 * j as f32);
    put("firn", &|_, _| 8.0);
}

/// The independent level 0 sample by GLO-30 alone at row `r`, column `c`:
/// the nearest raw pixel.
pub fn glo30(r: u32, c: u32) -> Stored {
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
        if has_raw(la - 1, lo) {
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
        2 => Stored {
            class: 2,
            fraction: 255,
            surface: ((f64::from(height(pl, po)) + GEOID_M) * 1000.0).round() as i32,
            depth: 0,
        },
        _ => Stored::default(),
    }
}

/// The independent ice value at `lat`, `lon` (radians): the reader's
/// sample, class, fraction 255, top in millimeters, thickness in steps of
/// 0.1 m, at least 1.
pub fn ice_value(ice: &IceSheet, lat: f64, lon: f64) -> Option<Stored> {
    let s = ice.sample(lat, lon)?;
    if s.class == class::NONE {
        return None;
    }
    let v = Stored {
        class: s.class,
        fraction: 255,
        surface: (s.top * 1000.0).round() as i32,
        depth: ((s.thickness / 0.1).round() as u16).max(1),
    };
    assert_eq!(ice_stored(s), Some(v));
    Some(v)
}
