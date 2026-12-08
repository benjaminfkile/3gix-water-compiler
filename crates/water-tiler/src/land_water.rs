//! Cutting the fine tiles ([`water_tiles::fine`]) from the raw Copernicus
//! GLO-30 tiles: where water is on land and how high it stands (W2a brief
//! item 4).
//!
//! The raw set is the terrain compiler's (its `terrain-tiler` `glo30`
//! module and `scripts/glo30.sh`): one degree tiles of `f32` heights
//! (GeoTIFF, pixel is point, the north row at the tile's north edge, 3600
//! rows and a width that shrinks toward the poles), each with a water body
//! mask (`_WBM`, 0 land, 1 ocean, 2 lake, 3 river), flat in one directory
//! as `{name}_DEM.tif` and `{name}_WBM.tif`. Tiles exist only where there
//! is land. It is cut band by band: [`cut_band`] cuts the level 0 tiles of
//! one band of four degrees of latitude (one row of level 4 tiles), and
//! [`finish`] builds levels 1 to 10, the state map
//! ([`water_tiles::state`]), and the fine entries once every band is done.
//! One download of a band serves both tilers
//! (`scripts/land-water.sh --keep-raw`).
//!
//! Every function takes the fine grid it cuts: [`GRID`], or a smaller grid
//! of the same layout for tests ([`fine_grid`]: tiles of 960 samples,
//! `rows / 180` samples per degree, bands of `180 / bands` degrees).
//!
//! # Values
//!
//! A level 0 sample takes the water body mask value of its nearest raw
//! pixel (the terrain compiler's nearest pixel rule, across tile edges
//! where the neighbor tile is in the band, clamped to the tile's edge
//! otherwise): 0 land (class 0, fraction 0), 1 ocean, 2 lake, 3 river,
//! anything else land. Where no raw tile covers it, the sample is ocean
//! (class 1, fraction 255). For lake and river samples, surface is the
//! elevation of that same nearest raw pixel (water bodies are flattened in
//! GLO-30, so no interpolation) plus the geoid height at the sample
//! ([`water_tiles::sample::bilinear`] of coarse kind 1 at its base level,
//! read from a cut of it), in millimeters, rounded half away from zero.
//! Depth is 0 (not known) unless the band is cut with lake depth
//! ([`crate::lake_depth`]): then a lake or river sample takes the depth of
//! the GLOBathy raster pixel the pixel rule picks, from the lake with the
//! lowest id that has a value there, and keeps 0 where none has one.
//! Ocean and dry samples are never given a depth.
//!
//! Levels 1 to 10 follow [`water_tiles::fine`] (coarser levels). A tile of
//! levels 0 to 3 is written only when it is neither all dry nor all ocean
//! (W2a2 brief item 3); levels 4 and up are written whole. A level 0 tile
//! no raw tile reaches is all ocean and is not computed.
//!
//! # Resuming and determinism
//!
//! Every tile is a pure function of the raw data and the geoid tiles. A
//! band writes its level 0 tiles, then `fine-bands/{band}.entries` (its
//! manifest entries, the state of each of its level 0 tiles, and, when
//! cut with lake depth, the SHA-256 of the lake depth index), and that file
//! marks it done. Running a done band again with the same setting rewrites
//! nothing; with a different one (with depth or without, or another index)
//! it is an error that says to cut into a fresh directory. A tile file that already
//! holds the right bytes is not written again. Threads only compute tiles
//! side by side; results are gathered in a fixed order.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::fs;
use std::io::BufReader;
use std::path::{Path, PathBuf};

use gx_core::manifest::Entry;
use gx_core::sha256::{sha256, to_hex, DIGEST_LEN};
use tiff::decoder::{Decoder, DecodingResult};
use tiff::tags::Tag;
use water_tiles::coarse::{Tile, GEOID};
use water_tiles::fine::{
    class, coarsen_samples, coarsen_tile, uniform_sample, FineKey, FineTile, Stored, FINE_LEVELS,
    FINE_TILE_SAMPLES, FINE_TILE_SIZE,
};
use water_tiles::state::{StateMap, TileState, STATE_ID};
use water_tiles::{Grid, TileKey};

use crate::lake_depth::LakeDepth;
use crate::pyramid::{read_tile, write_atomic, PyramidError, TILES_DIR};
use crate::source::Region;

/// The grid this module cuts by default: the fine grid.
pub const GRID: Grid = Grid::FINE;

/// Bands of [`GRID`]: rows of level 4 tiles, four degrees each, from the
/// north.
pub const BANDS: u32 = 45;

/// The state map's file under the output directory.
pub const STATE_FILE: &str = "tiles/fine/state.3gwm";

/// Every fine tile's manifest entry, written by [`finish`] and read by
/// [`crate::pyramid::finish`] into the directory's one manifest.
pub const FINE_ENTRIES_FILE: &str = "fine.entries";

/// A fine grid of `rows` by `cols` samples of the same layout as [`GRID`],
/// or `None` unless it is one: tiles of 960 samples, `cols = 2 rows`, a
/// whole number of level 4 tile rows whose count divides 180 (bands of
/// whole degrees), and levels up to 4 at least.
pub fn fine_grid(rows: u32, cols: u32) -> Option<Grid> {
    let g = Grid::with_tile_size(rows, cols, FINE_TILE_SIZE)?;
    let ok = g.top_level() >= FINE_LEVELS
        && rows.is_multiple_of(FINE_TILE_SIZE << FINE_LEVELS)
        && 180 % bands(&g) == 0;
    ok.then_some(g)
}

/// Bands of `grid`: rows of level 4 tiles, from the north.
pub fn bands(grid: &Grid) -> u32 {
    grid.tile_rows(FINE_LEVELS)
}

/// Degrees of latitude in one band of `grid` (and of longitude in one level
/// 4 tile).
pub fn band_degrees(grid: &Grid) -> i32 {
    (180 / bands(grid)) as i32
}

/// Level 0 samples per degree on `grid`.
fn per_degree(grid: &Grid) -> f64 {
    f64::from(grid.rows()) / 180.0
}

/// Why a band or the finish failed.
#[derive(Debug)]
pub struct LandWaterError(pub String);

impl fmt::Display for LandWaterError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for LandWaterError {}

fn err(e: impl fmt::Display) -> LandWaterError {
    LandWaterError(e.to_string())
}

impl From<PyramidError> for LandWaterError {
    fn from(e: PyramidError) -> Self {
        err(e)
    }
}

/// The base name of the GLO-30 tile whose south edge is latitude `lat` and
/// west edge longitude `lon` (degrees), for example
/// `Copernicus_DSM_COG_10_N46_00_E007_00`.
pub fn tile_name(lat: i32, lon: i32) -> String {
    format!(
        "Copernicus_DSM_COG_10_{}{:02}_00_{}{:03}_00",
        if lat < 0 { 'S' } else { 'N' },
        lat.unsigned_abs(),
        if lon < 0 { 'W' } else { 'E' },
        lon.unsigned_abs()
    )
}

/// The south edges (degrees) of the GLO-30 tile rows of band `band` of
/// `grid`, north first.
pub fn band_latitudes(grid: &Grid, band: u32) -> Vec<i32> {
    let d = band_degrees(grid);
    let north = 90 - d * band as i32;
    (1..=d).map(|k| north - k).collect()
}

/// The path of a fine tile's file under `out`:
/// `tiles/fine/{level}/{row}/{col}.3gwf`.
pub fn fine_tile_path(out: &Path, key: FineKey) -> PathBuf {
    out.join(TILES_DIR)
        .join("fine")
        .join(key.level.to_string())
        .join(key.row.to_string())
        .join(format!("{}.3gwf", key.col))
}

/// One GLO-30 tile with its water body mask.
struct SourceTile {
    north: f64,
    west: f64,
    width: usize,
    height: usize,
    dem: Vec<f32>,
    wbm: Vec<u8>,
}

fn read_tiff(path: &Path) -> Result<(usize, usize, [f64; 2], DecodingResult), LandWaterError> {
    let f = fs::File::open(path).map_err(|e| err(format!("{}: {e}", path.display())))?;
    let mut d =
        Decoder::new(BufReader::new(f)).map_err(|e| err(format!("{}: {e}", path.display())))?;
    let (w, h) = d.dimensions().map_err(err)?;
    let tie = d
        .get_tag_f64_vec(Tag::ModelTiepointTag)
        .map_err(|e| err(format!("{}: tiepoint: {e}", path.display())))?;
    if tie.len() < 6 || tie[0] != 0.0 || tie[1] != 0.0 {
        return Err(err(format!(
            "{}: unexpected tiepoint {tie:?}",
            path.display()
        )));
    }
    let image = d
        .read_image()
        .map_err(|e| err(format!("{}: {e}", path.display())))?;
    Ok((w as usize, h as usize, [tie[3], tie[4]], image))
}

impl SourceTile {
    fn load(dir: &Path, lat: i32, lon: i32) -> Result<Option<SourceTile>, LandWaterError> {
        let name = tile_name(lat, lon);
        let dem_path = dir.join(format!("{name}_DEM.tif"));
        if !dem_path.exists() {
            return Ok(None);
        }
        let (w, h, [west, north], dem) = read_tiff(&dem_path)?;
        let DecodingResult::F32(dem) = dem else {
            return Err(err(format!("{}: not f32", dem_path.display())));
        };
        // Some files store the corner a rounding step off a whole degree.
        let (lon_w, lat_n) = (f64::from(lon), f64::from(lat + 1));
        if (west - lon_w).abs() > 1e-6 || (north - lat_n).abs() > 1e-6 {
            return Err(err(format!(
                "{}: tiepoint {west}, {north} is not the tile's corner",
                dem_path.display()
            )));
        }
        let wbm_path = dir.join(format!("{name}_WBM.tif"));
        let (ww, wh, _, wbm) = read_tiff(&wbm_path)?;
        let DecodingResult::U8(wbm) = wbm else {
            return Err(err(format!("{}: not u8", wbm_path.display())));
        };
        if (ww, wh) != (w, h) || dem.len() != w * h || wbm.len() != w * h {
            return Err(err(format!("{name}: DEM and WBM shapes differ")));
        }
        Ok(Some(SourceTile {
            north: lat_n,
            west: lon_w,
            width: w,
            height: h,
            dem,
            wbm,
        }))
    }
}

/// The GLO-30 tiles of one band, by `(south edge, west edge)` degrees.
#[derive(Default)]
struct Sources {
    tiles: BTreeMap<(i32, i32), SourceTile>,
    /// Window tiles that have no raw file (all ocean).
    missing: BTreeSet<(i32, i32)>,
}

impl Sources {
    /// Keeps exactly the band's tiles from longitude `west` to `east`
    /// (degrees, both included, wrapped), loading those not yet held from
    /// `raw`.
    fn load_window(
        &mut self,
        raw: &Path,
        lats: &[i32],
        west: i32,
        east: i32,
        threads: usize,
    ) -> Result<(), LandWaterError> {
        let wrap = |lon: i32| (lon + 180).rem_euclid(360) - 180;
        let lons: BTreeSet<i32> = (west..=east).map(wrap).collect();
        self.tiles.retain(|k, _| lons.contains(&k.1));
        self.missing.retain(|k| lons.contains(&k.1));
        let names: Vec<(i32, i32)> = lats
            .iter()
            .flat_map(|&lat| lons.iter().map(move |&lon| (lat, lon)))
            .filter(|k| !self.tiles.contains_key(k) && !self.missing.contains(k))
            .collect();
        let loaded = parallel(&names, threads, |&(lat, lon)| {
            SourceTile::load(raw, lat, lon)
        });
        for (&key, t) in names.iter().zip(loaded) {
            match t? {
                Some(t) => {
                    self.tiles.insert(key, t);
                }
                None => {
                    self.missing.insert(key);
                }
            }
        }
        Ok(())
    }

    fn get(&self, lat: i32, lon: i32) -> Option<&SourceTile> {
        let lon = (lon + 180).rem_euclid(360) - 180;
        self.tiles.get(&(lat, lon))
    }

    /// The tile and row holding pixel row `row` (may be `height`, the first
    /// row of the tile to the south) of tile `(lat, lon)`, clamped to the
    /// tile when the southern one is not loaded.
    fn row(&self, lat: i32, lon: i32, t: &SourceTile, row: usize) -> (i32, usize) {
        if row < t.height {
            return (lat, row);
        }
        match self.get(lat - 1, lon) {
            Some(_) => (lat - 1, row - t.height),
            None => (lat, t.height - 1),
        }
    }

    /// The height and mask value of the pixel at `col` (may be `width`, the
    /// first column of the tile to the east) of row `row` of tile `(lat,
    /// lon)`; clamped when the eastern tile is not loaded.
    fn pixel(&self, lat: i32, lon: i32, row: usize, col: usize) -> (f32, u8) {
        let t = self.get(lat, lon).expect("a loaded tile");
        if col < t.width {
            let i = row * t.width + col;
            return (t.dem[i], t.wbm[i]);
        }
        match self.get(lat, lon + 1) {
            Some(e) => {
                let i = row * e.width + (col - t.width);
                (e.dem[i], e.wbm[i])
            }
            None => {
                let i = row * t.width + t.width - 1;
                (t.dem[i], t.wbm[i])
            }
        }
    }

    /// The height and mask value of the raw pixel nearest `lat`, `lon`
    /// (degrees), or `None` when no raw tile covers it.
    fn nearest(&self, lat: f64, lon: f64) -> Option<(f32, u8)> {
        let (la, lo) = (lat.floor() as i32, lon.floor() as i32);
        let t = self.get(la, lo)?;
        let y = (t.north - lat) * t.height as f64;
        let x = (lon - t.west) * t.width as f64;
        let (nr, nc) = (y.round() as usize, x.round() as usize);
        let (nla, nrow) = self.row(la, lo, t, nr);
        let near = self.get(nla, lo).expect("a loaded tile");
        let nx = if nla == la {
            nc
        } else {
            ((lon - near.west) * near.width as f64).round() as usize
        };
        Some(self.pixel(nla, lo, nrow, nx))
    }
}

/// The geoid tiles a band reads, from a cut of coarse kind 1.
pub struct Geoid {
    grid: Grid,
    level: u8,
    tiles: BTreeMap<u64, Tile>,
}

impl Geoid {
    /// Loads the base level geoid tiles of `dir` (a cut of coarse kind 1 on
    /// [`Grid::WATER`]) that cover latitudes `lat_min` to `lat_max`
    /// (degrees), every column.
    pub fn load(dir: &Path, lat_min: f64, lat_max: f64) -> Result<Geoid, LandWaterError> {
        let grid = Grid::WATER;
        let level = grid.base_level(GEOID.base_level);
        let d = core::f64::consts::PI / 180.0;
        let ids = grid.tiles_for_region(
            GEOID.id,
            level,
            lat_min * d,
            lat_max * d,
            -core::f64::consts::PI,
            core::f64::consts::PI * 3.0,
        );
        let mut tiles = BTreeMap::new();
        for id in ids {
            let (t, _) = read_tile(dir, TileKey::from_id(id))?;
            tiles.insert(id, t);
        }
        Ok(Geoid { grid, level, tiles })
    }

    /// No geoid tiles: for a band without raw tiles, which reads none.
    pub fn empty() -> Geoid {
        let grid = Grid::WATER;
        Geoid {
            grid,
            level: grid.base_level(GEOID.base_level),
            tiles: BTreeMap::new(),
        }
    }

    /// The geoid height above the ellipsoid at `lat`, `lon` (degrees),
    /// meters.
    pub fn height(&self, lat: f64, lon: f64) -> f64 {
        water_tiles::bilinear(
            &self.grid,
            &GEOID,
            self.level,
            lat.to_radians(),
            lon.to_radians(),
            0,
            &self.tiles,
        )
        .expect("the band's geoid tiles are loaded")
    }
}

/// The level 0 sample for a raw pixel (or none) at `lat`, `lon` (degrees).
fn level0_sample(pixel: Option<(f32, u8)>, geoid: &Geoid, lat: f64, lon: f64) -> Stored {
    match pixel {
        None => Stored::OCEAN,
        Some((_, 1)) => Stored::OCEAN,
        Some((h, m @ (2 | 3))) => {
            let mm = ((f64::from(h) + geoid.height(lat, lon)) * 1000.0).round();
            Stored {
                class: m,
                fraction: 255,
                surface: mm.clamp(f64::from(i32::MIN), f64::from(i32::MAX)) as i32,
                depth: 0,
            }
        }
        Some(_) => Stored::default(),
    }
}

/// Whether a raw tile holds some sample center of level 0 tile `(row,
/// col)`: when none does, every sample is ocean.
fn reached(sources: &Sources, grid: &Grid, row: u32, col: u32) -> bool {
    let (n, pd) = (f64::from(grid.tile_size()), per_degree(grid));
    let north = 90.0 - (f64::from(row) * n + 0.5) / pd;
    let south = 90.0 - (f64::from(row) * n + n - 0.5) / pd;
    let west = -180.0 + (f64::from(col) * n + 0.5) / pd;
    let east = -180.0 + (f64::from(col) * n + n - 0.5) / pd;
    (south.floor() as i32..=north.floor() as i32).any(|la| {
        (west.floor() as i32..=east.floor() as i32).any(|lo| sources.get(la, lo).is_some())
    })
}

/// The lake depth of a block of a band: the index and the lakes whose
/// rasters may reach the block.
struct BlockDepth<'a> {
    depth: &'a LakeDepth,
    lakes: Vec<usize>,
}

/// The latitudes and longitudes (degrees) of the first and last sample
/// centers of level 0 tile `(row, col)` of `grid`: `(south, north, west,
/// east)`.
fn tile_box(grid: &Grid, row: u32, col: u32) -> (f64, f64, f64, f64) {
    let (n, pd) = (f64::from(grid.tile_size()), per_degree(grid));
    (
        90.0 - (f64::from(row) * n + n - 0.5) / pd,
        90.0 - (f64::from(row) * n + 0.5) / pd,
        -180.0 + (f64::from(col) * n + 0.5) / pd,
        -180.0 + (f64::from(col) * n + n - 0.5) / pd,
    )
}

/// Level 0 tile `(row, col)` of `grid` (module documentation, values).
fn level0_tile(
    sources: &Sources,
    geoid: &Geoid,
    depth: Option<&BlockDepth>,
    grid: &Grid,
    row: u32,
    col: u32,
) -> Result<FineTile, LandWaterError> {
    let key = FineKey { level: 0, row, col };
    if !reached(sources, grid, row, col) {
        return Ok(FineTile::filled(key, Stored::OCEAN));
    }
    let (n, pd) = (grid.tile_size(), per_degree(grid));
    let lat = |i: usize| 90.0 - (f64::from(row * n) + i as f64 + 0.5) / pd;
    let lon = |j: usize| -180.0 + (f64::from(col * n) + j as f64 + 0.5) / pd;
    let mut samples = Vec::with_capacity(FINE_TILE_SAMPLES);
    for i in 0..n as usize {
        let la = lat(i);
        for j in 0..n as usize {
            let lo = lon(j);
            samples.push(level0_sample(sources.nearest(la, lo), geoid, la, lo));
        }
    }
    if let Some(b) = depth {
        let (s, no, w, e) = tile_box(grid, row, col);
        let lakes = b.depth.candidates(Some(&b.lakes), s, no, w, e);
        b.depth
            .fill(&mut samples, n as usize, lat, lon, &lakes)
            .map_err(err)?;
    }
    Ok(FineTile::from_samples(key, &samples))
}

/// The state of level 0 tile `(row, col)` of `grid`, writing the tile when
/// it is stored (W2a2 brief item 3).
fn cut_level0(
    sources: &Sources,
    geoid: &Geoid,
    depth: Option<&BlockDepth>,
    grid: &Grid,
    out: &Path,
    row: u32,
    col: u32,
) -> Result<(TileState, Option<Entry>), LandWaterError> {
    if !reached(sources, grid, row, col) {
        return Ok((TileState::Ocean, None));
    }
    let t = level0_tile(sources, geoid, depth, grid, row, col)?;
    match t.state() {
        TileState::Stored => Ok((TileState::Stored, Some(write_fine(out, &t)?))),
        s => Ok((s, None)),
    }
}

/// Encodes and writes one fine tile unless its file already holds these
/// bytes. Returns its manifest entry.
pub fn write_fine(out: &Path, tile: &FineTile) -> Result<Entry, LandWaterError> {
    let bytes = tile.encode();
    let hash = sha256(&bytes);
    let path = fine_tile_path(out, tile.key);
    let same = fs::read(&path).map(|e| sha256(&e) == hash).unwrap_or(false);
    if !same {
        write_atomic(&path, &bytes)?;
    }
    Ok(Entry {
        id: tile.id(),
        sha256: hash,
        length: bytes.len() as u64,
    })
}

/// Reads and decodes the fine tile `key` under `out`.
pub fn read_fine(out: &Path, key: FineKey) -> Result<FineTile, LandWaterError> {
    let path = fine_tile_path(out, key);
    let bytes = fs::read(&path).map_err(|e| err(format!("{}: {e}", path.display())))?;
    FineTile::decode_id(key.id(), &bytes).map_err(|e| err(format!("{}: {e}", path.display())))
}

/// What a band wrote: manifest entries and the state of each level 0 tile
/// it cut.
#[derive(Clone, Debug, Default, PartialEq)]
pub struct Written {
    /// Manifest entries of every tile written, in the order written.
    pub entries: Vec<Entry>,
    /// The state of each level 0 tile cut, `((row, col), state)`, row by
    /// row.
    pub states: Vec<((u32, u32), TileState)>,
    /// The SHA-256 of the lake depth index the band was cut with, `None`
    /// when it was cut without lake depth.
    pub depth: Option<[u8; DIGEST_LEN]>,
}

impl Written {
    /// Level 0 tiles stored.
    pub fn stored(&self) -> usize {
        self.states
            .iter()
            .filter(|(_, s)| *s == TileState::Stored)
            .count()
    }

    fn encode(&self) -> String {
        let mut s = String::new();
        if let Some(h) = &self.depth {
            s.push_str(&format!("depth {}\n", to_hex(h)));
        }
        for &((r, c), st) in &self.states {
            s.push_str(&format!("state {r} {c} {}\n", st.code()));
        }
        for e in &self.entries {
            s.push_str(&format!(
                "tile {} {} {}\n",
                e.id,
                to_hex(&e.sha256),
                e.length
            ));
        }
        s
    }

    fn decode(text: &str) -> Result<Written, LandWaterError> {
        let mut w = Written::default();
        for line in text.lines() {
            let f: Vec<&str> = line.split(' ').collect();
            let num = |i: usize| -> Result<u64, LandWaterError> {
                f.get(i)
                    .and_then(|v| v.parse().ok())
                    .ok_or_else(|| err(format!("bad line {line:?}")))
            };
            match f[0] {
                "state" => {
                    let st = TileState::from_code(num(3)? as u8)
                        .ok_or_else(|| err(format!("bad line {line:?}")))?;
                    w.states.push(((num(1)? as u32, num(2)? as u32), st));
                }
                "depth" => {
                    w.depth = Some(parse_hex(f.get(1).copied(), line)?);
                }
                "tile" => {
                    let sha = parse_hex(f.get(2).copied(), line)?;
                    w.entries.push(Entry {
                        id: num(1)?,
                        sha256: sha,
                        length: num(3)?,
                    });
                }
                _ => return Err(err(format!("bad line {line:?}"))),
            }
        }
        Ok(w)
    }
}

/// A SHA-256 in hex from a line of an entries file.
fn parse_hex(hex: Option<&str>, line: &str) -> Result<[u8; DIGEST_LEN], LandWaterError> {
    let hex = hex.ok_or_else(|| err(format!("bad line {line:?}")))?;
    if hex.len() != 2 * DIGEST_LEN || !hex.is_ascii() {
        return Err(err(format!("bad line {line:?}")));
    }
    let mut sha = [0u8; DIGEST_LEN];
    for (k, b) in sha.iter_mut().enumerate() {
        *b = u8::from_str_radix(&hex[2 * k..2 * k + 2], 16).map_err(err)?;
    }
    Ok(sha)
}

/// Reads a file of manifest entries in the format of
/// [`FINE_ENTRIES_FILE`] (`tile {id} {sha256 hex} {length}` lines).
pub fn read_entries(path: &Path) -> Result<Vec<Entry>, LandWaterError> {
    let text = fs::read_to_string(path).map_err(|e| err(format!("{}: {e}", path.display())))?;
    Ok(Written::decode(&text)?.entries)
}

fn band_file(out: &Path, band: u32) -> PathBuf {
    out.join("fine-bands").join(format!("{band}.entries"))
}

/// Writes band `band`'s entries file from `w`, which marks it done.
pub fn write_band(out: &Path, band: u32, w: &Written) -> Result<(), LandWaterError> {
    write_atomic(&band_file(out, band), w.encode().as_bytes())?;
    Ok(())
}

/// Whether band `band` is done in `out`.
pub fn band_done(out: &Path, band: u32) -> bool {
    band_file(out, band).exists()
}

/// Whether band `band` is done in `out`, and an error when it was cut with
/// a different lake depth setting than `depth` (the SHA-256 of the index,
/// or `None` for none): a band cut one way is never silently kept when the
/// other is asked for.
pub fn band_done_with(
    out: &Path,
    band: u32,
    depth: Option<[u8; DIGEST_LEN]>,
) -> Result<bool, LandWaterError> {
    let path = band_file(out, band);
    if !path.exists() {
        return Ok(false);
    }
    let text = fs::read_to_string(&path).map_err(|e| err(format!("{}: {e}", path.display())))?;
    let done = Written::decode(&text)?.depth;
    if done != depth {
        let name = |d: Option<[u8; DIGEST_LEN]>| match d {
            Some(h) => format!("with the lake depth index {}", to_hex(&h)),
            None => "without lake depth".to_string(),
        };
        return Err(err(format!(
            "band {band} in {} was cut {}, this run is {}: cut into a fresh directory",
            out.display(),
            name(done),
            name(depth)
        )));
    }
    Ok(true)
}

/// Cuts the level 0 tiles of band `band` of `grid` (0 northernmost,
/// [`bands`] in all) into `out` from the raw GLO-30 tiles in `raw` and the
/// geoid cut in `geoid_dir`, on `threads` threads (module documentation).
/// Writes only the tiles that are neither all dry nor all ocean. With
/// `region`, only the level 0 tiles touching it are cut and the band is not
/// marked done. With `depth`, lake and river samples take their depth from
/// GLOBathy ([`crate::lake_depth`]). A band already done with the other
/// lake depth setting is an error ([`band_done_with`]). Returns what it
/// wrote.
#[allow(clippy::too_many_arguments)]
pub fn cut_band(
    grid: &Grid,
    band: u32,
    raw: &Path,
    geoid_dir: &Path,
    out: &Path,
    region: Option<&Region>,
    depth: Option<&LakeDepth>,
    threads: usize,
) -> Result<Written, LandWaterError> {
    let nb = bands(grid);
    if band >= nb {
        return Err(err(format!("band {band}: there are {nb}")));
    }
    let depth_hash = depth.map(LakeDepth::sha256);
    band_done_with(out, band, depth_hash)?;
    let lats = band_latitudes(grid, band);
    let deg = band_degrees(grid);
    let north = f64::from(lats[0] + 1);
    // A band without raw tiles is all ocean and reads no geoid.
    let any_raw = lats.iter().any(|&lat| {
        (-180..180).any(|lon| {
            raw.join(format!("{}_DEM.tif", tile_name(lat, lon)))
                .exists()
        })
    });
    let geoid = if any_raw {
        Geoid::load(geoid_dir, north - f64::from(deg), north)?
    } else {
        Geoid::empty()
    };
    let mut sources = Sources::default();
    let mut written = Written {
        depth: depth_hash,
        ..Written::default()
    };
    let per = 1u32 << FINE_LEVELS;
    let south = north - f64::from(deg);
    let band_lakes = depth.map(|d| d.candidates(None, south, north, -180.0, 180.0));
    for block in 0..grid.tile_cols(FINE_LEVELS) {
        if let Some(r) = region {
            if !r.touches(grid, FINE_LEVELS, band, block) {
                continue;
            }
        }
        let west = -180 + deg * block as i32;
        // Only this block's raw tiles and the column east of it (the
        // nearest pixel may lie one past a tile's east edge) are in memory.
        if any_raw {
            sources.load_window(raw, &lats, west, west + deg, threads)?;
        }
        let keys: Vec<(u32, u32)> = (0..per)
            .flat_map(|i| (0..per).map(move |j| (band * per + i, block * per + j)))
            .filter(|&(row, col)| region.is_none_or(|r| r.touches(grid, 0, row, col)))
            .collect();
        let block_depth = depth.map(|d| BlockDepth {
            depth: d,
            lakes: d.candidates(
                band_lakes.as_deref(),
                south,
                north,
                f64::from(west),
                f64::from(west + deg),
            ),
        });
        let cut = parallel(&keys, threads, |&(row, col)| {
            cut_level0(&sources, &geoid, block_depth.as_ref(), grid, out, row, col)
        });
        for (&k, c) in keys.iter().zip(cut) {
            let (state, entry) = c?;
            if let Some(e) = entry {
                written.entries.push(e);
            }
            written.states.push((k, state));
        }
    }
    // Row by row, as the state map is.
    written.states.sort_by_key(|&(k, _)| k);
    if region.is_none() {
        write_band(out, band, &written)?;
    }
    Ok(written)
}

/// Runs `f` over `items` on `threads` threads, results in item order.
fn parallel<T: Sync, R: Send>(items: &[T], threads: usize, f: impl Fn(&T) -> R + Sync) -> Vec<R> {
    let threads = threads.clamp(1, items.len().max(1));
    let per = items.len().div_ceil(threads);
    std::thread::scope(|s| {
        let handles: Vec<_> = items
            .chunks(per.max(1))
            .map(|chunk| {
                let f = &f;
                s.spawn(move || chunk.iter().map(f).collect::<Vec<R>>())
            })
            .collect();
        handles
            .into_iter()
            .flat_map(|h| h.join().expect("a worker thread does not panic"))
            .collect()
    })
}

/// What [`finish`] produced for the fine tiles.
#[derive(Clone, Debug)]
pub struct Finished {
    /// Fine tiles in all levels, and the state map.
    pub tiles: u64,
    /// Bytes of all fine tiles and the state map.
    pub bytes: u64,
    /// Level 0 tiles all dry, all ocean, stored, and coarse.
    pub level0: [u64; 4],
    /// Bytes of the state map.
    pub state_bytes: u64,
}

/// Fine tile `key` of a pyramid with the state map `map` under `out`: its
/// uniform value when the map says it is all dry or all ocean, else read.
fn load_fine(out: &Path, map: &StateMap, key: FineKey) -> Result<FineTile, LandWaterError> {
    match uniform_sample(map.state_of(key)) {
        Some(s) => Ok(FineTile::filled(key, s)),
        None => read_fine(out, key),
    }
}

/// Builds and writes tile `key` of levels 1 to 4 from its four children.
fn build_from_children(out: &Path, map: &StateMap, key: FineKey) -> Result<Entry, LandWaterError> {
    let kids: Vec<FineKey> = (0..4)
        .map(|k| FineKey {
            level: key.level - 1,
            row: 2 * key.row + k / 2,
            col: 2 * key.col + k % 2,
        })
        .collect();
    let states: Vec<TileState> = kids.iter().map(|&k| map.state_of(k)).collect();
    let tile = match uniform_sample(TileState::parent(&states)) {
        // Four uniform children that agree: the coarser tile is uniform.
        Some(s) => FineTile::filled(key, coarsen_samples([s; 4])),
        None => {
            let c = kids
                .iter()
                .map(|&k| load_fine(out, map, k))
                .collect::<Result<Vec<_>, _>>()?;
            coarsen_tile(key, [&c[0], &c[1], &c[2], &c[3]])
        }
    };
    write_fine(out, &tile)
}

/// Once every band of `grid` is done: builds levels 1 to 3 for the stored
/// tiles (reading uniform children from their state), levels 4 to 10 whole
/// (wrapping past 180 degrees and clamping past the south pole as
/// [`water_tiles::grid`] says), writes the state map ([`STATE_FILE`]) and
/// [`FINE_ENTRIES_FILE`], on `threads` threads. [`crate::pyramid::finish`]
/// then writes the directory's manifest and summary over these and any
/// coarse kinds.
pub fn finish(out: &Path, grid: &Grid, threads: usize) -> Result<Finished, LandWaterError> {
    let (rows0, cols0) = (grid.tile_rows(0), grid.tile_cols(0));
    let mut level0: Vec<Option<TileState>> = vec![None; rows0 as usize * cols0 as usize];
    let mut all: Vec<Entry> = Vec::new();
    for band in 0..bands(grid) {
        let text = fs::read_to_string(band_file(out, band))
            .map_err(|e| err(format!("band {band} is not done: {e}")))?;
        let w = Written::decode(&text)?;
        all.extend(w.entries);
        for ((r, c), s) in w.states {
            if r >= rows0 || c >= cols0 {
                return Err(err(format!("band {band}: tile {r} {c} is off the grid")));
            }
            level0[r as usize * cols0 as usize + c as usize] = Some(s);
        }
    }
    let level0 = level0
        .into_iter()
        .enumerate()
        .map(|(i, s)| {
            s.ok_or_else(|| {
                let (r, c) = (i / cols0 as usize, i % cols0 as usize);
                err(format!("no band gave the state of level 0 tile {r} {c}"))
            })
        })
        .collect::<Result<Vec<_>, _>>()?;
    let map = StateMap::new(rows0, cols0, level0)
        .ok_or_else(|| err("the bands do not give a fine grid's level 0"))?;
    // Building levels 1 to 3 over coarse tiles is the ice sheet cut's
    // business (W3a2): until then a coarse level 0 tile is an error.
    if map.level0().contains(&TileState::Coarse) {
        return Err(err(
            "a band gave a coarse level 0 tile: building levels 1 to 3 over coarse tiles is not built yet",
        ));
    }

    // Levels 1 to 4: tile by tile from four whole children.
    for level in 1..=FINE_LEVELS {
        let keys: Vec<FineKey> = (0..grid.tile_rows(level))
            .flat_map(|row| (0..grid.tile_cols(level)).map(move |col| FineKey { level, row, col }))
            .filter(|&k| map.state_of(k) == TileState::Stored)
            .collect();
        for e in parallel(&keys, threads, |&k| build_from_children(out, &map, k)) {
            all.push(e?);
        }
    }

    let n = grid.tile_size();
    for level in (FINE_LEVELS + 1)..=grid.top_level() {
        let below = level - 1;
        let mut cache: BTreeMap<(u32, u32), FineTile> = BTreeMap::new();
        for row in 0..grid.tile_rows(level) {
            let src_rows: BTreeSet<u32> = (row * n..(row + 1) * n)
                .flat_map(|r| {
                    [
                        grid.finer_row(level, r, 0) / n,
                        grid.finer_row(level, r, 1) / n,
                    ]
                })
                .collect();
            cache.retain(|k, _| src_rows.contains(&k.0));
            for &sr in &src_rows {
                let cols: Vec<u32> = (0..grid.tile_cols(below))
                    .filter(|&sc| !cache.contains_key(&(sr, sc)))
                    .collect();
                let loaded = parallel(&cols, threads, |&sc| {
                    read_fine(
                        out,
                        FineKey {
                            level: below,
                            row: sr,
                            col: sc,
                        },
                    )
                });
                for (&sc, t) in cols.iter().zip(loaded) {
                    cache.insert((sr, sc), t?);
                }
            }
            let cols: Vec<u32> = (0..grid.tile_cols(level)).collect();
            let made = parallel(&cols, threads, |&col| {
                let mut s = Vec::with_capacity(FINE_TILE_SAMPLES);
                for i in 0..n {
                    let r = row * n + i;
                    let src_r = [grid.finer_row(level, r, 0), grid.finer_row(level, r, 1)];
                    for j in 0..n {
                        let c = col * n + j;
                        let src_c = [grid.finer_col(level, c, 0), grid.finer_col(level, c, 1)];
                        let mut v = [Stored::default(); 4];
                        for (k, value) in v.iter_mut().enumerate() {
                            let (sr, sc) = (src_r[k / 2], src_c[k % 2]);
                            let t = &cache[&(sr / n, sc / n)];
                            *value = t.get(((sr % n) * n + sc % n) as usize);
                        }
                        s.push(coarsen_samples(v));
                    }
                }
                write_fine(
                    out,
                    &FineTile::from_samples(FineKey { level, row, col }, &s),
                )
            });
            for e in made {
                all.push(e?);
            }
        }
    }
    // The state map is written for the module to compile in (the water
    // module's `data/fine-state.3gwm`), not listed: it is no source tile.
    let state_bytes = write_state(out, &map)?.length;
    write_entries(out, &all)?;
    Ok(Finished {
        tiles: all.len() as u64,
        bytes: all.iter().map(|e| e.length).sum(),
        level0: map.level0_counts(),
        state_bytes,
    })
}

/// Writes the state map `map` as [`STATE_FILE`] (unless the file already
/// holds these bytes) and returns its hash and length under id
/// [`STATE_ID`]. The map is not a source tile: [`finish`] leaves it out of
/// the entries, so it is neither in the manifest nor uploaded.
pub fn write_state(out: &Path, map: &StateMap) -> Result<Entry, LandWaterError> {
    let bytes = map.encode();
    let hash = sha256(&bytes);
    let path = out.join(STATE_FILE);
    if fs::read(&path).map(|e| sha256(&e) != hash).unwrap_or(true) {
        write_atomic(&path, &bytes)?;
    }
    Ok(Entry {
        id: STATE_ID,
        sha256: hash,
        length: bytes.len() as u64,
    })
}

/// Reads and decodes the state map under `out`.
pub fn read_state(out: &Path) -> Result<StateMap, LandWaterError> {
    let path = out.join(STATE_FILE);
    let bytes = fs::read(&path).map_err(|e| err(format!("{}: {e}", path.display())))?;
    StateMap::decode(&bytes).map_err(|e| err(format!("{}: {e}", path.display())))
}

/// The file of fine source tile `id` under `out`, or `None` for any other
/// id (the state map's included: it is not a source tile).
pub fn fine_source_path(out: &Path, id: u64) -> Option<PathBuf> {
    if id == STATE_ID {
        return None;
    }
    FineKey::from_id(id).map(|k| fine_tile_path(out, k))
}

/// Writes [`FINE_ENTRIES_FILE`], sorted by id.
pub fn write_entries(out: &Path, entries: &[Entry]) -> Result<(), LandWaterError> {
    let mut sorted = entries.to_vec();
    sorted.sort_by_key(|e| e.id);
    let w = Written {
        entries: sorted,
        ..Written::default()
    };
    write_atomic(&out.join(FINE_ENTRIES_FILE), w.encode().as_bytes())?;
    Ok(())
}

/// Whether `id` is a fine tile id.
pub fn is_fine(id: u64) -> bool {
    FineKey::from_id(id).is_some()
}

/// The class names, by class number, for printing.
pub fn class_name(c: u8) -> &'static str {
    match c {
        class::NONE => "none",
        class::OCEAN => "ocean",
        class::LAKE => "lake",
        class::RIVER => "river",
        class::STREAM => "stream",
        class::LAND_ICE => "land ice",
        class::FLOATING_ICE => "floating ice",
        _ => "unknown",
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names_and_bands() {
        assert_eq!(tile_name(46, 7), "Copernicus_DSM_COG_10_N46_00_E007_00");
        assert_eq!(tile_name(-1, -180), "Copernicus_DSM_COG_10_S01_00_W180_00");
        assert_eq!(band_latitudes(&GRID, 0), [89, 88, 87, 86]);
        assert_eq!(band_latitudes(&GRID, 44), [-87, -88, -89, -90]);
        assert_eq!(bands(&GRID), BANDS);
        assert_eq!(fine_grid(691_200, 1_382_400), Some(GRID));
        let small = fine_grid(46_080, 92_160).unwrap();
        assert_eq!((bands(&small), band_degrees(&small)), (3, 60));
        assert_eq!(band_latitudes(&small, 2).len(), 60);
        assert!(fine_grid(7_680, 15_360).is_none());
        assert!(fine_grid(46_080 / 2, 46_080).is_none());
    }
}
