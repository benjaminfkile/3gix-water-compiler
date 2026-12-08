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
//! # Ice (W3a2 brief)
//!
//! Both commands take the BedMachine files of the two ice sheets
//! ([`IceFiles`], `--ice-south` and `--ice-north`: either, both, or
//! neither; [`crate::ice_sheet`]). A place outside both grids is cut as
//! without them.
//!
//! - Level 0: where [`IceSheet::sample`] gives land ice or floating ice,
//!   the sample is that class, fraction 255, surface the top above the
//!   ellipsoid in millimeters, depth the thickness in steps of 0.1 m
//!   (rounded, at least 1) ([`ice_stored`]). This wins over whatever
//!   GLO-30 says there (a lake on the ice, the sea under a shelf). Where
//!   the sheet has no ice, or outside its grid, the sample is GLO-30's,
//!   lake depth included.
//! - Coarse level 0 tiles: a tile is coarse when GLO-30 makes it uniform
//!   (all dry, all ocean, or no raw tile reaches it) and the sheets have
//!   ice at every level 4 sample center that lies in the tile or within one
//!   level 4 sample of its edges. That second test runs first, before any
//!   level 0 work, and stops at the first center without ice, so the inside
//!   of a sheet costs 62 x 62 sheet samples a tile. A coarse tile is not
//!   computed or stored. A uniform tile that fails it but has ice at some
//!   sample is stored.
//! - Level 4, sample by sample: the mean of level 3 where that level 3
//!   tile is stored, the uniform value where it is all dry or all ocean,
//!   and in a coarse place the sheet's sample at the level 4 sample center
//!   (as at level 0). Those samples are functions of place alone: [`finish`]
//!   computes them from the sheets, level 4 tile by level 4 tile, before
//!   levels 1 to 3 under it, and uses them for both.
//! - Levels 1 to 3: a tile whose four children are coarse is coarse and
//!   not stored. A stored tile with a coarse child takes that quadrant's
//!   samples from level 4 by the rule [`water_tiles::fine::sample`] uses in
//!   a coarse place (sample `(r, c)` of level `k` is level 4's sample
//!   `(r >> (4 - k), c >> (4 - k))`), so a stored tile and the sampler agree.
//! - Levels 5 to 10 as without ice.
//!
//! A band loads only the sheets whose grids its latitudes (and one level 4
//! sample around them) can reach ([`ice_sheet::reach`], computed from each
//! grid's `x` and `y`: the south grid reaches 48.5 S at its corners, the
//! north one lies between 58.5 N and 84.2 N); [`finish`] loads every sheet
//! named.
//!
//! # Glaciers (W3b2 brief item 2)
//!
//! `land-water-band --glaciers DIR` ([`cut_band_glaciers`]) takes the
//! region pairs of the Randolph Glacier Inventory 7.0 in `DIR`
//! ([`GlacierDir`]: every `*.shp` with the `.dbf` of the same name).
//!
//! - Before the band's tiles are cut, every pair is read and every glacier
//!   whose bounding box reaches the band's latitudes (and the box, with
//!   `--box`) is rasterized once, whole, by [`crate::glaciers::rasterize`],
//!   in parallel; the results are kept in a fixed order, by region file
//!   name, then record. Glaciers that do not reach the band are dropped as
//!   their region is read. Of each raster only the rows in the band are
//!   kept, as the thickness in steps of 0.1 m (`u16`, rounded, at least 1
//!   inside, 0 outside: [`DepthRaster`]). A glacier across two bands is
//!   rasterized whole in each, so both have the same values and agree
//!   along the border.
//! - A level 0 sample is land ice (class 5, fraction 255) when GLO-30's
//!   mask says land there (a lake, a river, or the sea inside an outline
//!   stays what GLO-30 says: the outlines are from about 2000 and the mask
//!   is newer, and where no raw tile is the sample stays ocean), it is
//!   inside a glacier's raster, and the ice sheets give no ice there (they
//!   win, as over GLO-30). Where rasters overlap the first in the fixed
//!   order wins. Surface: the GLO-30 height of the sample's pixel plus the
//!   geoid, in millimeters, exactly as a lake's. Depth: the raster's
//!   thickness in steps.
//! - A tile that was uniform and now holds glacier samples is stored. The
//!   coarse test is unchanged: a coarse tile is ice sheet everywhere, which
//!   wins over glaciers anyway.
//!
//! # Memory
//!
//! Glaciers: every glacier of a band is kept at 2 bytes a sample of its
//! window's rows in the band, and while one is rasterized it takes 13
//! bytes a sample of its whole window on the thread that computes it
//! ([`crate::glaciers`], memory). A sample is 28.96 m tall and `28.96 cos
//! (latitude)` m wide, so 1,000 km2 of glacier at 78 degrees is 5.7 million
//! samples inside, 11 MB kept, more by how poorly the outlines fill their
//! boxes. Computed, not measured on the real files: a band of four degrees
//! holding 100,000 km2 of glacier at 78 degrees (more than the inventory
//! puts in any band: its largest regions, Arctic Canada North and the
//! Antarctic periphery, hold about 105,000 and 133,000 km2 spread over
//! several bands) whose windows are twice the glaciers' area would keep
//! about 2.3 GB, and rasterizing one ice cap of 8,000 km2 at 80 degrees
//! takes about 1 GB while it runs, once per thread working on one.
//!
//! A sheet in memory is 9 bytes a cell ([`crate::ice_sheet`]): about 1.6 GB
//! for the south and 1.7 GB for the north. So the peak of a band that
//! reaches a sheet is that sheet's arrays plus what the band takes without
//! ice (one block of raw tiles and the tiles in flight), and the peak of
//! [`finish`] with both sheets is about 3.3 GB plus what it takes without
//! ice (per thread, one level 4 block: the coarse samples and five tiles of
//! about 11 MB each). Hashing a file reads it in blocks of 4 MB. These are
//! computed from the array sizes; on the 15360 row test grid with a
//! synthetic sheet of 141 x 141 cells, a band peaked at 235 MB resident
//! (4.6 s on 4 threads) and the finish at 100 MB (0.4 s).
//!
//! # Resuming and determinism
//!
//! Every tile is a pure function of the raw data, the geoid tiles, the
//! ice sheet files, and the glacier files. A band writes its level 0 tiles, then
//! `fine-bands/{band}.entries` (its manifest entries, the state of each of
//! its level 0 tiles, when cut with lake depth the SHA-256 of the lake
//! depth index, the SHA-256 of each ice sheet file named, whether or
//! not the band loaded it, and when cut with glaciers one SHA-256 over the
//! glacier files' names and bytes ([`GlacierDir::sha256`])), and that file
//! marks it done. Running a done
//! band again with the same setting rewrites nothing; with a different one
//! (with depth or without, another index, other ice sheet files, other
//! glacier files or none) it is an error that says to cut into a fresh
//! directory, and [`finish_ice`] with ice sheet files other than the
//! bands' is an error, as is [`finish_glaciers`] with another glacier
//! setting. A tile file that already
//! holds the right bytes is not written again. Threads only compute tiles
//! side by side; results are gathered in a fixed order.

use std::collections::{BTreeMap, BTreeSet};
use std::fmt;
use std::fs;
use std::io::BufReader;
use std::path::{Path, PathBuf};

use gx_core::manifest::Entry;
use gx_core::sha256::{sha256, to_hex, Sha256, DIGEST_LEN};
use tiff::decoder::{Decoder, DecodingResult};
use tiff::tags::Tag;
use water_tiles::coarse::{Tile, GEOID};
use water_tiles::fine::{
    class, coarsen_samples, coarsen_tile, uniform_sample, FineKey, FineTile, Stored, DEPTH_STEP,
    FINE_LEVELS, FINE_TILE_SAMPLES, FINE_TILE_SIZE,
};
use water_tiles::state::{StateMap, TileState, STATE_ID};
use water_tiles::{Grid, TileKey};

use crate::glaciers::{rasterize, DepthRaster, GlacierDir};
use crate::ice_sheet::{self, IceSample, IceSheet, Sheet};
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

/// The BedMachine files a cut is run with (`--ice-south`, `--ice-north`):
/// either, both, or neither ([`crate::ice_sheet`]).
#[derive(Clone, Debug, Default)]
pub struct IceFiles {
    /// The file of the south sheet ([`Sheet::South`]).
    pub south: Option<PathBuf>,
    /// The file of the north sheet ([`Sheet::North`]).
    pub north: Option<PathBuf>,
}

/// The SHA-256 of each ice sheet file a cut was run with, `None` for a
/// sheet it was run without.
#[derive(Copy, Clone, Debug, Default, PartialEq, Eq)]
pub struct IceHashes {
    /// The south sheet's file.
    pub south: Option<[u8; DIGEST_LEN]>,
    /// The north sheet's file.
    pub north: Option<[u8; DIGEST_LEN]>,
}

/// The SHA-256 of the file at `path`, read in blocks.
fn file_sha256(path: &Path) -> Result<[u8; DIGEST_LEN], LandWaterError> {
    use std::io::Read;
    let mut f = fs::File::open(path).map_err(|e| err(format!("{}: {e}", path.display())))?;
    let mut h = Sha256::new();
    let mut buf = vec![0u8; 1 << 22];
    loop {
        let n = f
            .read(&mut buf)
            .map_err(|e| err(format!("{}: {e}", path.display())))?;
        if n == 0 {
            return Ok(h.finish());
        }
        h.update(&buf[..n]);
    }
}

impl IceFiles {
    /// No ice sheets.
    pub fn none() -> IceFiles {
        IceFiles::default()
    }

    fn each(&self) -> [(Sheet, Option<&PathBuf>); 2] {
        [
            (Sheet::South, self.south.as_ref()),
            (Sheet::North, self.north.as_ref()),
        ]
    }

    /// The SHA-256 of each file named.
    pub fn hashes(&self) -> Result<IceHashes, LandWaterError> {
        Ok(IceHashes {
            south: self.south.as_deref().map(file_sha256).transpose()?,
            north: self.north.as_deref().map(file_sha256).transpose()?,
        })
    }

    /// Loads the sheets named whose grids reach latitudes `south` to
    /// `north` (degrees; [`ice_sheet::reach`], read from the grid's `x` and
    /// `y` before the rest is loaded), every one named when `within` is
    /// `None`.
    pub fn load(&self, within: Option<(f64, f64)>) -> Result<Ice, LandWaterError> {
        let mut ice = Ice::default();
        for (sheet, path) in self.each() {
            let Some(path) = path else { continue };
            let (lo, hi) = ice_sheet::file_reach(path, sheet).map_err(err)?;
            if within.is_some_and(|(s, n)| hi < s || lo > n) {
                continue;
            }
            ice.sheets.push(IceSheet::open(path, sheet).map_err(err)?);
            ice.reach.push((lo, hi));
        }
        Ok(ice)
    }
}

/// The ice sheets a cut holds in memory.
#[derive(Clone, Debug, Default)]
pub struct Ice {
    sheets: Vec<IceSheet>,
    /// The latitudes (degrees) each sheet's grid reaches.
    reach: Vec<(f64, f64)>,
}

impl Ice {
    /// The sheets held.
    pub fn sheets(&self) -> &[IceSheet] {
        &self.sheets
    }

    /// The sample of the first sheet whose grid holds latitude `lat` and
    /// longitude `lon` (radians), `None` outside every grid.
    pub fn sample(&self, lat: f64, lon: f64) -> Option<IceSample> {
        self.sheets.iter().find_map(|s| s.sample(lat, lon))
    }

    /// Whether some sheet's grid may reach latitudes `south` to `north`
    /// (degrees).
    fn reaches(&self, south: f64, north: f64) -> bool {
        self.reach
            .iter()
            .any(|&(lo, hi)| hi >= south && lo <= north)
    }
}

/// The fine sample an ice sheet sample gives (module documentation, ice),
/// or `None` where it gives no ice.
pub fn ice_stored(s: IceSample) -> Option<Stored> {
    if s.class == class::NONE {
        return None;
    }
    let mm = (s.top * 1000.0).round();
    let steps = (s.thickness / DEPTH_STEP).round();
    Some(Stored {
        class: s.class,
        fraction: 255,
        surface: mm.clamp(f64::from(i32::MIN), f64::from(i32::MAX)) as i32,
        depth: steps.clamp(1.0, f64::from(u16::MAX)) as u16,
    })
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

/// The level 0 sample of glacier ice `steps` thick on a land pixel `h`
/// meters high at `lat`, `lon` (degrees): the surface formed as a lake's.
fn glacier_sample(h: f32, geoid: &Geoid, lat: f64, lon: f64, steps: u16) -> Stored {
    let mm = ((f64::from(h) + geoid.height(lat, lon)) * 1000.0).round();
    Stored {
        class: class::LAND_ICE,
        fraction: 255,
        surface: mm.clamp(f64::from(i32::MIN), f64::from(i32::MAX)) as i32,
        depth: steps.max(1),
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

/// The thickness in steps of the glaciers of `rasters` at each sample of
/// level 0 tile `(row, col)` of `grid`, the first raster in order winning
/// where they overlap, 0 where none is; `None` when no raster reaches the
/// tile.
fn glacier_depths(rasters: &[&DepthRaster], grid: &Grid, row: u32, col: u32) -> Option<Vec<u16>> {
    let n = grid.tile_size();
    let (r0, c0) = (row * n, col * n);
    let mut out: Option<Vec<u16>> = None;
    for g in rasters.iter().filter(|g| g.reaches(r0, r0 + n, c0, c0 + n)) {
        let buf = out.get_or_insert_with(|| vec![0; FINE_TILE_SAMPLES]);
        let (a, b) = (g.row.max(r0), (g.row + g.rows).min(r0 + n));
        let (c, d) = (g.col.max(c0), (g.col + g.cols).min(c0 + n));
        for r in a..b {
            let src = (r - g.row) as usize * g.cols as usize;
            let dst = (r - r0) as usize * n as usize;
            for k in c..d {
                let v = g.depth[src + (k - g.col) as usize];
                let o = &mut buf[dst + (k - c0) as usize];
                if *o == 0 {
                    *o = v;
                }
            }
        }
    }
    out
}

/// Level 0 tile `(row, col)` of `grid` (module documentation, values,
/// glaciers, and ice). `reached`: whether a raw tile reaches it
/// ([`reached`]); `near_ice`: whether a sheet of `ice` may ([`near_ice`]).
#[allow(clippy::too_many_arguments)]
fn level0_tile(
    sources: &Sources,
    geoid: &Geoid,
    depth: Option<&BlockDepth>,
    glaciers: &[&DepthRaster],
    ice: &Ice,
    grid: &Grid,
    row: u32,
    col: u32,
    reached: bool,
    near_ice: bool,
) -> Result<FineTile, LandWaterError> {
    let key = FineKey { level: 0, row, col };
    if !reached && !near_ice {
        return Ok(FineTile::filled(key, Stored::OCEAN));
    }
    let (n, pd) = (grid.tile_size(), per_degree(grid));
    let lat = |i: usize| 90.0 - (f64::from(row * n) + i as f64 + 0.5) / pd;
    let lon = |j: usize| -180.0 + (f64::from(col * n) + j as f64 + 0.5) / pd;
    let mut samples = Vec::with_capacity(FINE_TILE_SAMPLES);
    if reached {
        let ice_of = glacier_depths(glaciers, grid, row, col);
        for i in 0..n as usize {
            let la = lat(i);
            for j in 0..n as usize {
                let lo = lon(j);
                let pixel = sources.nearest(la, lo);
                let g = ice_of.as_ref().map_or(0, |d| d[i * n as usize + j]);
                samples.push(match pixel {
                    // Glacier ice only where GLO-30 says land.
                    Some((h, m)) if g > 0 && !matches!(m, 1..=3) => {
                        glacier_sample(h, geoid, la, lo, g)
                    }
                    _ => level0_sample(pixel, geoid, la, lo),
                });
            }
        }
        if let Some(b) = depth {
            let (s, no, w, e) = tile_box(grid, row, col);
            let lakes = b.depth.candidates(Some(&b.lakes), s, no, w, e);
            b.depth
                .fill(&mut samples, n as usize, lat, lon, &lakes)
                .map_err(err)?;
        }
    } else {
        samples.resize(FINE_TILE_SAMPLES, Stored::OCEAN);
    }
    if near_ice {
        // Ice wins over whatever GLO-30 says there.
        for i in 0..n as usize {
            let la = lat(i).to_radians();
            for j in 0..n as usize {
                if let Some(s) = ice.sample(la, lon(j).to_radians()).and_then(ice_stored) {
                    samples[i * n as usize + j] = s;
                }
            }
        }
    }
    Ok(FineTile::from_samples(key, &samples))
}

/// Whether a sheet of `ice` may reach level 0 tile `(row, col)` of `grid`
/// or the ring of level [`FINE_LEVELS`] samples around it.
fn near_ice(ice: &Ice, grid: &Grid, row: u32, col: u32) -> bool {
    let (s, n, _, _) = tile_box(grid, row, col);
    let ring = f64::from(1u32 << FINE_LEVELS) / per_degree(grid);
    ice.reaches(s - ring, n + ring)
}

/// Whether `ice` has ice at every level [`FINE_LEVELS`] sample center that
/// lies in level 0 tile `(row, col)` of `grid` or within one level
/// [`FINE_LEVELS`] sample of its edges (module documentation, ice; test
/// (b) of W3a2 brief item 2). Stops at the first center without ice.
fn ice_covers(ice: &Ice, grid: &Grid, row: u32, col: u32) -> bool {
    let m = i64::from(grid.tile_size() >> FINE_LEVELS);
    let (r0, c0) = (i64::from(row) * m, i64::from(col) * m);
    (r0 - 1..=r0 + m).all(|r| {
        (c0 - 1..=c0 + m).all(|c| {
            let (rr, cc) = (
                grid.lattice_row(FINE_LEVELS, r),
                grid.lattice_col(FINE_LEVELS, c),
            );
            let (lat, lon) = grid.center(FINE_LEVELS, rr, cc);
            ice.sample(lat, lon).is_some_and(|s| s.class != class::NONE)
        })
    })
}

/// Whether GLO-30 alone makes level 0 tile `(row, col)` of `grid` all dry
/// or all ocean (a raw tile reaches it): no lake or river sample, and not
/// both dry and ocean samples. Stops at the first sample that decides.
fn glo30_uniform(sources: &Sources, grid: &Grid, row: u32, col: u32) -> bool {
    let (n, pd) = (grid.tile_size(), per_degree(grid));
    let mut seen: Option<bool> = None;
    for i in 0..n {
        let la = 90.0 - (f64::from(row * n + i) + 0.5) / pd;
        for j in 0..n {
            let lo = -180.0 + (f64::from(col * n + j) + 0.5) / pd;
            let ocean = match sources.nearest(la, lo) {
                None | Some((_, 1)) => true,
                Some((_, 2 | 3)) => return false,
                Some(_) => false,
            };
            if *seen.get_or_insert(ocean) != ocean {
                return false;
            }
        }
    }
    true
}

/// The state of level 0 tile `(row, col)` of `grid`, writing the tile when
/// it is stored (W2a2 brief item 3, W3a2 brief item 2): coarse when GLO-30
/// makes it uniform and `ice` covers it and the ring around it
/// ([`ice_covers`], tested first, before any level 0 work).
#[allow(clippy::too_many_arguments)]
fn cut_level0(
    sources: &Sources,
    geoid: &Geoid,
    depth: Option<&BlockDepth>,
    glaciers: &[&DepthRaster],
    ice: &Ice,
    grid: &Grid,
    out: &Path,
    row: u32,
    col: u32,
) -> Result<(TileState, Option<Entry>), LandWaterError> {
    let reached = reached(sources, grid, row, col);
    let near_ice = near_ice(ice, grid, row, col);
    if near_ice
        && ice_covers(ice, grid, row, col)
        && (!reached || glo30_uniform(sources, grid, row, col))
    {
        return Ok((TileState::Coarse, None));
    }
    if !reached && !near_ice {
        return Ok((TileState::Ocean, None));
    }
    let t = level0_tile(
        sources, geoid, depth, glaciers, ice, grid, row, col, reached, near_ice,
    )?;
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
    /// The SHA-256 of the ice sheet files the band was cut with.
    pub ice: IceHashes,
    /// The SHA-256 of the glacier files the band was cut with
    /// ([`GlacierDir::sha256`]), `None` when it was cut without glaciers.
    pub glaciers: Option<[u8; DIGEST_LEN]>,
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
        if let Some(h) = &self.ice.south {
            s.push_str(&format!("ice-south {}\n", to_hex(h)));
        }
        if let Some(h) = &self.ice.north {
            s.push_str(&format!("ice-north {}\n", to_hex(h)));
        }
        if let Some(h) = &self.glaciers {
            s.push_str(&format!("glaciers {}\n", to_hex(h)));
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
                "ice-south" => {
                    w.ice.south = Some(parse_hex(f.get(1).copied(), line)?);
                }
                "ice-north" => {
                    w.ice.north = Some(parse_hex(f.get(1).copied(), line)?);
                }
                "glaciers" => {
                    w.glaciers = Some(parse_hex(f.get(1).copied(), line)?);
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
    band_done_setting(out, band, depth, &IceHashes::default())
}

/// The ice sheet setting `ice` in words.
fn ice_name(ice: &IceHashes) -> String {
    let one = |what: &str, h: Option<[u8; DIGEST_LEN]>| match h {
        Some(h) => format!("{what} ice sheet file {}", to_hex(&h)),
        None => format!("no {what} ice sheet"),
    };
    format!("{}, {}", one("south", ice.south), one("north", ice.north))
}

/// [`band_done_with`] for a band cut with lake depth `depth` and the ice
/// sheet files of `ice`: an error when band `band` was done with any other
/// setting.
pub fn band_done_setting(
    out: &Path,
    band: u32,
    depth: Option<[u8; DIGEST_LEN]>,
    ice: &IceHashes,
) -> Result<bool, LandWaterError> {
    band_done_glaciers(out, band, depth, ice, None)
}

/// The glacier setting `g` in words.
fn glaciers_name(g: Option<[u8; DIGEST_LEN]>) -> String {
    match g {
        Some(h) => format!("glacier files {}", to_hex(&h)),
        None => "no glaciers".to_string(),
    }
}

/// [`band_done_setting`] for a band cut also with the glacier files of
/// SHA-256 `glaciers` ([`GlacierDir::sha256`], `None` for none): an error
/// when band `band` was done with any other setting.
pub fn band_done_glaciers(
    out: &Path,
    band: u32,
    depth: Option<[u8; DIGEST_LEN]>,
    ice: &IceHashes,
    glaciers: Option<[u8; DIGEST_LEN]>,
) -> Result<bool, LandWaterError> {
    let path = band_file(out, band);
    if !path.exists() {
        return Ok(false);
    }
    let text = fs::read_to_string(&path).map_err(|e| err(format!("{}: {e}", path.display())))?;
    let done = Written::decode(&text)?;
    let name = |d: Option<[u8; DIGEST_LEN]>, i: &IceHashes, g: Option<[u8; DIGEST_LEN]>| {
        let d = match d {
            Some(h) => format!("with the lake depth index {}", to_hex(&h)),
            None => "without lake depth".to_string(),
        };
        format!("{d}, {}, {}", ice_name(i), glaciers_name(g))
    };
    if done.depth != depth || done.ice != *ice || done.glaciers != glaciers {
        return Err(err(format!(
            "band {band} in {} was cut {}, this run is {}: cut into a fresh directory",
            out.display(),
            name(done.depth, &done.ice, done.glaciers),
            name(depth, ice, glaciers)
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
    cut_band_ice(
        grid,
        band,
        raw,
        geoid_dir,
        out,
        region,
        depth,
        &IceFiles::none(),
        threads,
    )
}

/// [`cut_band`] with the ice sheets of `ice` (module documentation, ice):
/// loads only the sheets whose grids the band's latitudes can reach, and
/// records the SHA-256 of every file named. A band already done with
/// another lake depth or ice setting is an error ([`band_done_setting`]).
#[allow(clippy::too_many_arguments)]
pub fn cut_band_ice(
    grid: &Grid,
    band: u32,
    raw: &Path,
    geoid_dir: &Path,
    out: &Path,
    region: Option<&Region>,
    depth: Option<&LakeDepth>,
    ice_files: &IceFiles,
    threads: usize,
) -> Result<Written, LandWaterError> {
    cut_band_glaciers(
        grid, band, raw, geoid_dir, out, region, depth, ice_files, None, threads,
    )
}

/// Rasterizes, on `threads` threads, every glacier of `dir` whose bounding
/// box reaches latitudes `south` to `north` (and `region`, when given), and
/// keeps each one's level 0 rows `from..to` ([`DepthRaster`]), in the order
/// of [`GlacierDir::read_reaching`] (module documentation, glaciers).
#[allow(clippy::too_many_arguments)]
fn band_glaciers(
    dir: &GlacierDir,
    grid: &Grid,
    south: f64,
    north: f64,
    region: Option<&Region>,
    from: u32,
    to: u32,
    threads: usize,
) -> Result<Vec<DepthRaster>, LandWaterError> {
    let (s, n, w, e) = match region {
        Some(r) => (
            south.max(r.lat_min),
            north.min(r.lat_max),
            r.lon_min,
            r.lon_max,
        ),
        None => (south, north, -180.0, 180.0),
    };
    let all = dir.read_reaching(s, n, w, e).map_err(err)?;
    parallel(&all, threads, |g| {
        rasterize(g, grid)
            .map(|r| DepthRaster::new(&r, from, to))
            .map_err(err)
    })
    .into_iter()
    .collect()
}

/// [`cut_band_ice`] with the glaciers of `glaciers` (module documentation,
/// glaciers): rasterizes those that reach the band before its tiles are
/// cut and records the SHA-256 of the glacier files. A band already done
/// with another lake depth, ice, or glacier setting is an error
/// ([`band_done_glaciers`]).
#[allow(clippy::too_many_arguments)]
pub fn cut_band_glaciers(
    grid: &Grid,
    band: u32,
    raw: &Path,
    geoid_dir: &Path,
    out: &Path,
    region: Option<&Region>,
    depth: Option<&LakeDepth>,
    ice_files: &IceFiles,
    glaciers: Option<&GlacierDir>,
    threads: usize,
) -> Result<Written, LandWaterError> {
    let nb = bands(grid);
    if band >= nb {
        return Err(err(format!("band {band}: there are {nb}")));
    }
    let depth_hash = depth.map(LakeDepth::sha256);
    let ice_hashes = ice_files.hashes()?;
    let glacier_hash = glaciers.map(GlacierDir::sha256).transpose().map_err(err)?;
    band_done_glaciers(out, band, depth_hash, &ice_hashes, glacier_hash)?;
    let lats = band_latitudes(grid, band);
    let deg = band_degrees(grid);
    let north = f64::from(lats[0] + 1);
    // The band and one level 4 sample around it (the ring of the coarse
    // test).
    let ring = f64::from(1u32 << FINE_LEVELS) / per_degree(grid);
    let ice = ice_files.load(Some((north - f64::from(deg) - ring, north + ring)))?;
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
        ice: ice_hashes,
        glaciers: glacier_hash,
        ..Written::default()
    };
    let per = 1u32 << FINE_LEVELS;
    let south = north - f64::from(deg);
    let band_rows = per * grid.tile_size();
    let rasters = match glaciers {
        Some(g) => band_glaciers(
            g,
            grid,
            south,
            north,
            region,
            band * band_rows,
            (band + 1) * band_rows,
            threads,
        )?,
        None => Vec::new(),
    };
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
        let (c0, c1) = (block * band_rows, (block + 1) * band_rows);
        let block_glaciers: Vec<&DepthRaster> = rasters
            .iter()
            .filter(|g| g.reaches(band * band_rows, (band + 1) * band_rows, c0, c1))
            .collect();
        let cut = parallel(&keys, threads, |&(row, col)| {
            cut_level0(
                &sources,
                &geoid,
                block_depth.as_ref(),
                &block_glaciers,
                &ice,
                grid,
                out,
                row,
                col,
            )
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

/// Runs `f` over `items` on `threads` threads, results in item order. Each
/// thread takes the next item not yet taken, so a run of slow items (the
/// inside of an ice sheet) is shared out.
fn parallel<T: Sync, R: Send>(items: &[T], threads: usize, f: impl Fn(&T) -> R + Sync) -> Vec<R> {
    use std::sync::atomic::{AtomicUsize, Ordering};
    let threads = threads.clamp(1, items.len().max(1));
    let next = AtomicUsize::new(0);
    let mut done: Vec<(usize, R)> = std::thread::scope(|s| {
        let handles: Vec<_> = (0..threads)
            .map(|_| {
                let (f, next) = (&f, &next);
                s.spawn(move || {
                    let mut mine = Vec::new();
                    loop {
                        let i = next.fetch_add(1, Ordering::Relaxed);
                        if i >= items.len() {
                            return mine;
                        }
                        mine.push((i, f(&items[i])));
                    }
                })
            })
            .collect();
        handles
            .into_iter()
            .flat_map(|h| h.join().expect("a worker thread does not panic"))
            .collect()
    });
    done.sort_by_key(|&(i, _)| i);
    done.into_iter().map(|(_, r)| r).collect()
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

/// The level [`FINE_LEVELS`] samples of the coarse places under one level
/// [`FINE_LEVELS`] tile, by sample index in that tile (`Stored::default()`
/// elsewhere, never read), or empty when it has no coarse place.
struct CoarseSamples {
    /// The level [`FINE_LEVELS`] tile.
    row: u32,
    col: u32,
    samples: Vec<Stored>,
}

/// The level [`FINE_LEVELS`] sample `(r, c)` (lattice) of `grid` in a
/// coarse place: the ice sheet's sample at its center (module
/// documentation, ice).
fn coarse_sample(ice: &Ice, grid: &Grid, r: u32, c: u32) -> Result<Stored, LandWaterError> {
    let (lat, lon) = grid.center(FINE_LEVELS, r, c);
    ice.sample(lat, lon).and_then(ice_stored).ok_or_else(|| {
        err(format!(
            "level {FINE_LEVELS} sample {r} {c} is in a coarse place but no ice sheet given has ice there: finish with the ice sheet files the bands were cut with"
        ))
    })
}

impl CoarseSamples {
    /// Computes them from `ice` for level [`FINE_LEVELS`] tile `(row, col)`
    /// (W3a2 brief item 3: functions of place alone).
    fn new(
        map: &StateMap,
        ice: &Ice,
        grid: &Grid,
        row: u32,
        col: u32,
    ) -> Result<CoarseSamples, LandWaterError> {
        let n = grid.tile_size();
        let per = 1u32 << FINE_LEVELS;
        let m = n / per;
        let mut samples = Vec::new();
        for i in 0..per {
            for j in 0..per {
                let k = FineKey {
                    level: 0,
                    row: row * per + i,
                    col: col * per + j,
                };
                if map.state_of(k) != TileState::Coarse {
                    continue;
                }
                if samples.is_empty() {
                    samples = vec![Stored::default(); FINE_TILE_SAMPLES];
                }
                for a in i * m..(i + 1) * m {
                    for b in j * m..(j + 1) * m {
                        samples[(a * n + b) as usize] =
                            coarse_sample(ice, grid, row * n + a, col * n + b)?;
                    }
                }
            }
        }
        Ok(CoarseSamples { row, col, samples })
    }

    /// The level [`FINE_LEVELS`] sample under sample `(r, c)` (lattice) of
    /// `level`: the rule [`water_tiles::fine::sample`] uses in a coarse
    /// place.
    fn at(&self, level: u8, r: u32, c: u32) -> Stored {
        let n = FINE_TILE_SIZE;
        let d = FINE_LEVELS - level;
        let (a, b) = ((r >> d) - self.row * n, (c >> d) - self.col * n);
        self.samples[(a * n + b) as usize]
    }
}

/// Builds and writes tile `key` of levels 1 to 4 from its four children; a
/// coarse child's quadrant comes from `coarse` (W3a2 brief item 3).
fn build_from_children(
    out: &Path,
    map: &StateMap,
    key: FineKey,
    coarse: &CoarseSamples,
) -> Result<Entry, LandWaterError> {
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
        None if !states.contains(&TileState::Coarse) => {
            let c = kids
                .iter()
                .map(|&k| load_fine(out, map, k))
                .collect::<Result<Vec<_>, _>>()?;
            coarsen_tile(key, [&c[0], &c[1], &c[2], &c[3]])
        }
        None => {
            let c = kids
                .iter()
                .zip(&states)
                .map(|(&k, &s)| match s {
                    TileState::Coarse => Ok(None),
                    _ => load_fine(out, map, k).map(Some),
                })
                .collect::<Result<Vec<_>, _>>()?;
            let n = FINE_TILE_SIZE as usize;
            let half = n / 2;
            let mut v = Vec::with_capacity(FINE_TILE_SAMPLES);
            for i in 0..n {
                for j in 0..n {
                    let s = match &c[(i / half) * 2 + j / half] {
                        Some(child) => {
                            let (ci, cj) = (2 * (i % half), 2 * (j % half));
                            coarsen_samples([
                                child.get(ci * n + cj),
                                child.get(ci * n + cj + 1),
                                child.get((ci + 1) * n + cj),
                                child.get((ci + 1) * n + cj + 1),
                            ])
                        }
                        None => coarse.at(
                            key.level,
                            key.row * n as u32 + i as u32,
                            key.col * n as u32 + j as u32,
                        ),
                    };
                    v.push(s);
                }
            }
            FineTile::from_samples(key, &v)
        }
    };
    write_fine(out, &tile)
}

/// Builds levels 1 to [`FINE_LEVELS`] under level [`FINE_LEVELS`] tile
/// `(row, col)`: the stored tiles of levels 1 to 3, finest first, then the
/// tile itself. Returns their entries.
fn build_block(
    out: &Path,
    map: &StateMap,
    ice: &Ice,
    grid: &Grid,
    row: u32,
    col: u32,
) -> Result<Vec<Entry>, LandWaterError> {
    let coarse = CoarseSamples::new(map, ice, grid, row, col)?;
    let mut entries = Vec::new();
    for level in 1..=FINE_LEVELS {
        let span = 1u32 << (FINE_LEVELS - level);
        for i in 0..span {
            for j in 0..span {
                let key = FineKey {
                    level,
                    row: row * span + i,
                    col: col * span + j,
                };
                if map.state_of(key) == TileState::Stored {
                    entries.push(build_from_children(out, map, key, &coarse)?);
                }
            }
        }
    }
    Ok(entries)
}

/// Once every band of `grid` is done: builds levels 1 to 3 for the stored
/// tiles (reading uniform children from their state), levels 4 to 10 whole
/// (wrapping past 180 degrees and clamping past the south pole as
/// [`water_tiles::grid`] says), writes the state map ([`STATE_FILE`]) and
/// [`FINE_ENTRIES_FILE`], on `threads` threads. [`crate::pyramid::finish`]
/// then writes the directory's manifest and summary over these and any
/// coarse kinds.
pub fn finish(out: &Path, grid: &Grid, threads: usize) -> Result<Finished, LandWaterError> {
    finish_ice(out, grid, &IceFiles::none(), threads)
}

/// [`finish`] with the ice sheet files of `ice_files`, which must be the
/// ones every band was cut with (an error otherwise): it loads every sheet
/// named and takes the level [`FINE_LEVELS`] samples of coarse places from
/// them (module documentation, ice).
pub fn finish_ice(
    out: &Path,
    grid: &Grid,
    ice_files: &IceFiles,
    threads: usize,
) -> Result<Finished, LandWaterError> {
    finish_glaciers(out, grid, ice_files, None, threads)
}

/// [`finish_ice`] that also checks the glacier setting: `glaciers` must be
/// the files every band was cut with, or `None` when they were cut without
/// (an error otherwise). The glaciers are only checked, not read: they are
/// in the level 0 tiles.
pub fn finish_glaciers(
    out: &Path,
    grid: &Grid,
    ice_files: &IceFiles,
    glaciers: Option<&GlacierDir>,
    threads: usize,
) -> Result<Finished, LandWaterError> {
    let ice_hashes = ice_files.hashes()?;
    let glacier_hash = glaciers.map(GlacierDir::sha256).transpose().map_err(err)?;
    let (rows0, cols0) = (grid.tile_rows(0), grid.tile_cols(0));
    let mut level0: Vec<Option<TileState>> = vec![None; rows0 as usize * cols0 as usize];
    let mut all: Vec<Entry> = Vec::new();
    for band in 0..bands(grid) {
        let text = fs::read_to_string(band_file(out, band))
            .map_err(|e| err(format!("band {band} is not done: {e}")))?;
        let w = Written::decode(&text)?;
        if w.ice != ice_hashes {
            return Err(err(format!(
                "band {band} was cut with {}, this finish is with {}: finish with the bands' ice setting",
                ice_name(&w.ice),
                ice_name(&ice_hashes)
            )));
        }
        if w.glaciers != glacier_hash {
            return Err(err(format!(
                "band {band} was cut with {}, this finish is with {}: finish with the bands' glacier setting",
                glaciers_name(w.glaciers),
                glaciers_name(glacier_hash)
            )));
        }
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
    let ice = ice_files.load(None)?;

    // Levels 1 to 4: level 4 tile by level 4 tile, each from the bottom up,
    // tile by tile from four children.
    let blocks: Vec<(u32, u32)> = (0..grid.tile_rows(FINE_LEVELS))
        .flat_map(|row| (0..grid.tile_cols(FINE_LEVELS)).map(move |col| (row, col)))
        .collect();
    for e in parallel(&blocks, threads, |&(row, col)| {
        build_block(out, &map, &ice, grid, row, col)
    }) {
        all.extend(e?);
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
