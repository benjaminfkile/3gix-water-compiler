//! Lake depth from GLOBathy (W2b brief items 2 and 3; `plan.md`, sources:
//! lake depth, estimated).
//!
//! GLOBathy is one GeoTIFF per lake, unzipped under one directory as
//! `<bucket>/<from>_<to>/<id>_bathymetry.tif` (`id` a positive integer,
//! the lake's number). Each file is one band of `f32`, depth in meters,
//! positive down, nodata -9999 outside the lake; LZW compressed strips of
//! any number of rows each (one for the largest lakes, several or the whole
//! image for the rest), no predictor; north row first; pixel is area;
//! `ModelPixelScale` 1/3600 degree both ways; `ModelTiepoint` gives the
//! longitude of the west edge and the latitude of the north edge of pixel
//! (0, 0). A raster covers its lake's bounding box, so rasters of
//! neighboring lakes overlap.
//!
//! # The index
//!
//! [`build_index`] walks the directory, reads only each file's header, and
//! writes one text line per lake, sorted by id: `id west north width height
//! path` (west and north in degrees, printed so they read back to the same
//! `f64`; path relative to the directory, `/` separated). A file whose
//! header is not the layout above is an error naming the file; every such
//! file is listed and no index is written. The index is a local working
//! file, not a source tile.
//!
//! # The pixel rule
//!
//! For a sample at latitude `lat` and longitude `lon` (degrees), in a
//! raster with west edge `w` and north edge `n`, the pixel is column
//! `floor((lon - w) * 3600 + 0.25)` and row `floor((n - lat) * 3600 +
//! 0.25)`: sample centers lie on pixel edges, and the quarter keeps
//! rounding from picking the pixel. The longitude is wrapped by whole
//! turns to the one that falls inside the raster, so a raster across the
//! 180 degree line, or a longitude outside -180 to 180, reads the right
//! pixel ([`IndexEntry::pixel`]).
//!
//! A lake or river sample's depth is that pixel's value in the lake with
//! the lowest id whose raster has a value there that is finite, not
//! nodata, and above 0: `round(meters / 0.1)` ([`DEPTH_STEP`]) clamped to 1 to 65535
//! ([`depth_steps`]). Where no raster has one, depth stays 0 (not known).
//!
//! # Memory
//!
//! A raster is never decoded whole: [`LakeDepth::fill`] reads only the
//! rows a tile samples, one strip at a time.

use std::fmt;
use std::fs;
use std::io::BufReader;
use std::path::{Path, PathBuf};

use gx_core::sha256::{sha256, DIGEST_LEN};
use tiff::decoder::{ChunkType, Decoder, DecodingResult};
use tiff::tags::Tag;
use water_tiles::fine::{class, Stored, DEPTH_STEP};

/// Raster pixels per degree, both ways.
pub const PIXELS_PER_DEGREE: f64 = 3600.0;

/// The value of a pixel outside the lake.
pub const NODATA: f32 = -9999.0;

/// The suffix of a raster's file name after the lake's id.
pub const SUFFIX: &str = "_bathymetry.tif";

/// One line of the index: a lake's raster.
#[derive(Clone, Debug, PartialEq)]
pub struct IndexEntry {
    /// The lake's id.
    pub id: u64,
    /// Longitude of the raster's west edge, degrees.
    pub west: f64,
    /// Latitude of the raster's north edge, degrees.
    pub north: f64,
    /// Columns.
    pub width: u32,
    /// Rows.
    pub height: u32,
    /// The file, relative to the raster directory, `/` separated.
    pub path: String,
}

impl IndexEntry {
    /// The index line, without its line end.
    pub fn line(&self) -> String {
        format!(
            "{} {:?} {:?} {} {} {}",
            self.id, self.west, self.north, self.width, self.height, self.path
        )
    }

    /// Parses an index line.
    pub fn parse(line: &str) -> Option<IndexEntry> {
        let mut f = line.splitn(6, ' ');
        let id = f.next()?.parse().ok()?;
        let west = f.next()?.parse().ok()?;
        let north = f.next()?.parse().ok()?;
        let width = f.next()?.parse().ok()?;
        let height = f.next()?.parse().ok()?;
        let path = f.next()?.to_string();
        Some(IndexEntry {
            id,
            west,
            north,
            width,
            height,
            path,
        })
    }

    /// The pixel `(row, col)` holding the sample at `lat`, `lon` (degrees)
    /// by the pixel rule (module documentation), the longitude wrapped by
    /// whole turns; `None` when it is outside the raster.
    pub fn pixel(&self, lat: f64, lon: f64) -> Option<(u32, u32)> {
        let row = ((self.north - lat) * PIXELS_PER_DEGREE + 0.25).floor();
        if !(row >= 0.0 && row < f64::from(self.height)) {
            return None;
        }
        let lon = lon - 360.0 * ((lon + 180.0) / 360.0).floor();
        [0.0, 360.0, -360.0].iter().find_map(|k| {
            let col = ((lon + k - self.west) * PIXELS_PER_DEGREE + 0.25).floor();
            (col >= 0.0 && col < f64::from(self.width)).then_some((row as u32, col as u32))
        })
    }

    /// Whether the raster may hold a pixel for some sample in latitudes
    /// `south` to `north` and longitudes `west` to `east` (degrees, `west`
    /// in -180 to 180), with a margin of one pixel.
    fn touches(&self, south: f64, north: f64, west: f64, east: f64) -> bool {
        let m = 1.0 / PIXELS_PER_DEGREE;
        let (rs, rn) = (
            self.north - f64::from(self.height) / PIXELS_PER_DEGREE,
            self.north,
        );
        if rs > north + m || rn < south - m {
            return false;
        }
        let rw = self.west - 360.0 * ((self.west + 180.0) / 360.0).floor();
        let re = rw + f64::from(self.width) / PIXELS_PER_DEGREE;
        [0.0, 360.0, -360.0]
            .iter()
            .any(|k| rw + k <= east + m && re + k >= west - m)
    }
}

/// The depth channel's value for `meters` of a raster pixel: `None` unless
/// it is finite, not nodata, and above 0; else `round(meters / 0.1)`
/// clamped to 1 to 65535.
pub fn depth_steps(meters: f32) -> Option<u16> {
    if !meters.is_finite() || meters == NODATA || meters <= 0.0 {
        return None;
    }
    let s = (f64::from(meters) / DEPTH_STEP).round();
    Some(s.clamp(1.0, 65535.0) as u16)
}

/// Why reading lake depth failed.
#[derive(Debug)]
pub struct LakeDepthError(pub String);

impl fmt::Display for LakeDepthError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for LakeDepthError {}

fn open(path: &Path) -> Result<Decoder<BufReader<fs::File>>, String> {
    let f = fs::File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
    Decoder::new(BufReader::new(f)).map_err(|e| format!("{}: {e}", path.display()))
}

/// Reads a raster's header and checks it is the GLOBathy layout (module
/// documentation): one band of 32 bit floats in strips, pixel
/// scale 1/3600 degree both ways, the tiepoint at pixel (0, 0). Returns
/// `(west, north, width, height)`.
pub fn read_header(path: &Path) -> Result<(f64, f64, u32, u32), String> {
    let mut d = open(path)?;
    let bad = |what: String| format!("{}: {what}", path.display());
    let (w, h) = d.dimensions().map_err(|e| bad(e.to_string()))?;
    let unsigned = |d: &mut Decoder<_>, tag: Tag, default: u64| -> Result<u64, String> {
        Ok(d.find_tag_unsigned::<u64>(tag)
            .map_err(|e| bad(format!("{tag:?}: {e}")))?
            .unwrap_or(default))
    };
    if unsigned(&mut d, Tag::SamplesPerPixel, 1)? != 1 {
        return Err(bad("not one band".into()));
    }
    let bits = d
        .find_tag_unsigned_vec::<u64>(Tag::BitsPerSample)
        .map_err(|e| bad(format!("bits per sample: {e}")))?
        .unwrap_or_default();
    let format = unsigned(&mut d, Tag::SampleFormat, 1)?;
    if bits != [32] || format != 3 {
        return Err(bad(format!(
            "not 32 bit float samples (bits {bits:?}, sample format {format})"
        )));
    }
    if d.get_chunk_type() != ChunkType::Strip {
        return Err(bad("not in strips".into()));
    }
    let scale = d
        .get_tag_f64_vec(Tag::ModelPixelScaleTag)
        .map_err(|e| bad(format!("pixel scale: {e}")))?;
    let want = 1.0 / PIXELS_PER_DEGREE;
    if scale.len() < 2 || scale[..2].iter().any(|s| ((s - want) / want).abs() > 1e-9) {
        return Err(bad(format!("pixel scale {scale:?} is not 1/3600 degree")));
    }
    let tie = d
        .get_tag_f64_vec(Tag::ModelTiepointTag)
        .map_err(|e| bad(format!("tiepoint: {e}")))?;
    if tie.len() < 6 || tie[0] != 0.0 || tie[1] != 0.0 || !tie[3].is_finite() || !tie[4].is_finite()
    {
        return Err(bad(format!("unexpected tiepoint {tie:?}")));
    }
    Ok((tie[3], tie[4], w, h))
}

/// The lake id of a raster file name, `<id>_bathymetry.tif`.
fn file_id(name: &str) -> Option<u64> {
    let digits = name.strip_suffix(SUFFIX)?;
    if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    digits.parse().ok().filter(|&id| id > 0)
}

/// Every raster file under `dir`, `(id, path relative to dir)`, in name
/// order.
fn walk(dir: &Path, rel: &str, out: &mut Vec<(u64, String)>) -> Result<(), String> {
    let mut names: Vec<(String, bool)> = Vec::new();
    for e in fs::read_dir(dir).map_err(|e| format!("{}: {e}", dir.display()))? {
        let e = e.map_err(|e| format!("{}: {e}", dir.display()))?;
        let t = e
            .file_type()
            .map_err(|e| format!("{}: {e}", dir.display()))?;
        names.push((e.file_name().to_string_lossy().into_owned(), t.is_dir()));
    }
    names.sort();
    for (name, is_dir) in names {
        let r = if rel.is_empty() {
            name.clone()
        } else {
            format!("{rel}/{name}")
        };
        if is_dir {
            walk(&dir.join(&name), &r, out)?;
        } else if let Some(id) = file_id(&name) {
            out.push((id, r));
        }
    }
    Ok(())
}

/// The index of the rasters under `dir` (module documentation), sorted by
/// id, or every error: one per file whose header is not the layout, or
/// whose id another file has.
pub fn index(dir: &Path) -> Result<Vec<IndexEntry>, Vec<String>> {
    let mut files = Vec::new();
    walk(dir, "", &mut files).map_err(|e| vec![e])?;
    files.sort();
    let mut entries = Vec::with_capacity(files.len());
    let mut errors = Vec::new();
    for (k, (id, path)) in files.iter().enumerate() {
        if k > 0 && files[k - 1].0 == *id {
            errors.push(format!("{path}: lake {id} is also {}", files[k - 1].1));
            continue;
        }
        if path.contains(' ') || path.contains('\n') {
            errors.push(format!("{path}: a path in the index has no spaces"));
            continue;
        }
        match read_header(&dir.join(path)) {
            Ok((west, north, width, height)) => entries.push(IndexEntry {
                id: *id,
                west,
                north,
                width,
                height,
                path: path.clone(),
            }),
            Err(e) => errors.push(e),
        }
    }
    if errors.is_empty() {
        Ok(entries)
    } else {
        Err(errors)
    }
}

/// Builds the index of the rasters under `dir` and writes it to `out`
/// (module documentation); returns the lakes indexed. On any error nothing
/// is written and every error is returned.
pub fn build_index(dir: &Path, out: &Path) -> Result<usize, Vec<String>> {
    let entries = index(dir)?;
    let mut text = String::new();
    for e in &entries {
        text.push_str(&e.line());
        text.push('\n');
    }
    fs::write(out, text).map_err(|e| vec![format!("{}: {e}", out.display())])?;
    Ok(entries.len())
}

/// The index read back, with its rasters' directory, for the band cut.
pub struct LakeDepth {
    dir: PathBuf,
    entries: Vec<IndexEntry>,
    sha256: [u8; DIGEST_LEN],
}

impl LakeDepth {
    /// Reads the index `index`; the rasters are found under `dir`, or the
    /// index's own directory when `dir` is `None`.
    pub fn load(index: &Path, dir: Option<&Path>) -> Result<LakeDepth, LakeDepthError> {
        let bytes =
            fs::read(index).map_err(|e| LakeDepthError(format!("{}: {e}", index.display())))?;
        let text = std::str::from_utf8(&bytes)
            .map_err(|e| LakeDepthError(format!("{}: {e}", index.display())))?;
        let mut entries = Vec::new();
        for line in text.lines() {
            let e = IndexEntry::parse(line)
                .ok_or_else(|| LakeDepthError(format!("{}: bad line {line:?}", index.display())))?;
            if entries.last().is_some_and(|p: &IndexEntry| p.id >= e.id) {
                return Err(LakeDepthError(format!(
                    "{}: not sorted by id at {line:?}",
                    index.display()
                )));
            }
            entries.push(e);
        }
        let dir = match dir {
            Some(d) => d.to_path_buf(),
            None => index
                .parent()
                .map(Path::to_path_buf)
                .unwrap_or_else(|| PathBuf::from(".")),
        };
        Ok(LakeDepth {
            dir,
            entries,
            sha256: sha256(&bytes),
        })
    }

    /// The SHA-256 of the index file.
    pub fn sha256(&self) -> [u8; DIGEST_LEN] {
        self.sha256
    }

    /// The lakes of the index, sorted by id.
    pub fn entries(&self) -> &[IndexEntry] {
        &self.entries
    }

    /// The indices of the lakes whose rasters may hold a pixel for a sample
    /// in latitudes `south` to `north` and longitudes `west` to `east`
    /// (degrees), ascending (so by id), out of `within` (all when `None`).
    pub fn candidates(
        &self,
        within: Option<&[usize]>,
        south: f64,
        north: f64,
        west: f64,
        east: f64,
    ) -> Vec<usize> {
        let test = |&k: &usize| self.entries[k].touches(south, north, west, east);
        match within {
            Some(w) => w.iter().copied().filter(test).collect(),
            None => (0..self.entries.len()).filter(test).collect(),
        }
    }

    /// Fills the depth of the lake and river samples of `samples` (north
    /// row first, `n` a row), sample `(i, j)` at `lat(i)`, `lon(j)`
    /// (degrees), from the lakes `candidates` (indices into the index,
    /// ascending) by the rule of the module documentation. Other samples
    /// are untouched.
    pub fn fill(
        &self,
        samples: &mut [Stored],
        n: usize,
        lat: impl Fn(usize) -> f64,
        lon: impl Fn(usize) -> f64,
        candidates: &[usize],
    ) -> Result<(), LakeDepthError> {
        let wet = |s: &Stored| s.class == class::LAKE || s.class == class::RIVER;
        let mut open_ = vec![false; samples.len()];
        for (k, s) in samples.iter().enumerate() {
            open_[k] = wet(s);
        }
        let lons: Vec<f64> = (0..n).map(&lon).collect();
        for &k in candidates {
            let e = &self.entries[k];
            let path = self.dir.join(&e.path);
            let fail = |m: String| LakeDepthError(format!("{}: {m}", path.display()));
            let mut decoder = None;
            let mut rows_per_strip = 1u32;
            let mut row_cache: Option<(u32, Vec<f32>)> = None;
            for i in 0..samples.len() / n {
                let la = lat(i);
                let mut cols = Vec::new();
                for (j, &lo) in lons.iter().enumerate() {
                    if !open_[i * n + j] {
                        continue;
                    }
                    if let Some((r, c)) = e.pixel(la, lo) {
                        cols.push((j, r, c));
                    }
                }
                let Some(&(_, r, _)) = cols.first() else {
                    continue;
                };
                if row_cache
                    .as_ref()
                    .is_none_or(|(cs, _)| *cs != r / rows_per_strip)
                {
                    if decoder.is_none() {
                        let mut d = open(&path).map_err(LakeDepthError)?;
                        let (w, h) = d.dimensions().map_err(|e| fail(e.to_string()))?;
                        if (w, h) != (e.width, e.height) {
                            return Err(fail("not the size the index gives".into()));
                        }
                        // A strip holds `RowsPerStrip` rows (the whole image
                        // when the tag is absent), the last one fewer.
                        rows_per_strip = d
                            .find_tag_unsigned::<u32>(Tag::RowsPerStrip)
                            .map_err(|e| fail(e.to_string()))?
                            .unwrap_or(h)
                            .clamp(1, h.max(1));
                        decoder = Some(d);
                    }
                    let d = decoder.as_mut().expect("opened above");
                    let strip = r / rows_per_strip;
                    let rows = rows_per_strip.min(e.height - strip * rows_per_strip);
                    let want = rows as usize * e.width as usize;
                    let data = match d.read_chunk(strip).map_err(|e| fail(e.to_string()))? {
                        DecodingResult::F32(v) if v.len() == want => v,
                        _ => return Err(fail(format!("strip {strip} is not {want} floats"))),
                    };
                    row_cache = Some((strip, data));
                }
                let w = e.width as usize;
                let at = (r - (r / rows_per_strip) * rows_per_strip) as usize * w;
                let row = &row_cache.as_ref().expect("read above").1[at..at + w];
                for (j, _, c) in cols {
                    if let Some(d) = depth_steps(row[c as usize]) {
                        samples[i * n + j].depth = d;
                        open_[i * n + j] = false;
                    }
                }
            }
        }
        Ok(())
    }
}
