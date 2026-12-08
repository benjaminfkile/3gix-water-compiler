//! Glaciers from the Randolph Glacier Inventory 7.0: the outlines read, one
//! glacier placed on the fine grid, and its estimated thickness. W3b1
//! brief items 1 to 3; `plan.md`, sources (glacier outlines measured,
//! glacier thickness estimated by this compiler) and decision 2 of the
//! licence decisions (the thickness is estimated here, by a published
//! relation; since W3b2 brief item 1, from each outline's area).
//!
//! # The files
//!
//! One shapefile pair per region, `RGI2000-v7.0-G-<NN>_<name>.shp` and
//! `.dbf`, read by [`read_region`]:
//!
//! - `.shp`: the ESRI shapefile format. A 100 byte header (file code 9994
//!   big endian at byte 0), then records, each an 8 byte big endian header
//!   (record number, content length in 16 bit words) and its content, little
//!   endian: shape type 15 (PolygonZ), the bounding box (four `f64`, west,
//!   south, east, north, degrees), the number of parts and of points
//!   (`i32`), the first point of each part, the points as longitude and
//!   latitude in degrees (WGS84), then Z and optional M values, which are
//!   skipped. A null shape (type 0) is skipped with its attributes; any
//!   other type is an error.
//! - `.dbf`: dBase III. The record count (`u32` at byte 4), the header
//!   length (`u16` at 8), and the record length (`u16` at 10), then field
//!   descriptors of 32 bytes until byte `0x0D`. Fields are found by name:
//!   `rgi_id` (text) and `area_km2`, `zmin_m`, `zmax_m`, `slope_deg`
//!   (numbers as text); others are ignored. Record `i` of the `.dbf` belongs
//!   to record `i` of the `.shp`.
//!
//! The parts of a glacier are its rings: outer rings and holes (rock
//! islands). Ring direction is not used: a point is inside the glacier when
//! it is inside an odd number of its rings.
//!
//! # On the fine grid
//!
//! [`rasterize`] works over the window of level 0 sample centers of the
//! grid that the glacier's bounding box reaches. A row's center latitude is
//! `90 - (r + 1/2) s` and a column's center longitude `-180 + (c + 1/2) s`
//! degrees, `s = 180 / rows`. Row by row, in `f64`, the crossings of the
//! row's latitude with the edges are found (an edge crosses when exactly one
//! of its ends is at or north of the row) and sorted; a sample center is
//! inside when an odd number of crossings lie at or west of it. So a center
//! exactly on an edge is inside when the edge is its west or north side,
//! and outside when it is its east or south side. Longitudes are used as
//! stored; a box that crosses 180 degrees is an error.
//!
//! # Thickness (estimated)
//!
//! [`Estimate`]: the mean thickness from the area alone, by volume and area
//! scaling (Bahr, Meier and Peckham 1997, Journal of Geophysical Research
//! 102(B9), 20355 to 20362, with the constants of glaciers): the volume
//! `V = 0.034 A^1.375` with `V` in km3 and `A` the glacier's `area_km2` in
//! km2, so the mean thickness `h_mean = 34 A^0.375` meters. The largest
//! glacier of the Alps (`RGI2000-v7.0-G-11-02596`, 81.78 km2) gets 177 m,
//! where its measured volume of about 15 km3 means about 180 m. It is a
//! scaling law for whole glaciers: right in the mean over many, tens of
//! percent off for any one glacier, and it knows nothing of ice caps,
//! which follow another law. A glacier with no area gets 0, so its samples
//! take [`MIN_THICKNESS`]. The power is `exp(0.375 ln A)`: the logarithm
//! by [`ln`] (halvings or doublings to a ratio near 1, then the series of
//! the projection, [`crate::ice_sheet::ln_near_one`]) and the core
//! library's deterministic `exp`.
//!
//! Within the glacier the thickness follows the distance to its edge: `d`
//! the distance in meters from a sample to the nearest sample outside the
//! glacier (holes are outside, and so is everything beyond the window), `D`
//! the largest `d`, the shape `s = 1 - (1 - d / D)^2`, the thickness
//! `h = k s` with `k` such that the mean of `h` over the glacier's samples
//! is `h_mean`, and at least [`MIN_THICKNESS`]. The distance is the exact
//! Euclidean distance transform ([`distance`]) by two passes of the lower
//! envelope method of Felzenszwalb and Huttenlocher, a sample `dy` meters
//! tall (the grid's latitude step on a sphere of [`EARTH_RADIUS`]) and
//! `dx = dy cos(latitude of the box's middle)` wide.
//!
//! Arithmetic is `+`, `-`, `*`, `/`, `sqrt`, `floor`, and the core
//! library's deterministic `cos` and `exp`, and every sum runs in a fixed
//! order, so a glacier's raster is the same bytes on every machine and
//! whichever band or thread computes it.
//!
//! # Memory
//!
//! While a glacier is rasterized it takes 13 bytes a sample of its window:
//! the mask (1), the squared distances (`f64`, 8, freed at the end), and
//! the thickness (`f32`, 4); the result keeps 5. A glacier of 8,000 km2
//! has near 10 million samples at the equator's spacing (about 29 m), so
//! about 130 MB while it is computed and 50 MB kept, more toward the poles,
//! where the same area takes more columns (twice as many at 60 degrees),
//! and more again where the outline fills its box poorly. Measured: an
//! ellipse at the equator with a window of 3648 by 3610 samples (13.2
//! million, 10.3 million inside) took 0.37 s and peaked at 168 MB resident,
//! test included (release build, `time_ten_million` in
//! `tests/glaciers.rs`).

use std::cmp::Ordering;
use std::f64::consts::PI;
use std::path::{Path, PathBuf};

use gx_core::detmath;
use gx_core::sha256::{Sha256, DIGEST_LEN};
use water_tiles::fine::DEPTH_STEP;
use water_tiles::Grid;

use crate::ice_sheet::ln_near_one;
use crate::source::SourceError;

/// The radius of the sphere on which a sample's size is measured, meters.
pub const EARTH_RADIUS: f64 = 6_371_008.8;

/// The factor of the mean thickness, meters: `h_mean = 34 A^0.375` with
/// `A` in km2 (the volume factor 0.034 km3 over km2, in meters).
pub const THICKNESS_FACTOR: f64 = 34.0;

/// The power of the area in the mean thickness: the volume's 1.375 less 1.
pub const AREA_POWER: f64 = 0.375;

/// The thinnest ice anywhere inside a glacier, meters.
pub const MIN_THICKNESS: f64 = 0.1;

/// One glacier of the inventory. Attributes are in SI units; the outline
/// keeps the file's degrees, used as stored.
#[derive(Clone, Debug, PartialEq)]
pub struct Glacier {
    /// The inventory's id, `rgi_id`.
    pub id: String,
    /// Area, square meters (`area_km2`).
    pub area: f64,
    /// The bounding box of the shape record, degrees: west, south, east,
    /// north.
    pub bbox: [f64; 4],
    /// The rings, outer rings and holes, each a list of longitude and
    /// latitude pairs in degrees.
    pub rings: Vec<Vec<[f64; 2]>>,
}

fn err(file: &Path, what: impl std::fmt::Display) -> SourceError {
    SourceError(format!("{}: {what}", file.display()))
}

fn be_i32(b: &[u8], at: usize) -> i32 {
    i32::from_be_bytes([b[at], b[at + 1], b[at + 2], b[at + 3]])
}

fn le_i32(b: &[u8], at: usize) -> i32 {
    i32::from_le_bytes([b[at], b[at + 1], b[at + 2], b[at + 3]])
}

fn le_f64(b: &[u8], at: usize) -> f64 {
    let mut a = [0u8; 8];
    a.copy_from_slice(&b[at..at + 8]);
    f64::from_le_bytes(a)
}

/// A shape's bounding box and rings (degrees).
pub type Outline = ([f64; 4], Vec<Vec<[f64; 2]>>);

/// One shape record: `None` for a null shape.
pub type Shape = Option<Outline>;

/// The records of a `.shp` file of PolygonZ shapes (module documentation).
pub fn parse_shp(path: &Path, b: &[u8]) -> Result<Vec<Shape>, SourceError> {
    if b.len() < 100 || be_i32(b, 0) != 9994 {
        return Err(err(path, "not a shapefile (no file code 9994)"));
    }
    let mut out = Vec::new();
    let mut at = 100;
    while at < b.len() {
        let i = out.len();
        if at + 8 > b.len() {
            return Err(err(path, format!("record {i}: truncated header")));
        }
        let len = usize::try_from(be_i32(b, at + 4))
            .map_err(|_| err(path, format!("record {i}: negative length")))?
            * 2;
        let c = at + 8;
        if len < 4 || c + len > b.len() {
            return Err(err(path, format!("record {i}: truncated content")));
        }
        let rec = &b[c..c + len];
        at = c + len;
        match le_i32(rec, 0) {
            0 => out.push(None),
            15 => {
                out.push(Some(polygon(rec).ok_or_else(|| {
                    err(path, format!("record {i}: truncated PolygonZ"))
                })?))
            }
            t => return Err(err(path, format!("record {i}: shape type {t}, not 15"))),
        }
    }
    Ok(out)
}

fn polygon(rec: &[u8]) -> Option<Outline> {
    if rec.len() < 44 {
        return None;
    }
    let bbox = [
        le_f64(rec, 4),
        le_f64(rec, 12),
        le_f64(rec, 20),
        le_f64(rec, 28),
    ];
    let parts = usize::try_from(le_i32(rec, 36)).ok()?;
    let points = usize::try_from(le_i32(rec, 40)).ok()?;
    let p0 = 44 + 4 * parts;
    if rec.len() < p0 + 16 * points {
        return None;
    }
    let mut starts = Vec::with_capacity(parts + 1);
    for k in 0..parts {
        starts.push(usize::try_from(le_i32(rec, 44 + 4 * k)).ok()?);
    }
    starts.push(points);
    let mut rings = Vec::with_capacity(parts);
    for k in 0..parts {
        let (a, z) = (starts[k], starts[k + 1]);
        if a > z {
            return None;
        }
        rings.push(
            (a..z)
                .map(|p| [le_f64(rec, p0 + 16 * p), le_f64(rec, p0 + 16 * p + 8)])
                .collect(),
        );
    }
    Some((bbox, rings))
}

/// The attributes of one `.dbf` record: id and area (m2).
pub type Attributes = (String, f64);

/// The records of a `.dbf` file: the fields the reader uses (module
/// documentation), converted to SI units.
pub fn parse_dbf(path: &Path, b: &[u8]) -> Result<Vec<Attributes>, SourceError> {
    if b.len() < 32 {
        return Err(err(path, "truncated header"));
    }
    let count = u32::from_le_bytes([b[4], b[5], b[6], b[7]]) as usize;
    let header = u16::from_le_bytes([b[8], b[9]]) as usize;
    let reclen = u16::from_le_bytes([b[10], b[11]]) as usize;
    // Field descriptors: name, offset within the record, length.
    let mut fields: Vec<(String, usize, usize)> = Vec::new();
    let mut off = 1; // the deletion flag
    let mut at = 32;
    while at < header.min(b.len()) && b[at] != 0x0D {
        if at + 32 > b.len() {
            return Err(err(path, "truncated field descriptors"));
        }
        let name = &b[at..at + 11];
        let end = name.iter().position(|&x| x == 0).unwrap_or(11);
        let name = String::from_utf8_lossy(&name[..end]).into_owned();
        let len = b[at + 16] as usize;
        fields.push((name, off, len));
        off += len;
        at += 32;
    }
    let find = |n: &str| {
        fields
            .iter()
            .find(|f| f.0 == n)
            .map(|f| (f.1, f.2))
            .ok_or_else(|| err(path, format!("no field {n}")))
    };
    let id = find("rgi_id")?;
    let area = find("area_km2")?;
    if header + count * reclen > b.len() || off > reclen {
        return Err(err(path, "records truncated"));
    }
    let mut out = Vec::with_capacity(count);
    for i in 0..count {
        let r = &b[header + i * reclen..header + (i + 1) * reclen];
        let text = |(o, l): (usize, usize)| String::from_utf8_lossy(&r[o..o + l]).trim().to_owned();
        let t = text(area);
        let v = t
            .parse::<f64>()
            .ok()
            .filter(|x| x.is_finite())
            .ok_or_else(|| {
                err(
                    path,
                    format!("record {i}: field area_km2 is not a number: {t:?}"),
                )
            })?;
        out.push((text(id), v * 1e6));
    }
    Ok(out)
}

/// Reads one region's shapefile pair (module documentation, the files).
pub fn read_region(shp: &Path, dbf: &Path) -> Result<Vec<Glacier>, SourceError> {
    let sb = std::fs::read(shp).map_err(|e| err(shp, e))?;
    let db = std::fs::read(dbf).map_err(|e| err(dbf, e))?;
    let shapes = parse_shp(shp, &sb)?;
    let attrs = parse_dbf(dbf, &db)?;
    if shapes.len() != attrs.len() {
        return Err(err(
            shp,
            format!(
                "{} records, but {} has {}",
                shapes.len(),
                dbf.display(),
                attrs.len()
            ),
        ));
    }
    Ok(shapes
        .into_iter()
        .zip(attrs)
        .filter_map(|(s, (id, area))| {
            s.map(|(bbox, rings)| Glacier {
                id,
                area,
                bbox,
                rings,
            })
        })
        .collect())
}

/// `ln x` for `x > 0`, deterministic: `x` brought to a ratio `r` between
/// 0.75 and 1.5 by `k` exact halvings or doublings, then
/// `k ln 2 + ln r` with [`crate::ice_sheet::ln_near_one`]. Not finite or
/// not positive `x` gives NaN.
pub fn ln(x: f64) -> f64 {
    if !(x.is_finite() && x > 0.0) {
        return f64::NAN;
    }
    let (mut r, mut k) = (x, 0i32);
    while r > 1.5 {
        r *= 0.5;
        k += 1;
    }
    while r < 0.75 {
        r *= 2.0;
        k -= 1;
    }
    f64::from(k) * std::f64::consts::LN_2 + ln_near_one(r)
}

/// The estimate of one glacier's thickness (module documentation).
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Estimate {
    /// Mean thickness, meters.
    pub h_mean: f64,
}

impl Estimate {
    /// The estimate for an area of `area` square meters: `34 A^0.375`
    /// meters, `A` in km2; 0 for an area that is not positive.
    pub fn new(area: f64) -> Estimate {
        let a = area / 1e6;
        let h_mean = if a > 0.0 && a.is_finite() {
            THICKNESS_FACTOR * detmath::exp(AREA_POWER * ln(a))
        } else {
            0.0
        };
        Estimate { h_mean }
    }

    /// The estimate of `g`.
    pub fn of(g: &Glacier) -> Estimate {
        Estimate::new(g.area)
    }
}

/// One glacier on level 0 of a grid (module documentation).
#[derive(Clone, Debug, PartialEq)]
pub struct GlacierRaster {
    /// The window's first row of level 0.
    pub row: u32,
    /// The window's first column of level 0.
    pub col: u32,
    /// Rows of the window.
    pub rows: u32,
    /// Columns of the window.
    pub cols: u32,
    /// Whether each sample of the window, row by row from the north, is
    /// inside the glacier.
    pub mask: Vec<bool>,
    /// Thickness in meters at each sample of the window, 0 outside.
    pub thickness: Vec<f32>,
    /// The estimate the thickness is scaled to.
    pub estimate: Estimate,
    /// `D`, the largest distance in meters from a sample inside to one
    /// outside (0 when no sample is inside).
    pub largest_distance: f64,
}

impl GlacierRaster {
    /// Samples inside the glacier.
    pub fn inside(&self) -> usize {
        self.mask.iter().filter(|&&m| m).count()
    }
}

fn center_lat(s: f64, r: i64) -> f64 {
    90.0 - (r as f64 + 0.5) * s
}

fn center_lon(s: f64, c: i64) -> f64 {
    -180.0 + (c as f64 + 0.5) * s
}

/// The first row whose center is at or south of `lat`.
fn first_row_at_or_south(s: f64, lat: f64) -> i64 {
    let mut r = ((90.0 - lat) / s - 0.5).floor() as i64;
    while center_lat(s, r) > lat {
        r += 1;
    }
    while center_lat(s, r - 1) <= lat {
        r -= 1;
    }
    r
}

/// The last row whose center is at or north of `lat`.
fn last_row_at_or_north(s: f64, lat: f64) -> i64 {
    let r = first_row_at_or_south(s, lat);
    if center_lat(s, r) == lat {
        r
    } else {
        r - 1
    }
}

/// The last column whose center is at or west of `lon`.
fn last_col_at_or_west(s: f64, lon: f64) -> i64 {
    let c = first_col_at_or_east(s, lon);
    if center_lon(s, c) == lon {
        c
    } else {
        c - 1
    }
}

/// The first column whose center is at or east of `lon`.
fn first_col_at_or_east(s: f64, lon: f64) -> i64 {
    let mut c = ((lon + 180.0) / s - 0.5).floor() as i64;
    while center_lon(s, c) < lon {
        c += 1;
    }
    while center_lon(s, c - 1) >= lon {
        c -= 1;
    }
    c
}

/// The window of level 0 sample centers of `grid` the box reaches and the
/// mask of the samples inside the glacier: `(row, col, rows, cols, mask)`
/// (module documentation, on the fine grid).
pub fn mask(g: &Glacier, grid: &Grid) -> Result<(u32, u32, u32, u32, Vec<bool>), SourceError> {
    let [west, south, east, north] = g.bbox;
    let ok = [west, south, east, north].iter().all(|v| v.is_finite())
        && west <= east
        && south <= north
        && west >= -180.0
        && east <= 180.0;
    if !ok {
        return Err(SourceError(format!(
            "glacier {}: box {:?} is not within -180 to 180 degrees of longitude",
            g.id, g.bbox
        )));
    }
    let s = 180.0 / f64::from(grid.rows());
    let r0 = first_row_at_or_south(s, north).max(0);
    let r1 = last_row_at_or_north(s, south).min(i64::from(grid.rows()) - 1);
    let c0 = first_col_at_or_east(s, west).max(0);
    let c1 = last_col_at_or_west(s, east).min(i64::from(grid.cols()) - 1);
    if r1 < r0 || c1 < c0 {
        return Ok((r0 as u32, c0 as u32, 0, 0, Vec::new()));
    }
    let (rows, cols) = ((r1 - r0 + 1) as usize, (c1 - c0 + 1) as usize);
    let mut m = vec![false; rows * cols];

    // Edges with the rows they may cross, sorted by first row.
    let mut edges: Vec<(i64, i64, [f64; 4])> = Vec::new();
    for ring in &g.rings {
        for k in 0..ring.len() {
            let a = ring[k];
            let b = ring[(k + 1) % ring.len()];
            if a[1] == b[1] {
                continue;
            }
            let (lo, hi) = if a[1] < b[1] {
                (a[1], b[1])
            } else {
                (b[1], a[1])
            };
            edges.push((
                first_row_at_or_south(s, hi) - 1,
                first_row_at_or_south(s, lo) + 1,
                [a[0], a[1], b[0], b[1]],
            ));
        }
    }
    edges.sort_by(|x, y| x.0.cmp(&y.0).then(x.1.cmp(&y.1)));
    let mut next = 0;
    let mut active: Vec<(i64, [f64; 4])> = Vec::new();
    let mut xs: Vec<f64> = Vec::new();
    for i in 0..rows {
        let r = r0 + i as i64;
        while next < edges.len() && edges[next].0 <= r {
            active.push((edges[next].1, edges[next].2));
            next += 1;
        }
        active.retain(|e| e.0 >= r);
        let y = center_lat(s, r);
        xs.clear();
        for (_, [x1, y1, x2, y2]) in &active {
            if (*y1 >= y) != (*y2 >= y) {
                xs.push(x1 + (y - y1) * (x2 - x1) / (y2 - y1));
            }
        }
        xs.sort_by(|a, b| a.partial_cmp(b).unwrap_or(Ordering::Equal));
        let row = &mut m[i * cols..(i + 1) * cols];
        for pair in xs.as_chunks::<2>().0 {
            let a = first_col_at_or_east(s, pair[0]).max(c0);
            let b = first_col_at_or_east(s, pair[1]).min(c1 + 1);
            for c in a..b {
                row[(c - c0) as usize] = true;
            }
        }
    }
    Ok((r0 as u32, c0 as u32, rows as u32, cols as u32, m))
}

/// The squared distance transform of one line of finite values `f`, sample
/// spacing squared `w2`, into `out` (the lower envelope method of
/// Felzenszwalb and Huttenlocher).
fn envelope(f: &[f64], w2: f64, out: &mut [f64], v: &mut Vec<usize>, z: &mut Vec<f64>) {
    let n = f.len();
    v.clear();
    z.clear();
    v.push(0);
    z.push(f64::NEG_INFINITY);
    z.push(f64::INFINITY);
    for q in 1..n {
        let fq = f[q] + w2 * (q * q) as f64;
        loop {
            let p = v[v.len() - 1];
            let s = (fq - (f[p] + w2 * (p * p) as f64)) / (2.0 * w2 * (q - p) as f64);
            if s <= z[v.len() - 1] {
                v.pop();
                z.pop();
                continue;
            }
            v.push(q);
            let last = z.len() - 1;
            z[last] = s;
            z.push(f64::INFINITY);
            break;
        }
    }
    let mut k = 0;
    for (q, o) in out.iter_mut().enumerate() {
        while z[k + 1] < q as f64 {
            k += 1;
        }
        let d = q.abs_diff(v[k]) as f64;
        *o = w2 * d * d + f[v[k]];
    }
}

/// The exact squared Euclidean distance in square meters from every sample
/// of a `rows` by `cols` window (row major, from the north) to the nearest
/// sample outside the mask, samples `dy` meters tall and `dx` wide, every
/// sample beyond the window outside. 0 outside the mask.
pub fn distance(mask: &[bool], rows: usize, cols: usize, dx: f64, dy: f64) -> Vec<f64> {
    // The window with one sample of outside around it.
    let (pr, pc) = (rows + 2, cols + 2);
    let mut g = vec![0.0f64; pr * pc];
    // Along rows: every padded row has outside samples at both ends, so
    // the result is finite.
    for i in 0..rows {
        let line = &mut g[(i + 1) * pc..(i + 2) * pc];
        let mut last = 0usize;
        for j in 1..pc - 1 {
            if mask[i * cols + j - 1] {
                let d = (j - last) as f64 * dx;
                line[j] = d * d;
            } else {
                last = j;
            }
        }
        let mut last = pc - 1;
        for j in (1..pc - 1).rev() {
            if mask[i * cols + j - 1] {
                let d = (last - j) as f64 * dx;
                line[j] = line[j].min(d * d);
            } else {
                last = j;
            }
        }
    }
    // Along columns.
    let (mut f, mut out) = (vec![0.0; pr], vec![0.0; pr]);
    let (mut v, mut z) = (Vec::with_capacity(pr), Vec::with_capacity(pr + 1));
    for j in 0..cols {
        for (i, x) in f.iter_mut().enumerate() {
            *x = g[i * pc + j + 1];
        }
        envelope(&f, dy * dy, &mut out, &mut v, &mut z);
        // Outside samples hold 0 in `f`, so they get 0.
        for i in 0..rows {
            g[(i + 1) * pc + j + 1] = out[i + 1];
        }
    }
    // Drop the padding in place: every sample moves toward the front.
    for i in 0..rows {
        for j in 0..cols {
            g[i * cols + j] = g[(i + 1) * pc + j + 1];
        }
    }
    g.truncate(rows * cols);
    g
}

/// One glacier on level 0 of `grid`: its window, mask, and thickness
/// (module documentation).
pub fn rasterize(g: &Glacier, grid: &Grid) -> Result<GlacierRaster, SourceError> {
    let (row, col, rows, cols, mask) = mask(g, grid)?;
    let estimate = Estimate::of(g);
    let (nr, nc) = (rows as usize, cols as usize);
    let dy = EARTH_RADIUS * grid.spacing(0);
    let mid = (g.bbox[1] + g.bbox[3]) / 2.0 * (PI / 180.0);
    let dx = dy * detmath::cos(mid);
    let sq = distance(&mask, nr, nc, dx, dy);
    let mut big = 0.0f64;
    for (d, &m) in sq.iter().zip(&mask) {
        if m {
            big = big.max(*d);
        }
    }
    let largest = big.sqrt();
    let shape = |d2: f64| {
        let t = 1.0 - d2.sqrt() / largest;
        1.0 - t * t
    };
    let (mut sum, mut n) = (0.0f64, 0usize);
    for (d, &m) in sq.iter().zip(&mask) {
        if m {
            sum += shape(*d);
            n += 1;
        }
    }
    let mut thickness = vec![0.0f32; nr * nc];
    if n > 0 {
        let k = estimate.h_mean * n as f64 / sum;
        for ((t, d), &m) in thickness.iter_mut().zip(&sq).zip(&mask) {
            if m {
                *t = (k * shape(*d)).max(MIN_THICKNESS) as f32;
            }
        }
    }
    Ok(GlacierRaster {
        row,
        col,
        rows,
        cols,
        mask,
        thickness,
        estimate,
        largest_distance: largest,
    })
}

/// The region pairs of one directory (`land-water-band --glaciers DIR`,
/// W3b2 brief item 2): every `*.shp` with the `.dbf` of the same name, in
/// the order of the `.shp` file names.
#[derive(Clone, Debug)]
pub struct GlacierDir {
    /// The pairs, `(shp, dbf)`, by `.shp` file name.
    pub pairs: Vec<(PathBuf, PathBuf)>,
}

impl GlacierDir {
    /// Lists the pairs of `dir`: an error when it holds no `.shp` file or a
    /// `.shp` has no `.dbf` of the same name.
    pub fn open(dir: &Path) -> Result<GlacierDir, SourceError> {
        let mut shps: Vec<PathBuf> = std::fs::read_dir(dir)
            .map_err(|e| err(dir, e))?
            .filter_map(|e| e.ok().map(|e| e.path()))
            .filter(|p| p.is_file() && p.extension().is_some_and(|x| x == "shp"))
            .collect();
        shps.sort_by(|a, b| a.file_name().cmp(&b.file_name()));
        if shps.is_empty() {
            return Err(err(dir, "no .shp files"));
        }
        let mut pairs = Vec::with_capacity(shps.len());
        for shp in shps {
            let dbf = shp.with_extension("dbf");
            if !dbf.is_file() {
                return Err(err(&shp, format!("no {}", dbf.display())));
            }
            pairs.push((shp, dbf));
        }
        Ok(GlacierDir { pairs })
    }

    /// One SHA-256 over the files of the pairs, sorted by file name: for
    /// each, its name in UTF-8, a 0 byte, its length (`u64` little
    /// endian), and its bytes. This is the setting a band records.
    pub fn sha256(&self) -> Result<[u8; DIGEST_LEN], SourceError> {
        use std::io::Read;
        let mut files: Vec<&PathBuf> = self.pairs.iter().flat_map(|(s, d)| [s, d]).collect();
        files.sort_by(|a, b| a.file_name().cmp(&b.file_name()));
        let mut h = Sha256::new();
        let mut buf = vec![0u8; 1 << 22];
        for path in files {
            let name = path
                .file_name()
                .map(|n| n.to_string_lossy().into_owned())
                .unwrap_or_default();
            let mut f = std::fs::File::open(path).map_err(|e| err(path, e))?;
            let len = f.metadata().map_err(|e| err(path, e))?.len();
            h.update(name.as_bytes());
            h.update(&[0]);
            h.update(&len.to_le_bytes());
            let mut read = 0u64;
            loop {
                let n = f.read(&mut buf).map_err(|e| err(path, e))?;
                if n == 0 {
                    break;
                }
                read += n as u64;
                h.update(&buf[..n]);
            }
            if read != len {
                return Err(err(path, "changed while it was read"));
            }
        }
        Ok(h.finish())
    }

    /// Reads every pair and keeps the glaciers whose bounding box reaches
    /// latitudes `south` to `north` and longitudes `west` to `east`
    /// (degrees, edges included), by region file name, then record. The
    /// others are dropped as each region is read.
    pub fn read_reaching(
        &self,
        south: f64,
        north: f64,
        west: f64,
        east: f64,
    ) -> Result<Vec<Glacier>, SourceError> {
        let mut out = Vec::new();
        for (shp, dbf) in &self.pairs {
            out.extend(read_region(shp, dbf)?.into_iter().filter(|g| {
                let [w, s, e, n] = g.bbox;
                n >= south && s <= north && e >= west && w <= east
            }));
        }
        Ok(out)
    }
}

/// One glacier's raster as a band keeps it: the thickness in steps of
/// [`DEPTH_STEP`] (rounded, at least 1) inside the glacier, 0 outside, over
/// its window's rows that lie in the band (W3b2 brief item 2): 2 bytes a
/// sample.
#[derive(Clone, Debug, PartialEq)]
pub struct DepthRaster {
    /// The first row of level 0 kept.
    pub row: u32,
    /// The window's first column of level 0.
    pub col: u32,
    /// Rows kept.
    pub rows: u32,
    /// Columns of the window.
    pub cols: u32,
    /// Thickness in steps, row by row from the north, 0 outside.
    pub depth: Vec<u16>,
}

impl DepthRaster {
    /// The rows of `r` from level 0 row `from` up to (not including) `to`,
    /// thickness in steps.
    pub fn new(r: &GlacierRaster, from: u32, to: u32) -> DepthRaster {
        let a = from.max(r.row);
        let b = to.min(r.row + r.rows).max(a);
        let cols = r.cols as usize;
        let lo = (a - r.row) as usize * cols;
        let hi = (b - r.row) as usize * cols;
        let depth = r.thickness[lo..hi]
            .iter()
            .zip(&r.mask[lo..hi])
            .map(|(&t, &m)| {
                if m {
                    (f64::from(t) / DEPTH_STEP)
                        .round()
                        .clamp(1.0, f64::from(u16::MAX)) as u16
                } else {
                    0
                }
            })
            .collect();
        DepthRaster {
            row: a,
            col: r.col,
            rows: b - a,
            cols: r.cols,
            depth,
        }
    }

    /// Whether the raster reaches level 0 rows `r0..r1` and columns
    /// `c0..c1`.
    pub fn reaches(&self, r0: u32, r1: u32, c0: u32, c1: u32) -> bool {
        self.rows > 0
            && self.row < r1
            && self.row + self.rows > r0
            && self.col < c1
            && self.col + self.cols > c0
    }
}
