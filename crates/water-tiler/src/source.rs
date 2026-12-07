//! What every reader of a measured dataset shares: the source grid held in
//! memory, the bilinear resampling to the tile grid, the nearest point
//! fill, the `--box` region, and the cut of a kind's base level.
//!
//! Implements the resampling and filling rules of the W1b brief for the
//! coarse tiles of `plan.md` (source tiles):
//!
//! - A tile sample takes the source's value bilinearly interpolated in the
//!   source grid at the sample's center. Sources wrap in longitude; rows
//!   past a source's first or last row repeat it. The result is rounded
//!   half away from zero to the channel's step and saturated to its range
//!   ([`water_tiles::coarse::Channel::from_si`]).
//! - Lattice sample `(r, c)` of the base level is the value at data sample
//!   `(min(r, data_rows - 1), c mod wrap_cols)` (`water_tiles::grid`,
//!   values), so samples past the south pole or past 180 degrees repeat the
//!   globe's.
//! - A kind with a valid channel is filled before resampling: every source
//!   point that has no value takes the values of the nearest point that has
//!   one ([`SourceGrid::fill_nearest`]), and the valid channel is 255 where
//!   all four points of the bilinear stencil had values, 0 otherwise.
//!
//! Values are held as `f32` in SI units. Everything here uses only `+`,
//! `-`, `*`, `/`, `sqrt`, `floor`, and the core library's deterministic
//! `sin` and `cos`, so a cut gives the same bytes on every machine and on
//! any number of threads.

use std::cmp::Ordering;
use std::f64::consts::PI;
use std::fmt;
use std::path::Path;

use gx_core::detmath;
use water_tiles::coarse::VALID;
use water_tiles::grid::{TILE_SAMPLES, TILE_SIZE};
use water_tiles::{Grid, Kind, Tile, TileKey};

use crate::pyramid::{write_base_tiles, PyramidError};

/// Why a dataset file could not be read, or was refused.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct SourceError(pub String);

impl fmt::Display for SourceError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for SourceError {}

impl From<hdf5::Error> for SourceError {
    fn from(e: hdf5::Error) -> Self {
        SourceError(format!("hdf5: {e}"))
    }
}

impl From<PyramidError> for SourceError {
    fn from(e: PyramidError) -> Self {
        SourceError(e.to_string())
    }
}

/// A dataset on a regular latitude and longitude grid, in memory.
///
/// Point `(i, j)` lies at latitude `lat0 + i * dlat` and longitude
/// `lon0 + j * dlon` (degrees; `dlat` may be negative). `cols * dlon` is
/// 360 degrees: the grid wraps in longitude and does not repeat a column.
#[derive(Clone, Debug, PartialEq)]
pub struct SourceGrid {
    /// Rows.
    pub rows: usize,
    /// Columns.
    pub cols: usize,
    /// Latitude of row 0, degrees.
    pub lat0: f64,
    /// Latitude step from one row to the next, degrees.
    pub dlat: f64,
    /// Longitude of column 0, degrees.
    pub lon0: f64,
    /// Longitude step from one column to the next, degrees.
    pub dlon: f64,
    /// The channels, SI values, each `rows * cols`, row after row. Their
    /// order is that of the kind's channels before its valid channel.
    pub channels: Vec<Vec<f32>>,
    /// Which points had a value in the source, row after row; `None` when
    /// every point had one.
    pub has: Option<Vec<bool>>,
}

/// The four source points of a bilinear stencil and their weights, in the
/// order north-west, north-east, south-west, south-east of the source's own
/// row and column order.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Stencil {
    /// Indices of the four points (`row * cols + col`).
    pub index: [usize; 4],
    /// The fraction along the row direction.
    pub fy: f64,
    /// The fraction along the column direction.
    pub fx: f64,
}

impl Stencil {
    /// The interpolated value of `values` (`(1 - fy)((1 - fx) a + fx b) +
    /// fy((1 - fx) c + fx d)`).
    pub fn apply(&self, values: &[f32]) -> f64 {
        let [a, b, c, d] = self.index.map(|i| f64::from(values[i]));
        let (fx, fy) = (self.fx, self.fy);
        (1.0 - fy) * ((1.0 - fx) * a + fx * b) + fy * ((1.0 - fx) * c + fx * d)
    }
}

impl SourceGrid {
    /// The bilinear stencil at latitude `lat` and longitude `lon` (degrees).
    /// Rows outside the grid repeat its first or last row; columns wrap.
    pub fn stencil(&self, lat: f64, lon: f64) -> Stencil {
        let y = (lat - self.lat0) / self.dlat;
        let x = (lon - self.lon0) / self.dlon;
        let (iy, ix) = (y.floor(), x.floor());
        let (fy, fx) = (y - iy, x - ix);
        let last = self.rows as i64 - 1;
        let r0 = (iy as i64).clamp(0, last) as usize;
        let r1 = (iy as i64 + 1).clamp(0, last) as usize;
        let cols = self.cols as i64;
        let c0 = (ix as i64).rem_euclid(cols) as usize;
        let c1 = (ix as i64 + 1).rem_euclid(cols) as usize;
        let n = self.cols;
        Stencil {
            index: [r0 * n + c0, r0 * n + c1, r1 * n + c0, r1 * n + c1],
            fy,
            fx,
        }
    }

    /// Whether every point of `s` had a value in the source.
    pub fn all_have(&self, s: &Stencil) -> bool {
        self.has
            .as_ref()
            .is_none_or(|has| s.index.iter().all(|&i| has[i]))
    }

    /// The latitude of row `i` in radians and its cosine, exactly 0 at a
    /// pole, by the core library's deterministic `sin` and `cos`.
    fn row_geometry(&self) -> Vec<(f64, f64)> {
        (0..self.rows)
            .map(|i| {
                let lat = self.lat0 + i as f64 * self.dlat;
                let cos = if lat.abs() == 90.0 {
                    0.0
                } else {
                    detmath::cos(lat * DEG)
                };
                (lat * DEG, cos)
            })
            .collect()
    }

    /// Gives every point without a value (see [`SourceGrid::has`]) the
    /// values, in every channel, of the nearest point that has one: nearest
    /// by great circle distance, ties broken by the lower row, then the
    /// lower column. [`SourceGrid::has`] is unchanged. Fails when no point
    /// has a value. `threads` only splits the search; the result does not
    /// depend on it.
    ///
    /// Distances are compared as the haversine `sin^2(dlat / 2) +
    /// cos(lat1) cos(lat2) sin^2(dlon / 2)`, which orders as the great
    /// circle distance, computed from the differences of row and column
    /// indices (the shorter way around in longitude), so that points
    /// equally far by symmetry of the grid compare exactly equal and the
    /// tie rule decides. A k-d tree over unit vectors finds the candidates.
    pub fn fill_nearest(&mut self, threads: usize) -> Result<(), SourceError> {
        let Some(has) = &self.has else {
            return Ok(());
        };
        let n = self.cols;
        let rows = self.row_geometry();
        let lon = |j: usize| (self.lon0 + j as f64 * self.dlon) * DEG;
        let unit = |p: usize| {
            let (lat, cl) = rows[p / n];
            let l = lon(p % n);
            [
                cl * detmath::cos(l),
                cl * detmath::sin(l),
                detmath::sin(lat),
            ]
        };
        let mut items: Vec<([f64; 3], u32)> = Vec::new();
        let mut missing: Vec<u32> = Vec::new();
        for (p, &h) in has.iter().enumerate() {
            if h {
                items.push((unit(p), p as u32));
            } else {
                missing.push(p as u32);
            }
        }
        if missing.is_empty() {
            return Ok(());
        }
        if items.is_empty() {
            return Err(SourceError("no point of the source has a value".into()));
        }
        build(&mut items, 0);
        let metric = Haversine {
            rows: &rows,
            cols: n,
            dlat: self.dlat.abs() * DEG,
            dlon: self.dlon.abs() * DEG,
        };
        let threads = threads.clamp(1, missing.len());
        let per = missing.len().div_ceil(threads);
        let nearest: Vec<u32> = std::thread::scope(|s| {
            let handles: Vec<_> = missing
                .chunks(per)
                .map(|chunk| {
                    let (items, metric, unit) = (&items, &metric, &unit);
                    s.spawn(move || {
                        chunk
                            .iter()
                            .map(|&p| {
                                let mut best = (f64::INFINITY, u32::MAX);
                                query(items, 0, &unit(p as usize), p, metric, &mut best);
                                best.1
                            })
                            .collect::<Vec<_>>()
                    })
                })
                .collect();
            handles
                .into_iter()
                .flat_map(|h| h.join().expect("a fill thread does not panic"))
                .collect()
        });
        for ch in &mut self.channels {
            for (&p, &from) in missing.iter().zip(&nearest) {
                ch[p as usize] = ch[from as usize];
            }
        }
        Ok(())
    }
}

/// Radians per degree.
const DEG: f64 = PI / 180.0;

/// The haversine between two points of a source grid, from their indices.
struct Haversine<'a> {
    rows: &'a [(f64, f64)],
    cols: usize,
    dlat: f64,
    dlon: f64,
}

impl Haversine<'_> {
    fn between(&self, p: u32, q: u32) -> f64 {
        let (p, q) = (p as usize, q as usize);
        let (pi, pj) = (p / self.cols, p % self.cols);
        let (qi, qj) = (q / self.cols, q % self.cols);
        let di = pi.abs_diff(qi);
        let dj = pj.abs_diff(qj);
        let dj = dj.min(self.cols - dj);
        let sl = detmath::sin(di as f64 * self.dlat / 2.0);
        let so = detmath::sin(dj as f64 * self.dlon / 2.0);
        sl * sl + self.rows[pi].1 * self.rows[qi].1 * (so * so)
    }
}

/// Points per leaf of the nearest point tree.
const LEAF: usize = 8;

fn axis_order(a: &([f64; 3], u32), b: &([f64; 3], u32), axis: usize) -> Ordering {
    a.0[axis].total_cmp(&b.0[axis]).then(a.1.cmp(&b.1))
}

/// Arranges `items` as an implicit k-d tree: the median by the axis of
/// `depth` in the middle, smaller before, larger after, recursively.
fn build(items: &mut [([f64; 3], u32)], depth: usize) {
    if items.len() <= LEAF {
        return;
    }
    let axis = depth % 3;
    let mid = items.len() / 2;
    items.select_nth_unstable_by(mid, |a, b| axis_order(a, b, axis));
    let (lo, rest) = items.split_at_mut(mid);
    build(lo, depth + 1);
    build(&mut rest[1..], depth + 1);
}

fn consider(item: &([f64; 3], u32), p: u32, metric: &Haversine<'_>, best: &mut (f64, u32)) {
    let h = metric.between(p, item.1);
    if h < best.0 || (h == best.0 && item.1 < best.1) {
        *best = (h, item.1);
    }
}

/// The point of the tree `items` nearest point `p` (unit vector `q`): the
/// smallest haversine, the lowest index among equals.
fn query(
    items: &[([f64; 3], u32)],
    depth: usize,
    q: &[f64; 3],
    p: u32,
    metric: &Haversine<'_>,
    best: &mut (f64, u32),
) {
    if items.len() <= LEAF {
        for it in items {
            consider(it, p, metric, best);
        }
        return;
    }
    let axis = depth % 3;
    let mid = items.len() / 2;
    let m = &items[mid];
    consider(m, p, metric, best);
    let diff = q[axis] - m.0[axis];
    let (lo, hi) = (&items[..mid], &items[mid + 1..]);
    let (near, far) = if diff < 0.0 { (lo, hi) } else { (hi, lo) };
    query(near, depth + 1, q, p, metric, best);
    // The squared chord is 4 times the haversine. The margin covers the
    // rounding of both, so equal distances are always searched and ties go
    // to the lowest index.
    if diff * diff <= 4.0 * best.0 * (1.0 + 1e-9) + 1e-12 {
        query(far, depth + 1, q, p, metric, best);
    }
}

/// A region of latitude and longitude, degrees: `--box LAT_MIN,LAT_MAX,
/// LON_MIN,LON_MAX`. Longitudes may be given east of 180 (0 to 360) or west
/// of 0 (-180 to 180); the box runs east from `lon_min` to `lon_max`.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Region {
    /// Southern edge.
    pub lat_min: f64,
    /// Northern edge.
    pub lat_max: f64,
    /// Western edge.
    pub lon_min: f64,
    /// Eastern edge.
    pub lon_max: f64,
}

impl Region {
    /// Parses `LAT_MIN,LAT_MAX,LON_MIN,LON_MAX`.
    pub fn parse(s: &str) -> Result<Region, SourceError> {
        let bad = || {
            SourceError(format!(
                "--box: {s}: expected LAT_MIN,LAT_MAX,LON_MIN,LON_MAX"
            ))
        };
        let v: Vec<f64> = s
            .split(',')
            .map(|p| p.trim().parse::<f64>())
            .collect::<Result<_, _>>()
            .map_err(|_| bad())?;
        let [lat_min, lat_max, lon_min, lon_max] = v[..] else {
            return Err(bad());
        };
        if !v.iter().all(|x| x.is_finite()) || lat_min > lat_max || lon_min > lon_max {
            return Err(bad());
        }
        Ok(Region {
            lat_min,
            lat_max,
            lon_min,
            lon_max,
        })
    }

    /// Whether tile `(row, col)` of `level` on `grid` touches the region
    /// (edges included).
    pub fn touches(&self, grid: &Grid, level: u8, row: u32, col: u32) -> bool {
        let s = 180.0 / f64::from(grid.rows()) * f64::from(1u32 << level);
        let t = f64::from(grid.tile_size()) * s;
        let north = 90.0 - f64::from(row) * t;
        let south = north - t;
        if south > self.lat_max || north < self.lat_min {
            return false;
        }
        if self.lon_max - self.lon_min >= 360.0 {
            return true;
        }
        let west = -180.0 + f64::from(col) * t;
        let east = west + t;
        (-2..=2).any(|k| {
            let shift = 360.0 * f64::from(k);
            west <= self.lon_max + shift && east >= self.lon_min + shift
        })
    }
}

/// The tile `(row, col)` of `kind`'s base level on `grid`, resampled from
/// `src` (module documentation). `src` holds the kind's channels before its
/// valid channel, in order.
pub fn cut_tile(grid: &Grid, kind: &Kind, src: &SourceGrid, row: u32, col: u32) -> Tile {
    let level = grid.base_level(kind.base_level);
    let nch = kind.channels.len();
    let mut values = vec![0i32; nch * TILE_SAMPLES];
    let (data_rows, wrap) = (grid.data_rows(level), grid.wrap_cols(level).max(1));
    for i in 0..TILE_SIZE {
        let r = (row * TILE_SIZE + i).min(data_rows - 1);
        for j in 0..TILE_SIZE {
            let c = (col * TILE_SIZE + j) % wrap;
            let (lat, lon) = grid.center(level, r, c);
            let s = src.stencil(lat * 180.0 / PI, lon * 180.0 / PI);
            let at = (i * TILE_SIZE + j) as usize;
            for (ch, channel) in kind.channels.iter().enumerate() {
                values[ch * TILE_SAMPLES + at] = if kind.valid == Some(ch) {
                    if src.all_have(&s) {
                        VALID
                    } else {
                        0
                    }
                } else {
                    channel.from_si(s.apply(&src.channels[ch]))
                };
            }
        }
    }
    let key = TileKey {
        kind: kind.id,
        level,
        row,
        col,
    };
    Tile::from_values(key, &values).expect("values are saturated to their channels")
}

/// Writes the base level tiles of `kind` on `grid` resampled from `src`:
/// every one, or only those touching `region`. Tiles already on disk with
/// the right bytes are not written again. Returns tiles written and already
/// present.
pub fn cut(
    out: &Path,
    grid: Grid,
    kind: &Kind,
    src: &SourceGrid,
    region: Option<&Region>,
    threads: usize,
) -> Result<(u64, u64), SourceError> {
    let want = kind.channels.len() - usize::from(kind.valid.is_some());
    if src.channels.len() != want {
        return Err(SourceError(format!(
            "{}: the source has {} channels, the kind {want}",
            kind.name,
            src.channels.len()
        )));
    }
    let level = grid.base_level(kind.base_level);
    Ok(write_base_tiles(
        out,
        grid,
        kind,
        threads,
        |row, col| region.is_none_or(|b| b.touches(&grid, level, row, col)),
        |row, col| cut_tile(&grid, kind, src, row, col),
    )?)
}

/// Checks that a value read from a file is `want`, to a relative tolerance
/// of `1e-6` (an attribute may be stored in single precision).
pub fn require_close(what: &str, got: f64, want: f64) -> Result<(), SourceError> {
    if (got - want).abs() <= want.abs() * 1e-6 {
        Ok(())
    } else {
        Err(SourceError(format!("{what} is {got}, expected {want}")))
    }
}

/// HDF5 helpers for the NetCDF4 readers.
pub(crate) mod nc {
    use super::{require_close, SourceError};

    /// The dataset `name` of `file`, required to have `shape`.
    pub fn dataset(
        file: &hdf5::File,
        name: &str,
        shape: &[usize],
    ) -> Result<hdf5::Dataset, SourceError> {
        let ds = file
            .dataset(name)
            .map_err(|e| SourceError(format!("{name}: {e}")))?;
        if ds.shape() != shape {
            return Err(SourceError(format!(
                "{name}: shape {:?}, expected {shape:?}",
                ds.shape()
            )));
        }
        Ok(ds)
    }

    /// Requires the coordinate variable `name` to have `len` values, of
    /// `f64` when `double` (any float type otherwise), running from `first`
    /// to `last` within `tol` degrees.
    pub fn coordinate(
        file: &hdf5::File,
        name: &str,
        len: usize,
        double: bool,
        first: f64,
        last: f64,
        tol: f64,
    ) -> Result<(), SourceError> {
        let ds = dataset(file, name, &[len])?;
        let ty = ds.dtype()?;
        let ok = if double {
            ty.is::<f64>()
        } else {
            ty.is::<f64>() || ty.is::<f32>()
        };
        if !ok {
            return Err(SourceError(format!(
                "{name}: not a {} float",
                if double { "64-bit" } else { "32 or 64-bit" }
            )));
        }
        let a = ds.read_slice_1d::<f64, _>(0..1)?[0];
        let b = ds.read_slice_1d::<f64, _>(len - 1..len)?[0];
        if (a - first).abs() > tol || (b - last).abs() > tol {
            return Err(SourceError(format!(
                "{name}: runs from {a} to {b}, expected {first} to {last}"
            )));
        }
        Ok(())
    }

    /// The numeric attribute `name` of `loc` as `f64`. NetCDF writes a
    /// numeric attribute as an array of one element, plain HDF5 as a scalar;
    /// both are read. An attribute of any other shape is an error.
    pub fn attr(loc: &hdf5::Location, name: &str) -> Result<f64, SourceError> {
        let fail = |e: String| SourceError(format!("attribute {name}: {e}"));
        let a = loc.attr(name).map_err(|e| fail(e.to_string()))?;
        if a.ndim() == 0 {
            return a.read_scalar::<f64>().map_err(|e| fail(e.to_string()));
        }
        let v = a.read_raw::<f64>().map_err(|e| fail(e.to_string()))?;
        match v.as_slice() {
            [x] => Ok(*x),
            _ => Err(fail(format!("{} values, expected one", v.len()))),
        }
    }

    /// Requires the numeric attribute `name` of `loc` to be `want`.
    pub fn require_attr(
        loc: &hdf5::Location,
        what: &str,
        name: &str,
        want: f64,
    ) -> Result<(), SourceError> {
        require_close(&format!("{what}: {name}"), attr(loc, name)?, want)
    }

    /// Requires the numeric attribute `name` of `loc` to be `want` to a
    /// relative `1e-12`: a double that must be exact, such as an ellipsoid's
    /// constants (GRS80 and WGS84 differ by 5e-9 in inverse flattening).
    pub fn require_attr_exact(
        loc: &hdf5::Location,
        what: &str,
        name: &str,
        want: f64,
    ) -> Result<(), SourceError> {
        let got = attr(loc, name)?;
        if (got - want).abs() <= want.abs() * 1e-12 {
            Ok(())
        } else {
            Err(SourceError(format!(
                "{what}: {name} is {got}, expected {want}"
            )))
        }
    }

    /// Requires the attribute `name` of `loc`, when present, to be `want`.
    pub fn require_attr_if_any(
        loc: &hdf5::Location,
        what: &str,
        name: &str,
        want: f64,
    ) -> Result<(), SourceError> {
        if loc.attr_names()?.iter().any(|n| n == name) {
            require_attr(loc, what, name, want)?;
        }
        Ok(())
    }

    /// Rows `start..start + count` of the two-dimensional dataset `ds`, all
    /// columns, row after row.
    pub fn rows<T: hdf5::H5Type + Copy>(
        ds: &hdf5::Dataset,
        start: usize,
        count: usize,
    ) -> Result<Vec<T>, SourceError> {
        let a = ds.read_slice_2d::<T, _>((start..start + count, ..))?;
        Ok(a.as_standard_layout().iter().copied().collect())
    }
}
