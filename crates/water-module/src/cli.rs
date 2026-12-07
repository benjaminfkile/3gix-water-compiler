//! The command line's work (W5 brief item 7): where tiles come from, the
//! key holding a place, a tile's summary, and the tide at a place.
//!
//! Tiles come from a directory `water-tiler` wrote (`synth`, or the real
//! cuts), at the paths it uses: `tiles/{kind}/{level}/{row}/{col}.3gwc`
//! for coarse tiles, `tiles/fine/{level}/{row}/{col}.3gwf` for fine tiles,
//! and `tiles/fine/state.3gwm` for the state map; or from the fixture
//! ([`crate::fixture`]). A directory's grids are its state map's
//! ([`Grids::of_states`]), so a small synthetic grid works as the real one
//! does.

use std::f64::consts::PI;
use std::path::{Path, PathBuf};

use gx_core::key::{ChunkKey, SurfaceKey};
use gx_core::sheet::{Sheet, RHYTHM_SIDE};
use water_tiles::coarse::{Kind, TileKey};
use water_tiles::fine::FineKey;
use water_tiles::state::{StateMap, STATE_ID};

use crate::geodesy::{A, E2};
use crate::sheet::{self, Grids, Levels, Sources};
use crate::{fixture, tide, Frame};

/// Where the CLI reads tiles from.
pub enum Store {
    /// A directory of the tiler's layout.
    Dir(PathBuf),
    /// The fixture on the real grids.
    Fixture,
}

impl Store {
    /// The path of source `id` under `dir`.
    pub fn path(dir: &Path, id: u64) -> PathBuf {
        let t = dir.join("tiles");
        if id == STATE_ID {
            return t.join("fine").join("state.3gwm");
        }
        let (name, level, row, col, ext) = match FineKey::from_id(id) {
            Some(k) => ("fine".to_string(), k.level, k.row, k.col, "3gwf"),
            None => {
                let k = TileKey::from_id(id);
                let name =
                    Kind::from_id(k.kind).map_or_else(|_| k.kind.to_string(), |k| k.name.into());
                (name, k.level, k.row, k.col, "3gwc")
            }
        };
        t.join(name)
            .join(level.to_string())
            .join(row.to_string())
            .join(format!("{col}.{ext}"))
    }

    /// The state map.
    pub fn states(&self) -> Result<StateMap, String> {
        match self {
            Store::Fixture => Ok(fixture::state_map().clone()),
            Store::Dir(d) => {
                let p = Store::path(d, STATE_ID);
                let b = std::fs::read(&p).map_err(|e| format!("{}: {e}", p.display()))?;
                StateMap::decode(&b).map_err(|e| e.to_string())
            }
        }
    }

    /// The grids the store's tiles are on.
    pub fn grids(&self) -> Result<Grids, String> {
        Grids::of_states(&self.states()?).ok_or_else(|| "the state map has no coarse grid".into())
    }

    /// The sources `key` lists, of the stored tiles only.
    pub fn sources(&self, key: &SurfaceKey) -> Result<Vec<u64>, String> {
        let states = self.states()?;
        let grids = Grids::of_states(&states).ok_or("the state map has no coarse grid")?;
        Ok(sheet::sources(&grids, Some(&states), key))
    }

    /// The bytes of the sources with `ids`; a fine tile the directory does
    /// not hold is left out (the state map says what it holds).
    pub fn read(&self, ids: &[u64]) -> Result<Vec<(u64, Vec<u8>)>, String> {
        match self {
            Store::Fixture => Ok(fixture::tiles(ids)),
            Store::Dir(d) => {
                let mut out = Vec::new();
                for &id in ids {
                    let p = Store::path(d, id);
                    match std::fs::read(&p) {
                        Ok(b) => out.push((id, b)),
                        Err(_) if FineKey::from_id(id).is_some() && id != STATE_ID => {}
                        Err(e) => return Err(format!("{}: {e}", p.display())),
                    }
                }
                Ok(out)
            }
        }
    }

    /// The decoded sources of `key`.
    pub fn sources_of(&self, key: &SurfaceKey) -> Result<Sources, String> {
        let tiles = self.read(&self.sources(key)?)?;
        Sources::decode(tiles.iter().map(|(id, b)| (*id, b.as_slice())))
    }

    /// The compiled answer to `key` in the fixture's frame.
    pub fn compile(&self, key: &ChunkKey) -> Result<Vec<u8>, String> {
        let frame = Frame::from_record(&fixture::record()).map_err(|e| e.to_string())?;
        let ids = match key {
            ChunkKey::Surface(s) if s.frame_id == frame.frame_id => self.sources(s)?,
            _ => Vec::new(),
        };
        let tiles = self.read(&ids)?;
        crate::compile(&frame, key, tiles.iter().map(|(id, b)| (*id, b.as_slice())))
    }
}

/// The surface key of `frame_id` at `level` holding the place at geodetic
/// latitude and longitude `lat`, `lon` (radians): the direction of the
/// ellipsoid point there, its cube face, and the tile of its face
/// coordinates.
pub fn key_at(frame_id: u64, lat: f64, lon: f64, level: u8) -> SurfaceKey {
    let (sl, cl) = (lat.sin(), lat.cos());
    let n = A / (1.0 - E2 * sl * sl).sqrt();
    let p = [n * cl * lon.cos(), n * cl * lon.sin(), n * (1.0 - E2) * sl];
    let mut best = (0u8, f64::MIN);
    for face in 0..6u8 {
        let (nn, _, _) = gx_core::surface::face_axes(face);
        let d = p[0] * nn[0] + p[1] * nn[1] + p[2] * nn[2];
        if d > best.1 {
            best = (face, d);
        }
    }
    let (nn, u, v) = gx_core::surface::face_axes(best.0);
    let dot = |a: [f64; 3]| p[0] * a[0] + p[1] * a[1] + p[2] * a[2];
    let (s, t) = (dot(u) / dot(nn), dot(v) / dot(nn));
    let tiles = f64::from(1u32 << level);
    let idx = |c: f64| (((c + 1.0) / 2.0 * tiles).floor().max(0.0) as u32).min((1u32 << level) - 1);
    SurfaceKey {
        frame_id,
        face: best.0,
        level,
        x: idx(s),
        y: idx(t),
    }
}

/// A line of text describing the answer to `key`: presence share, top
/// range, and the rhythm amplitudes at the tile's center.
pub fn describe(store: &Store, key: &ChunkKey) -> Result<String, String> {
    let bytes = store.compile(key)?;
    let ChunkKey::Surface(s) = key else {
        return Ok(format!("{key}: {} bytes (not a surface key)", bytes.len()));
    };
    let sheet = gx_core::sheet::decode(s, &bytes).map_err(|e| e.to_string())?;
    let Sheet::Tile(t) = sheet else {
        return Ok(format!("{key}: empty sheet tile ({} bytes)", bytes.len()));
    };
    let present = t.presence.iter().filter(|&&p| p >= 128).count();
    let (lo, hi) = t
        .top
        .iter()
        .fold((f32::MAX, f32::MIN), |(a, b), &h| (a.min(h), b.max(h)));
    let mut out = format!(
        "{key}: {} bytes, present at {:.3} of the vertices, top {lo:.3} to {hi:.3} m, density {}, refractive index {}, {} rhythms",
        bytes.len(),
        present as f64 / t.presence.len() as f64,
        t.density,
        t.refractive_index,
        t.rhythm_rates.len()
    );
    let c = RHYTHM_SIDE / 2;
    for (k, r) in tide::TABLE.iter().zip(&t.rhythm_terms) {
        let i = c + RHYTHM_SIDE * c;
        let (a, b) = (f64::from(r.cos[i]), f64::from(r.sin[i]));
        out.push_str(&format!(
            "\n  {:>4} {:.4} m",
            k.name,
            (a * a + b * b).sqrt()
        ));
    }
    Ok(out)
}

/// The tide height (meters) at geodetic latitude and longitude `lat`,
/// `lon` (radians) at `unix_seconds`: the terms a level 14 tile's stored
/// vertex there would carry (the same code and level, rounded to `f32` as
/// stored), summed with the core library's rhythm phases.
pub fn tide_at(store: &Store, lat: f64, lon: f64, unix_seconds: f64) -> Result<f64, String> {
    let key = key_at(fixture::FRAME_ID, lat, lon, 14);
    let src = store.sources_of(&key)?;
    let (own, _) = Levels::of(&src.grids, &key);
    let terms = sheet::tide_terms(&src.grids, &src.coarse, own.tides, lat, lon)
        .map_err(|e| e.to_string())?;
    let phases = gx_core::sheet::rhythm_phases(&tide::rates(), unix_seconds);
    let mut h = 0.0;
    for (t, (c, s)) in terms.iter().zip(phases) {
        h += f64::from(t.0 as f32) * c + f64::from(t.1 as f32) * s;
    }
    Ok(h)
}

/// Degrees to radians.
pub fn radians(deg: f64) -> f64 {
    deg * PI / 180.0
}
