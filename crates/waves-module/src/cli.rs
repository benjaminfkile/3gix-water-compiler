//! The command line's work: where tiles come from and a tile's summary.
//!
//! Tiles come from a directory `water-tiler` wrote (its `waves` cut and
//! `finish`), at the path it uses, `tiles/{kind}/{level}/{row}/{col}.3gwc`,
//! on the real coarse grid; or from the fixture ([`crate::fixture`]).

use std::path::{Path, PathBuf};

use gx_core::key::ChunkKey;
use gx_core::overlay::{self, agitation_height, agitation_length, Overlay};
use water_tiles::coarse::{Kind, TileKey};

use crate::{compile, fixture, sources, GRID};

/// Where the CLI reads tiles from.
pub enum Store {
    /// A directory of the tiler's layout.
    Dir(PathBuf),
    /// The fixture.
    Fixture,
}

impl Store {
    /// The path of coarse tile `id` under `dir`.
    pub fn path(dir: &Path, id: u64) -> PathBuf {
        let k = TileKey::from_id(id);
        let name = Kind::from_id(k.kind).map_or_else(|_| k.kind.to_string(), |k| k.name.into());
        dir.join("tiles")
            .join(name)
            .join(k.level.to_string())
            .join(k.row.to_string())
            .join(format!("{}.3gwc", k.col))
    }

    /// The encoded tiles `ids`.
    pub fn read(&self, ids: &[u64]) -> Result<Vec<(u64, Vec<u8>)>, String> {
        match self {
            Store::Fixture => Ok(fixture::tiles(ids)),
            Store::Dir(d) => ids
                .iter()
                .map(|&id| {
                    let p = Store::path(d, id);
                    std::fs::read(&p)
                        .map(|b| (id, b))
                        .map_err(|e| format!("{}: {e}", p.display()))
                })
                .collect(),
        }
    }

    /// The answer to `key` in span `span`, from the store's tiles.
    pub fn compile(&self, span: u64, key: &ChunkKey) -> Result<Vec<u8>, String> {
        let frame = fixture::frame();
        let tiles = self.read(&sources(&GRID, &frame, span, key))?;
        compile(
            &GRID,
            &frame,
            span,
            key,
            tiles.iter().map(|(id, b)| (*id, b.as_slice())),
        )
    }
}

/// One line about the answer to surface key `key` in span `span`: covered
/// vertices and the range of the agitation height and length.
pub fn describe(store: &Store, span: u64, key: &ChunkKey) -> Result<String, String> {
    let bytes = store.compile(span, key)?;
    let ChunkKey::Surface(s) = key else {
        return Ok(format!("{key}: {} bytes", bytes.len()));
    };
    let t = match overlay::decode(s, &bytes).map_err(|e| e.to_string())? {
        Overlay::Empty(_) if overlay::ends(&bytes) => {
            return Ok(format!("{key}: {} bytes, empty, flagged ENDS", bytes.len()))
        }
        Overlay::Empty(_) => return Ok(format!("{key}: {} bytes, empty", bytes.len())),
        Overlay::Tile(t) => t,
    };
    let a = t.agitation.as_ref().ok_or("no agitation")?;
    let covered: Vec<usize> = (0..t.coverage.len())
        .filter(|&n| t.coverage[n] > 0)
        .collect();
    let range = |f: &dyn Fn(usize) -> f32| {
        covered
            .iter()
            .map(|&n| f(n))
            .fold((f32::MAX, f32::MIN), |(lo, hi), x| (lo.min(x), hi.max(x)))
    };
    let (h0, h1) = range(&|n| agitation_height(a.height[n]));
    let (l0, l1) = range(&|n| agitation_length(a.length[n]));
    Ok(format!(
        "{key} span {span} (month {}): {} bytes, covered at {:.3} of the vertices, rms height {h0:.3} to {h1:.3} m, length {l0:.1} to {l1:.1} m",
        crate::agitation::month(span) + 1,
        bytes.len(),
        covered.len() as f64 / t.coverage.len() as f64,
    ))
}
