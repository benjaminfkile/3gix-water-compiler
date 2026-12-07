//! A fixed digest over everything this crate computes, coarse and fine
//! tiles.
//!
//! [`digest`] encodes a set of tiles of every kind with fixed contents,
//! decodes them back, samples them at fixed points on two levels, lists the
//! tiles of fixed regions, picks levels for fixed spacings, and hashes
//! every byte, every `f64` bit pattern, and every id that comes out. The
//! native test pins the digest, and `scripts/ci.sh` runs the same function
//! compiled to WebAssembly under Node and requires the same digest
//! (`space-model.md` section 4 item 6, determinism checks). It needs no
//! input, so the check has nothing to disagree about but the code.

use std::collections::BTreeMap;

use gx_core::sha256::{Sha256, DIGEST_LEN};

use crate::coarse::{Kind, Tile, TileKey, KINDS};
use crate::grid::{Grid, TILE_SAMPLES, TILE_SIZE};
use crate::sample::{bilinear, level_for, tiles_for_region};

/// The grid the digest uses: 480 by 960 samples, levels 0 and 1.
pub const GRID: Grid = match Grid::new(480, 960) {
    Some(g) => g,
    None => panic!("the check grid is valid"),
};

/// The stored value of channel `ch` of `kind` at lattice sample `(r, c)` of
/// `level` in the check's tiles: a fixed integer pattern over the channel's
/// whole range, with runs of 0 and 255 in a valid channel.
pub fn pattern(kind: &Kind, level: u8, ch: usize, r: u32, c: u32) -> i32 {
    let ty = kind.channels[ch].ty;
    if kind.valid == Some(ch) {
        return if (r / 3 + c / 5).is_multiple_of(2) {
            0
        } else {
            255
        };
    }
    let span = i64::from(ty.max()) - i64::from(ty.min()) + 1;
    let a = (i64::from(r) * 7919
        + i64::from(c) * 104_729
        + i64::from(level) * 31
        + ch as i64 * 17
        + i64::from(kind.id) * 5)
        % span;
    (a + i64::from(ty.min())) as i32
}

/// Every tile of both levels of [`GRID`] of `kind`, filled with
/// [`pattern`].
pub fn tiles(kind: &Kind) -> BTreeMap<u64, Tile> {
    let mut out = BTreeMap::new();
    for level in GRID.levels() {
        for row in 0..GRID.tile_rows(level) {
            for col in 0..GRID.tile_cols(level) {
                let mut v = Vec::with_capacity(kind.channels.len() * TILE_SAMPLES);
                for ch in 0..kind.channels.len() {
                    for i in 0..TILE_SIZE {
                        for j in 0..TILE_SIZE {
                            v.push(pattern(
                                kind,
                                level,
                                ch,
                                row * TILE_SIZE + i,
                                col * TILE_SIZE + j,
                            ));
                        }
                    }
                }
                let key = TileKey {
                    kind: kind.id,
                    level,
                    row,
                    col,
                };
                let t = Tile::from_values(key, &v).expect("a full tile");
                out.insert(t.id(), t);
            }
        }
    }
    out
}

/// The digest: for every kind, SHA-256 over every tile's encoded bytes in
/// id order, then over the bit patterns of [`bilinear`] at 256 fixed points
/// per level for the first and the last channel, then over the ids
/// [`tiles_for_region`] lists for fixed boxes and the levels [`level_for`]
/// picks. Panics if a tile does not decode to itself.
pub fn digest() -> [u8; DIGEST_LEN] {
    let mut h = Sha256::new();
    let pi = core::f64::consts::PI;
    for kind in KINDS {
        let tiles = tiles(kind);
        let mut decoded = BTreeMap::new();
        for (&id, tile) in &tiles {
            let bytes = tile.encode();
            h.update(&id.to_le_bytes());
            h.update(&(bytes.len() as u64).to_le_bytes());
            h.update(&bytes);
            let back = Tile::decode_id(id, &bytes).expect("the tile decodes");
            assert_eq!(&back, tile, "the tile round trips");
            decoded.insert(id, back);
        }
        drop(tiles);
        let last = kind.channels.len() - 1;
        for level in GRID.levels() {
            for i in 0..16u32 {
                for j in 0..16u32 {
                    // Latitudes from pole to pole and longitudes past both
                    // ends.
                    let lat = (f64::from(i) / 15.0 - 0.5) * pi;
                    let lon = (f64::from(j) / 15.0 - 0.5) * 2.2 * pi + 0.001;
                    for ch in [0, last] {
                        let v = bilinear(&GRID, kind, level, lat, lon, ch, &decoded)
                            .expect("every tile");
                        h.update(&v.to_bits().to_le_bytes());
                    }
                }
            }
            for i in 0..16u32 {
                let lat = (f64::from(i) / 15.0 - 0.5) * pi;
                let lon = (f64::from(i) / 15.0 - 0.5) * 2.4 * pi;
                let span = f64::from(i) * 0.05;
                let ids =
                    tiles_for_region(&GRID, kind, level, lat - span, lat, lon, lon + 2.0 * span);
                h.update(&(ids.len() as u64).to_le_bytes());
                for id in ids {
                    h.update(&id.to_le_bytes());
                }
            }
        }
        for i in 0..12 {
            let spacing = Grid::WATER.spacing(0) * f64::from(i) * 7.3;
            h.update(&[level_for(&Grid::WATER, kind, spacing)]);
        }
    }
    fine_digest(&mut h);
    h.finish()
}

/// The fine part of [`digest`]: four level 0 tiles of the synthetic fine
/// world and the level 1 tile above them, encoded and decoded, the state
/// map of the fine grid with those four stored and the rest all dry,
/// encoded and decoded, the tiles sampled with [`crate::fine::sample`] at
/// fixed points on both levels, then
/// [`crate::fine::tiles_for_region`] and [`crate::fine::level_for`].
fn fine_digest(h: &mut Sha256) {
    use crate::fine::{self, FineKey, FineTile};
    use crate::fixture::fine_tile;
    use crate::state::{StateMap, TileState};
    let keys = [(318, 800), (318, 801), (319, 800), (319, 801)];
    let zeros: Vec<FineTile> = keys.iter().map(|&(r, c)| fine_tile(r, c)).collect();
    let one = fine::coarsen_tile(
        FineKey {
            level: 1,
            row: 159,
            col: 400,
        },
        [&zeros[0], &zeros[1], &zeros[2], &zeros[3]],
    );
    let mut decoded = BTreeMap::new();
    for t in zeros.iter().chain([&one]) {
        let bytes = t.encode();
        h.update(&t.id().to_le_bytes());
        h.update(&(bytes.len() as u64).to_le_bytes());
        h.update(&bytes);
        let back = FineTile::decode_id(t.id(), &bytes).expect("the fine tile decodes");
        assert_eq!(&back, t, "the fine tile round trips");
        decoded.insert(t.id(), back);
    }
    let g = Grid::FINE;
    let mut states = vec![TileState::Dry; g.tile_rows(0) as usize * g.tile_cols(0) as usize];
    for (t, &(r, c)) in zeros.iter().zip(&keys) {
        states[r as usize * g.tile_cols(0) as usize + c as usize] = t.state();
    }
    let map = StateMap::new(g.tile_rows(0), g.tile_cols(0), states).expect("the fine grid");
    let bytes = map.encode();
    h.update(&(bytes.len() as u64).to_le_bytes());
    h.update(&bytes);
    let states = StateMap::decode(&bytes).expect("the state map decodes");
    assert_eq!(states, map, "the state map round trips");
    let d = core::f64::consts::PI / 180.0;
    for level in [0u8, 1] {
        for i in 0..16u32 {
            for j in 0..16u32 {
                let lat = (10.01 + 0.48 * f64::from(i) / 15.0) * d;
                let lon = (20.01 + 0.48 * f64::from(j) / 15.0) * d;
                let s = fine::sample(level, lat, lon, &decoded, &states).expect("every tile");
                h.update(&s.fraction.to_bits().to_le_bytes());
                h.update(&[s.class]);
                h.update(&s.surface.to_bits().to_le_bytes());
                h.update(&s.depth.to_bits().to_le_bytes());
            }
        }
        for i in 0..8u32 {
            let lat = (9.0 + 0.3 * f64::from(i)) * d;
            let lon = (19.0 + 0.3 * f64::from(i)) * d;
            let ids =
                fine::tiles_for_region(&states, level, lat, lat + 0.2 * d, lon, lon + 0.2 * d);
            h.update(&(ids.len() as u64).to_le_bytes());
            for id in ids {
                h.update(&id.to_le_bytes());
            }
        }
    }
    for i in 0..12 {
        h.update(&[fine::level_for(Grid::FINE.spacing(0) * f64::from(i) * 7.3)]);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn digest_is_pinned() {
        let want = include_str!("../../../conformance/tiles-digest.sha256").trim();
        assert_eq!(gx_core::sha256::to_hex(&digest()), want);
    }
}
