//! Which fine tiles are stored: the state map (W2a2 brief item 1).
//!
//! Most of the fine grid is all dry land or all open ocean. A fine tile of
//! levels 0 to [`FINE_LEVELS`]` - 1` whose samples are all the same of those
//! two is never stored; the state map says which tiles are, and what the
//! others hold. A module may only ask for tiles the source manifest lists
//! (`client-compute.md` section 5.2) and cannot see the manifest, so a
//! module compiles the map of the cut it reads into itself: the tiler writes
//! it as `tiles/fine/state.3gwm` but does not list it in the manifest or
//! upload it, and the water module carries a copy (its
//! `data/fine-state.3gwm`). A new cut is a new module version.
//!
//! # States
//!
//! Two bits per level 0 tile ([`TileState`]): 0 all dry (every sample class
//! 0, fraction 0, surface 0, depth 0), 1 all ocean (every sample class 1,
//! fraction 255, surface 0, depth 0), 2 stored, 3 coarse (W3a brief item
//! 2): the tile is not stored and what is there is what level
//! [`FINE_LEVELS`] says, as on the smooth inside of an ice sheet. A tile of
//! levels 1 to 3 is all dry, all ocean, or coarse when its four children
//! are and agree, and stored otherwise; the map answers that from level 0
//! ([`StateMap::state`]). Every tile of level [`FINE_LEVELS`] and up is
//! stored.
//!
//! Version 2 added the coarse state; version 1 is no longer read.
//!
//! # Bytes
//!
//! One zstd frame at [`ZSTD_LEVEL`] of:
//!
//! | Offset | Size | Field |
//! |---|---|---|
//! | 0 | 4 | magic `3GWM` |
//! | 4 | 2 | version, `u16` LE, 2 |
//! | 6 | 2 | reserved, 0 |
//! | 8 | 4 | level 0 tile rows, `u32` LE |
//! | 12 | 4 | level 0 tile columns, `u32` LE |
//! | 16 | ceil(rows cols / 4) | the states, row after row from the north, west first, four to a byte, least significant bits first; unused bits 0 |
//!
//! The map's shape gives its grid: level 0 tiles of
//! [`FINE_TILE_SIZE`] samples, so `rows * 960` by `cols * 960` samples
//! ([`StateMap::grid`]). The full fine grid has 720 by 1440; a smaller test
//! grid of the same layout has fewer.

use crate::coarse::{decompress_max, TileError, ZSTD_LEVEL};
use crate::fine::{FineKey, FINE_BIT, FINE_LEVELS, FINE_TILE_SIZE};
use crate::grid::Grid;

/// The four magic bytes of a state map: `3GWM` in ASCII.
pub const MAGIC: [u8; 4] = *b"3GWM";

/// The state map version this crate reads and writes.
pub const VERSION: u16 = 2;

/// Length of the header in bytes.
pub const HEADER_LEN: usize = 16;

/// An id for the state map where tools name it beside tiles (it is in no
/// source manifest): `(1 << 63) | (0xFF << 48)`. No fine tile has level
/// 255, so it never collides with one.
pub const STATE_ID: u64 = FINE_BIT | (0xFF << 48);

/// What a fine tile holds (module documentation, states).
#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum TileState {
    /// Every sample is dry: class 0, fraction 0, surface 0, depth 0. Not
    /// stored.
    Dry = 0,
    /// Every sample is open ocean: class 1, fraction 255, surface 0, depth
    /// 0. Not stored.
    Ocean = 1,
    /// The tile is stored.
    Stored = 2,
    /// The tile is not stored: its values are those of level
    /// [`FINE_LEVELS`] there.
    Coarse = 3,
}

impl TileState {
    /// The state of its two bit code, or `None` above 3.
    pub const fn from_code(code: u8) -> Option<TileState> {
        match code {
            0 => Some(TileState::Dry),
            1 => Some(TileState::Ocean),
            2 => Some(TileState::Stored),
            3 => Some(TileState::Coarse),
            _ => None,
        }
    }

    /// Its two bit code.
    pub const fn code(self) -> u8 {
        self as u8
    }

    /// The state of a parent from those of its children: the children's
    /// one uniform state when they agree, else stored.
    pub fn parent(children: &[TileState]) -> TileState {
        match children.first() {
            Some(&s) if s != TileState::Stored && children.iter().all(|&c| c == s) => s,
            _ => TileState::Stored,
        }
    }
}

/// Which fine tiles of a pyramid are stored (module documentation).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StateMap {
    grid: Grid,
    /// Tile rows and columns and states of levels 0 to 3, finest first.
    levels: Vec<(u32, u32, Vec<TileState>)>,
}

impl StateMap {
    /// The map whose level 0 tiles, row by row from the north, are `level0`
    /// on a grid of `rows` by `cols` level 0 tiles, or `None` unless
    /// `level0` has `rows * cols` states and the shape is a fine grid
    /// (`cols = 2 rows`).
    pub fn new(rows: u32, cols: u32, level0: Vec<TileState>) -> Option<StateMap> {
        let grid = Grid::with_tile_size(
            rows.checked_mul(FINE_TILE_SIZE)?,
            cols.checked_mul(FINE_TILE_SIZE)?,
            FINE_TILE_SIZE,
        )?;
        if level0.len() as u64 != u64::from(rows) * u64::from(cols)
            || (grid.tile_rows(0), grid.tile_cols(0)) != (rows, cols)
        {
            return None;
        }
        let mut levels = vec![(rows, cols, level0)];
        for level in 1..FINE_LEVELS.min(grid.top_level() + 1) {
            let (pr, pc, below) = levels.last().expect("level 0 is there");
            let (pr, pc) = (*pr, *pc);
            let (r, c) = (grid.tile_rows(level), grid.tile_cols(level));
            let mut states = Vec::with_capacity(r as usize * c as usize);
            for row in 0..r {
                for col in 0..c {
                    let mut kids = Vec::with_capacity(4);
                    for k in 0..4 {
                        let (kr, kc) = (2 * row + k / 2, 2 * col + k % 2);
                        if kr < pr && kc < pc {
                            kids.push(below[kr as usize * pc as usize + kc as usize]);
                        }
                    }
                    states.push(TileState::parent(&kids));
                }
            }
            levels.push((r, c, states));
        }
        Some(StateMap { grid, levels })
    }

    /// A map of `grid` (a fine grid of tiles of [`FINE_TILE_SIZE`]) whose
    /// every level 0 tile has state `s`.
    pub fn uniform(grid: &Grid, s: TileState) -> StateMap {
        let (rows, cols) = (grid.tile_rows(0), grid.tile_cols(0));
        StateMap::new(rows, cols, vec![s; rows as usize * cols as usize])
            .expect("a fine grid's shape")
    }

    /// The grid the map is of: level 0 tiles of [`FINE_TILE_SIZE`] samples.
    pub fn grid(&self) -> &Grid {
        &self.grid
    }

    /// The state of tile `(row, col)` of `level`: from the map on levels 0
    /// to 3, [`TileState::Stored`] on level 4 and up and outside the grid.
    pub fn state(&self, level: u8, row: u32, col: u32) -> TileState {
        match self.levels.get(level as usize) {
            Some((r, c, s)) if row < *r && col < *c => s[row as usize * *c as usize + col as usize],
            _ => TileState::Stored,
        }
    }

    /// The state of the fine tile `key`.
    pub fn state_of(&self, key: FineKey) -> TileState {
        self.state(key.level, key.row, key.col)
    }

    /// The level 0 states, row by row from the north.
    pub fn level0(&self) -> &[TileState] {
        &self.levels[0].2
    }

    /// Level 0 tiles of each state: dry, ocean, stored, coarse.
    pub fn level0_counts(&self) -> [u64; 4] {
        let mut n = [0u64; 4];
        for &s in self.level0() {
            n[s as usize] += 1;
        }
        n
    }

    /// The bytes before compression (module documentation).
    pub fn raw_bytes(&self) -> Vec<u8> {
        let (rows, cols, states) = &self.levels[0];
        let mut out = Vec::with_capacity(HEADER_LEN + states.len().div_ceil(4));
        out.extend_from_slice(&MAGIC);
        out.extend_from_slice(&VERSION.to_le_bytes());
        out.extend_from_slice(&[0, 0]);
        out.extend_from_slice(&rows.to_le_bytes());
        out.extend_from_slice(&cols.to_le_bytes());
        for four in states.chunks(4) {
            let mut b = 0u8;
            for (k, s) in four.iter().enumerate() {
                b |= s.code() << (2 * k);
            }
            out.push(b);
        }
        out
    }

    /// The bytes the hub stores: [`StateMap::raw_bytes`] as one zstd frame
    /// at [`ZSTD_LEVEL`].
    pub fn encode(&self) -> Vec<u8> {
        zstd::bulk::compress(&self.raw_bytes(), ZSTD_LEVEL)
            .expect("in-memory zstd compression of a bounded block does not fail")
    }

    /// Decodes a map from its bytes: exactly one zstd frame, the magic, the
    /// version, a reserved 0, a fine grid's shape, and exactly the states'
    /// bytes, with no bits past the last tile.
    pub fn decode(bytes: &[u8]) -> Result<StateMap, TileError> {
        let bad = |what: &str| TileError::Compression(format!("state map: {what}"));
        // The full fine grid's map is the largest there is.
        let max = HEADER_LEN + (720 * 1440usize).div_ceil(4);
        let raw = decompress_max(bytes, max)?;
        if raw.len() < HEADER_LEN {
            return Err(bad("shorter than its header"));
        }
        let magic: [u8; 4] = raw[0..4].try_into().expect("4 bytes");
        if magic != MAGIC {
            return Err(TileError::BadMagic(magic));
        }
        let version = u16::from_le_bytes([raw[4], raw[5]]);
        if version != VERSION || raw[6] != 0 || raw[7] != 0 {
            return Err(TileError::BadVersion(version));
        }
        let rows = u32::from_le_bytes(raw[8..12].try_into().expect("4 bytes"));
        let cols = u32::from_le_bytes(raw[12..16].try_into().expect("4 bytes"));
        let n = rows as usize * cols as usize;
        let body = &raw[HEADER_LEN..];
        if body.len() != n.div_ceil(4) {
            return Err(bad("length does not match its shape"));
        }
        let mut states = Vec::with_capacity(n);
        for i in 0..body.len() * 4 {
            let code = (body[i / 4] >> (2 * (i % 4))) & 3;
            if i >= n {
                if code != 0 {
                    return Err(bad("bits past the last tile"));
                }
                continue;
            }
            states.push(TileState::from_code(code).ok_or_else(|| bad("state code"))?);
        }
        StateMap::new(rows, cols, states).ok_or_else(|| bad("not a fine grid's shape"))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn levels_follow_level0_and_round_trip() {
        use TileState::*;
        // 8 by 16 level 0 tiles: one stored tile, one ocean quarter.
        let (rows, cols) = (8u32, 16u32);
        let mut s = vec![Dry; 128];
        for r in 0..4 {
            for c in 8..12 {
                s[r * 16 + c] = Ocean;
            }
        }
        s[5 * 16 + 3] = Stored;
        let m = StateMap::new(rows, cols, s).unwrap();
        assert_eq!(m.grid().tile_rows(0), 8);
        assert_eq!(m.state(0, 5, 3), Stored);
        assert_eq!(m.state(0, 5, 2), Dry);
        assert_eq!(m.state(1, 2, 1), Stored);
        assert_eq!(m.state(1, 0, 4), Ocean);
        assert_eq!(m.state(2, 0, 2), Ocean);
        assert_eq!(m.state(2, 1, 0), Stored);
        assert_eq!(m.state(2, 1, 3), Dry);
        assert_eq!(m.state(3, 0, 1), Stored);
        assert_eq!(m.state(3, 0, 0), Stored);
        assert_eq!(m.state(4, 0, 0), Stored);
        assert_eq!(m.level0_counts(), [111, 16, 1, 0]);
        let bytes = m.encode();
        assert_eq!(bytes, m.encode());
        assert_eq!(StateMap::decode(&bytes).unwrap(), m);
        let mut raw = m.raw_bytes();
        raw[4] = 1;
        let bad = zstd::bulk::compress(&raw, ZSTD_LEVEL).unwrap();
        assert!(StateMap::decode(&bad).is_err());
        let mut raw = m.raw_bytes();
        raw[0] = b'X';
        let bad = zstd::bulk::compress(&raw, ZSTD_LEVEL).unwrap();
        assert!(StateMap::decode(&bad).is_err());
        assert!(StateMap::new(8, 15, vec![Dry; 120]).is_none());
        assert_eq!(FineKey::from_id(STATE_ID).map(|k| k.level), Some(255));
    }

    #[test]
    fn full_grid_map_is_small() {
        let m = StateMap::uniform(&Grid::FINE, TileState::Ocean);
        assert_eq!(*m.grid(), Grid::FINE);
        let bytes = m.encode();
        assert!(bytes.len() < 4096, "{}", bytes.len());
        assert_eq!(StateMap::decode(&bytes).unwrap(), m);
    }

    #[test]
    fn coarse_round_trips_and_parents() {
        use TileState::*;
        // 8 by 16 level 0 tiles: the first 2 by 2 block coarse, the next
        // block three coarse and one stored, one more coarse beside dry.
        let mut s = vec![Dry; 128];
        for (r, c) in [(0, 0), (0, 1), (1, 0), (1, 1), (0, 2), (0, 3), (1, 2)] {
            s[r * 16 + c] = Coarse;
        }
        s[16 + 3] = Stored;
        s[5 * 16 + 5] = Coarse;
        let m = StateMap::new(8, 16, s).unwrap();
        assert_eq!(m.state(0, 0, 0), Coarse);
        assert_eq!(m.state(1, 0, 0), Coarse);
        assert_eq!(m.state(1, 0, 1), Stored);
        assert_eq!(m.state(1, 2, 2), Stored);
        assert_eq!(m.state(2, 0, 0), Stored);
        assert_eq!(m.state(4, 0, 0), Stored);
        assert_eq!(m.level0_counts(), [119, 0, 1, 8]);
        assert_eq!(TileState::parent(&[Coarse; 4]), Coarse);
        assert_eq!(TileState::parent(&[Coarse, Coarse, Coarse, Dry]), Stored);
        let bytes = m.encode();
        assert_eq!(StateMap::decode(&bytes).unwrap(), m);
        assert_eq!(TileState::from_code(3), Some(Coarse));
        assert_eq!(TileState::from_code(4), None);
    }
}
