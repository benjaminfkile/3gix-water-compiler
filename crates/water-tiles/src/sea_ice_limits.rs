//! The sea ice limits (`3GSL`, version 1): the two latitudes outside which
//! sea ice can occur (W11 brief item 3).
//!
//! From a cut of coarse kind 5 ([`crate::coarse::SEA_ICE`]): over every
//! base level sample that is valid (valid channel at least one half) and
//! whose fitted amount is positive at some time of the year ([`peak`]
//! above 0, the ice module's presence rule), the lowest latitude north of
//! the equator and the highest south of it, each moved one base level
//! sample toward the equator ([`SeaIceLimits::from_tiles`]). A hemisphere
//! with no such sample gets a limit past its pole (`pi` or `-pi`), so
//! every latitude of it lies inside. The ice module compiles the file in;
//! `water-tiler sea-ice-limits` writes it.
//!
//! # Layout
//!
//! 24 bytes, little endian: the magic `3GSL`, the version (u16, 1), two
//! bytes of zero, the north limit (f64, radians), the south limit (f64,
//! radians, signed: negative south of the equator).

use crate::coarse::{sea_ice as channel, TileKey, SEA_ICE};
use crate::{Grid, Tile};

/// The magic of a limits file.
pub const MAGIC: [u8; 4] = *b"3GSL";

/// The version this crate writes and reads.
pub const VERSION: u16 = 1;

/// Bytes of a limits file.
pub const LEN: usize = 24;

/// The most the fitted amount reaches in the year, at most, from the
/// yearly terms `(mean, a1, b1, a2, b2)`: `mean + sqrt(a1^2 + b1^2) +
/// sqrt(a2^2 + b2^2)`. Sea ice is present where it is above 0.
pub fn peak(mean: f64, a1: f64, b1: f64, a2: f64, b2: f64) -> f64 {
    mean + (a1 * a1 + b1 * b1).sqrt() + (a2 * a2 + b2 * b2).sqrt()
}

/// The two latitudes outside which sea ice can occur, radians.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct SeaIceLimits {
    /// The north limit: no sea ice south of it in the north.
    pub north: f64,
    /// The south limit (negative): no sea ice north of it in the south.
    pub south: f64,
}

impl SeaIceLimits {
    /// Whether the latitudes `lat0` to `lat1` (radians) lie strictly
    /// between the two limits.
    pub fn holds(&self, lat0: f64, lat1: f64) -> bool {
        lat0 > self.south && lat1 < self.north
    }

    /// The limits of the base level tiles of kind 5 on `grid`, read by
    /// `tile` (every tile of the base level, in row then column order).
    pub fn from_tiles(
        grid: &Grid,
        mut tile: impl FnMut(TileKey) -> Result<Tile, String>,
    ) -> Result<SeaIceLimits, String> {
        let level = grid.base_level(SEA_ICE.base_level);
        let size = grid.tile_size();
        let data_rows = grid.data_rows(level);
        let wrap = grid.wrap_cols(level);
        let (mut north, mut south) = (f64::INFINITY, f64::NEG_INFINITY);
        for row in 0..grid.tile_rows(level) {
            for col in 0..grid.tile_cols(level) {
                let key = TileKey {
                    kind: SEA_ICE.id,
                    level,
                    row,
                    col,
                };
                let t = tile(key)?;
                for i in 0..size {
                    let r = row * size + i;
                    if r >= data_rows {
                        break;
                    }
                    let (lat, _) = grid.center(level, r, 0);
                    for j in 0..size {
                        if col * size + j >= wrap {
                            break;
                        }
                        let k = (i * size + j) as usize;
                        if t.si(channel::VALID, k) < 0.5 {
                            continue;
                        }
                        let g = |ch| t.si(ch, k);
                        let p = peak(
                            g(channel::MEAN),
                            g(channel::A1),
                            g(channel::B1),
                            g(channel::A2),
                            g(channel::B2),
                        );
                        if p <= 0.0 {
                            continue;
                        }
                        if lat >= 0.0 {
                            north = north.min(lat);
                        }
                        if lat <= 0.0 {
                            south = south.max(lat);
                        }
                    }
                }
            }
        }
        let s = grid.spacing(level);
        Ok(SeaIceLimits {
            north: if north.is_finite() {
                north - s
            } else {
                core::f64::consts::PI
            },
            south: if south.is_finite() {
                south + s
            } else {
                -core::f64::consts::PI
            },
        })
    }

    /// The bytes of the limits ([`LEN`] of them).
    pub fn encode(&self) -> Vec<u8> {
        let mut b = Vec::with_capacity(LEN);
        b.extend_from_slice(&MAGIC);
        b.extend_from_slice(&VERSION.to_le_bytes());
        b.extend_from_slice(&[0, 0]);
        b.extend_from_slice(&self.north.to_le_bytes());
        b.extend_from_slice(&self.south.to_le_bytes());
        b
    }

    /// The limits of `bytes`.
    pub fn decode(bytes: &[u8]) -> Result<SeaIceLimits, String> {
        if bytes.len() != LEN
            || bytes[..4] != MAGIC
            || u16::from_le_bytes([bytes[4], bytes[5]]) != VERSION
            || bytes[6..8] != [0, 0]
        {
            return Err("not a sea ice limits file".into());
        }
        let f = |o: usize| {
            let mut a = [0u8; 8];
            a.copy_from_slice(&bytes[o..o + 8]);
            f64::from_le_bytes(a)
        };
        let (north, south) = (f(8), f(16));
        if north.is_nan() || south.is_nan() {
            return Err("a sea ice limit is not a number".into());
        }
        Ok(SeaIceLimits { north, south })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trip() {
        let l = SeaIceLimits {
            north: 0.75,
            south: -0.5,
        };
        let b = l.encode();
        assert_eq!(b.len(), LEN);
        assert_eq!(SeaIceLimits::decode(&b).unwrap(), l);
        assert!(SeaIceLimits::decode(&b[1..]).is_err());
        assert!(l.holds(-0.4, 0.7));
        assert!(!l.holds(-0.5, 0.7));
        assert!(!l.holds(-0.4, 0.75));
    }
}
