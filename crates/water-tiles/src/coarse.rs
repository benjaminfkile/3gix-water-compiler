//! The coarse tile container: one format for every coarse dataset.
//!
//! The coarse tiles of `plan.md` (source tiles): datasets on the 15
//! arcsecond grid of [`crate::grid`], each cut into a pyramid from its own
//! base level. A tile is one source tile in the sense of
//! `client-compute.md` section 5.1: the hub stores its bytes under their
//! SHA-256 and the manifest lists it under its id. Both are private to this
//! crate and the compilers that read it.
//!
//! # Id
//!
//! `(kind << 56) | (level << 48) | (row << 24) | col`, with `row` and `col`
//! the tile's row (from the north) and column (from 180 degrees west) on
//! its level, each below `2^24`. Ids ascend by kind, level, row, column.
//!
//! # Bytes
//!
//! One zstd frame at [`ZSTD_LEVEL`] that decompresses to exactly
//! [`Kind::raw_len`] bytes:
//!
//! | Offset | Size | Field |
//! |---|---|---|
//! | 0 | 4 | magic `3GWC` |
//! | 4 | 2 | version, `u16` LE, 1 |
//! | 6 | 1 | kind, `u8` |
//! | 7 | 1 | level, `u8` |
//! | 8 | 4 | row, `u32` LE |
//! | 12 | 4 | col, `u32` LE |
//! | 16 | | the kind's channels |
//!
//! The channels follow one after the other, planar, each `N x N` values
//! (`N` is [`TILE_SIZE`](crate::grid::TILE_SIZE)), north row first, west
//! column first, little-endian, of the channel's [`ValueType`].
//!
//! # Kinds
//!
//! | Kind | Name | Channels | Base level |
//! |---|---|---|---|
//! | 1 | geoid | 1 x `i16`: geoid height above the ellipsoid, steps of 0.005 m | 3 |
//! | 2 | sea surface | 1 x `i16`: mean sea surface height above the ellipsoid, steps of 0.005 m | 2 |
//! | 3 | tides | 34 x `i16`: for each of the 17 [`CONSTITUENTS`] the in-phase part then the quadrature part, steps of 0.001 m; then 1 x `u8` valid | 4 |
//! | 4 | water optics | 5 x `u16`: chlorophyll in steps of 0.001 mg/m^3 (saturating), diffuse attenuation at 490 nm in steps of 0.0002 per meter, remote sensing reflectance of bands 0, 1, 2 (long to short wavelength) in steps of 0.000002 per steradian; then 1 x `u8` valid | 3 |
//! | 5 | sea ice | 5 x `i16`: the yearly terms of the signed amount, steps of 0.001 m; then 1 x `u8` valid | 5 |
//! | 16 to 27 | waves-01 to waves-12 | the mean waves of one month, January first: 2 x `u16`, significant wave height in steps of 0.001 m and mean wave period in steps of 0.001 s; 2 x `i16`, the east and north parts of the mean direction the waves travel toward in steps of 1/32767; then 1 x `u8` valid | 6 |
//!
//! A valid channel is 255 where the source had a value and 0 where the value
//! was filled in from the nearest sea (the wave kinds: 0 where no value was
//! near, and every other channel 0 there). An unknown kind is an error.
//!
//! The compressed bytes depend on the zstd crate and its bundled C library,
//! which this workspace pins exactly as the core library does
//! (`zstd = "=0.14.0"`, core `docs/determinism.md`), and on the level.

use core::fmt;
use std::io::Read;

use crate::grid::TILE_SAMPLES;

/// The four magic bytes that open a tile: `3GWC` in ASCII.
pub const MAGIC: [u8; 4] = *b"3GWC";

/// The tile version this crate reads and writes.
pub const VERSION: u16 = 1;

/// Length of the tile header in bytes.
pub const HEADER_LEN: usize = 16;

/// The zstd level every tile is compressed at.
pub const ZSTD_LEVEL: i32 = 9;

/// The largest row or column a tile id holds.
pub const MAX_INDEX: u32 = (1 << 24) - 1;

/// The value of a valid channel where the source had a value.
pub const VALID: i32 = 255;

/// The type of one channel's values.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub enum ValueType {
    /// Signed 16 bit, little-endian.
    I16,
    /// Unsigned 16 bit, little-endian.
    U16,
    /// Unsigned 8 bit.
    U8,
}

impl ValueType {
    /// Bytes per value.
    pub const fn size(self) -> usize {
        match self {
            ValueType::I16 | ValueType::U16 => 2,
            ValueType::U8 => 1,
        }
    }

    /// The smallest value.
    pub const fn min(self) -> i32 {
        match self {
            ValueType::I16 => i16::MIN as i32,
            ValueType::U16 | ValueType::U8 => 0,
        }
    }

    /// The largest value.
    pub const fn max(self) -> i32 {
        match self {
            ValueType::I16 => i16::MAX as i32,
            ValueType::U16 => u16::MAX as i32,
            ValueType::U8 => u8::MAX as i32,
        }
    }
}

/// One channel of a kind: its value type and the SI value of one step.
#[derive(Copy, Clone, Debug, PartialEq)]
pub struct Channel {
    /// The type of its values.
    pub ty: ValueType,
    /// The SI value of one unit step: meters for heights, kilograms per
    /// cubic meter for chlorophyll, per meter for attenuation, per
    /// steradian for reflectance, and `1 / 255` for a valid channel (so
    /// valid is 1 where the source had a value).
    pub step: f64,
}

impl Channel {
    /// The SI value of the stored value `raw`: `raw * step`.
    pub fn to_si(&self, raw: i32) -> f64 {
        f64::from(raw) * self.step
    }

    /// The stored value nearest the SI value `x`: `x / step` rounded half
    /// away from zero and saturated to the value type. NaN gives 0.
    pub fn from_si(&self, x: f64) -> i32 {
        let q = x / self.step;
        if q.is_nan() {
            return 0;
        }
        let r = if q >= 0.0 {
            (q + 0.5).floor()
        } else {
            -((-q + 0.5).floor())
        };
        r.clamp(f64::from(self.ty.min()), f64::from(self.ty.max())) as i32
    }
}

/// One kind of coarse tile: a constant table entry (module documentation,
/// kinds).
#[derive(Debug, PartialEq)]
pub struct Kind {
    /// The kind number, bits 56 to 63 of a tile id.
    pub id: u8,
    /// The name, also the directory of its tiles.
    pub name: &'static str,
    /// The channels, in the order of the bytes.
    pub channels: &'static [Channel],
    /// The finest level of its pyramid on [`crate::Grid::WATER`].
    pub base_level: u8,
    /// The index of its valid channel, if it has one.
    pub valid: Option<usize>,
}

/// The 17 tidal constituents of [`TIDES`], in the order of its channels.
pub const CONSTITUENTS: [&str; 17] = [
    "2N2", "J1", "K1", "K2", "M2", "M4", "MF", "MM", "N2", "O1", "P1", "Q1", "S1", "S2", "SA",
    "SSA", "T2",
];

const HEIGHT_5MM: Channel = Channel {
    ty: ValueType::I16,
    step: 0.005,
};

const VALID_CHANNEL: Channel = Channel {
    ty: ValueType::U8,
    step: 1.0 / 255.0,
};

const GEOID_CHANNELS: [Channel; 1] = [HEIGHT_5MM];

const TIDE_CHANNELS: [Channel; 35] = {
    let mut c = [Channel {
        ty: ValueType::I16,
        step: 0.001,
    }; 35];
    c[34] = VALID_CHANNEL;
    c
};

const OPTICS_CHANNELS: [Channel; 6] = [
    // 0.001 mg/m^3 is 1e-9 kg/m^3.
    Channel {
        ty: ValueType::U16,
        step: 1e-9,
    },
    Channel {
        ty: ValueType::U16,
        step: 0.0002,
    },
    Channel {
        ty: ValueType::U16,
        step: 0.000002,
    },
    Channel {
        ty: ValueType::U16,
        step: 0.000002,
    },
    Channel {
        ty: ValueType::U16,
        step: 0.000002,
    },
    VALID_CHANNEL,
];

const SEA_ICE_CHANNELS: [Channel; 6] = {
    let mut c = [Channel {
        ty: ValueType::I16,
        step: 0.001,
    }; 6];
    c[5] = VALID_CHANNEL;
    c
};

/// Kind 1: geoid height above the ellipsoid, meters.
pub const GEOID: Kind = Kind {
    id: 1,
    name: "geoid",
    channels: &GEOID_CHANNELS,
    base_level: 3,
    valid: None,
};

/// Kind 2: mean sea surface height above the ellipsoid, meters.
pub const SEA_SURFACE: Kind = Kind {
    id: 2,
    name: "sea-surface",
    channels: &GEOID_CHANNELS,
    base_level: 2,
    valid: None,
};

/// Kind 3: tidal constituents, in-phase and quadrature heights in meters,
/// then valid.
pub const TIDES: Kind = Kind {
    id: 3,
    name: "tides",
    channels: &TIDE_CHANNELS,
    base_level: 4,
    valid: Some(34),
};

/// Kind 4: water optics. Chlorophyll (kg/m^3), diffuse attenuation at
/// 490 nm (per meter), remote sensing reflectance of bands 0, 1, 2 (per
/// steradian), then valid.
pub const WATER_OPTICS: Kind = Kind {
    id: 4,
    name: "water-optics",
    channels: &OPTICS_CHANNELS,
    base_level: 3,
    valid: Some(5),
};

/// Kind 5: sea ice, the yearly terms of the signed amount in meters
/// (module documentation, kinds), then valid.
pub const SEA_ICE: Kind = Kind {
    id: 5,
    name: "sea-ice",
    channels: &SEA_ICE_CHANNELS,
    base_level: 5,
    valid: Some(5),
};

const WAVE_CHANNELS: [Channel; 5] = [
    Channel {
        ty: ValueType::U16,
        step: 0.001,
    },
    Channel {
        ty: ValueType::U16,
        step: 0.001,
    },
    Channel {
        ty: ValueType::I16,
        step: 1.0 / 32767.0,
    },
    Channel {
        ty: ValueType::I16,
        step: 1.0 / 32767.0,
    },
    VALID_CHANNEL,
];

/// The wave kind of one month.
const fn wave_kind(id: u8, name: &'static str) -> Kind {
    Kind {
        id,
        name,
        channels: &WAVE_CHANNELS,
        base_level: 6,
        valid: Some(waves::VALID),
    }
}

/// Kinds 16 to 27: the mean waves of each month of the year, January
/// first ([`waves::FIRST_KIND`] plus the month index 0 to 11). Significant
/// wave height in meters, mean wave period in seconds, the east and north
/// parts of the mean direction the waves travel toward, then valid.
pub const WAVES: [Kind; 12] = [
    wave_kind(16, "waves-01"),
    wave_kind(17, "waves-02"),
    wave_kind(18, "waves-03"),
    wave_kind(19, "waves-04"),
    wave_kind(20, "waves-05"),
    wave_kind(21, "waves-06"),
    wave_kind(22, "waves-07"),
    wave_kind(23, "waves-08"),
    wave_kind(24, "waves-09"),
    wave_kind(25, "waves-10"),
    wave_kind(26, "waves-11"),
    wave_kind(27, "waves-12"),
];

/// Every kind, in kind order.
pub const KINDS: [&Kind; 17] = [
    &GEOID,
    &SEA_SURFACE,
    &TIDES,
    &WATER_OPTICS,
    &SEA_ICE,
    &WAVES[0],
    &WAVES[1],
    &WAVES[2],
    &WAVES[3],
    &WAVES[4],
    &WAVES[5],
    &WAVES[6],
    &WAVES[7],
    &WAVES[8],
    &WAVES[9],
    &WAVES[10],
    &WAVES[11],
];

/// Channels of the wave kinds ([`WAVES`]), by name.
pub mod waves {
    /// The id of the first wave kind, January's.
    pub const FIRST_KIND: u8 = 16;
    /// The significant wave height, meters.
    pub const HEIGHT: usize = 0;
    /// The mean wave period, seconds.
    pub const PERIOD: usize = 1;
    /// The east part of the mean unit vector of the direction the waves
    /// travel toward, weighted by height squared.
    pub const EAST: usize = 2;
    /// Its north part.
    pub const NORTH: usize = 3;
    /// The valid channel.
    pub const VALID: usize = 4;
}

/// Channels of the sea ice kind, by name, and the rates of its terms.
pub mod sea_ice {
    /// The mean of the signed amount.
    pub const MEAN: usize = 0;
    /// The cosine term of the yearly rhythm.
    pub const A1: usize = 1;
    /// The sine term of the yearly rhythm.
    pub const B1: usize = 2;
    /// The cosine term of the half yearly rhythm.
    pub const A2: usize = 3;
    /// The sine term of the half yearly rhythm.
    pub const B2: usize = 4;
    /// The valid channel.
    pub const VALID: usize = 5;

    /// The rate of the yearly rhythm, the tidal constituent `SA`, degrees
    /// per hour. The water module's tide table uses this same value.
    pub const W1_DEGREES_PER_HOUR: f64 = 0.0410686;

    /// The rate of the half yearly rhythm, the tidal constituent `SSA`,
    /// degrees per hour. The water module's tide table uses this same
    /// value.
    pub const W2_DEGREES_PER_HOUR: f64 = 0.0821373;

    /// A rate in degrees per hour as radians per second: `d * (pi / 180) /
    /// 3600`.
    pub fn radians_per_second(degrees_per_hour: f64) -> f64 {
        degrees_per_hour * (core::f64::consts::PI / 180.0) / 3600.0
    }
}

/// Channels of the water optics kind, by name.
pub mod optics {
    /// Chlorophyll.
    pub const CHLOROPHYLL: usize = 0;
    /// Diffuse attenuation at 490 nm.
    pub const KD490: usize = 1;
    /// Remote sensing reflectance of band 0 (the longest wavelength); bands
    /// 1 and 2 follow.
    pub const RRS0: usize = 2;
    /// The valid channel.
    pub const VALID: usize = 5;
}

/// The channel of [`TIDES`] holding constituent `index` of [`CONSTITUENTS`],
/// its in-phase part, or its quadrature part when `quadrature`.
pub const fn tide_channel(index: usize, quadrature: bool) -> usize {
    2 * index + quadrature as usize
}

impl Kind {
    /// The kind numbered `id`, or [`TileError::UnknownKind`].
    pub fn from_id(id: u8) -> Result<&'static Kind, TileError> {
        KINDS
            .iter()
            .copied()
            .find(|k| k.id == id)
            .ok_or(TileError::UnknownKind(id))
    }

    /// The kind named `name`, if any.
    pub fn from_name(name: &str) -> Option<&'static Kind> {
        KINDS.iter().copied().find(|k| k.name == name)
    }

    /// Bytes of the channels of one tile.
    pub fn body_len(&self) -> usize {
        self.channels.iter().map(|c| c.ty.size()).sum::<usize>() * TILE_SAMPLES
    }

    /// Bytes of one tile before compression: header and channels.
    pub fn raw_len(&self) -> usize {
        HEADER_LEN + self.body_len()
    }

    /// Byte offset of channel `ch` in the channels of a tile.
    pub fn channel_offset(&self, ch: usize) -> usize {
        self.channels[..ch]
            .iter()
            .map(|c| c.ty.size())
            .sum::<usize>()
            * TILE_SAMPLES
    }
}

/// The largest [`Kind::raw_len`] of any kind.
fn max_raw_len() -> usize {
    KINDS.iter().map(|k| k.raw_len()).max().unwrap_or(0)
}

/// A tile's place: its kind and its place in that kind's pyramid.
#[derive(Copy, Clone, Debug, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct TileKey {
    /// The kind number.
    pub kind: u8,
    /// The level, 0 finest.
    pub level: u8,
    /// The tile row, from the north.
    pub row: u32,
    /// The tile column, from 180 degrees west.
    pub col: u32,
}

impl TileKey {
    /// The tile id, `(kind << 56) | (level << 48) | (row << 24) | col`.
    /// `row` and `col` must be at most [`MAX_INDEX`]; larger values are
    /// masked.
    pub const fn id(&self) -> u64 {
        ((self.kind as u64) << 56)
            | ((self.level as u64) << 48)
            | (((self.row & MAX_INDEX) as u64) << 24)
            | ((self.col & MAX_INDEX) as u64)
    }

    /// The key of a tile id. The kind is not checked.
    pub const fn from_id(id: u64) -> TileKey {
        TileKey {
            kind: (id >> 56) as u8,
            level: (id >> 48) as u8,
            row: ((id >> 24) as u32) & MAX_INDEX,
            col: (id as u32) & MAX_INDEX,
        }
    }
}

impl fmt::Display for TileKey {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(
            f,
            "kind {} level {} row {} col {}",
            self.kind, self.level, self.row, self.col
        )
    }
}

/// Why tile bytes did not decode, or why a tile could not be made or read.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum TileError {
    /// The bytes are not exactly one zstd frame of a tile's length.
    Compression(String),
    /// The magic is not `3GWC`.
    BadMagic([u8; 4]),
    /// The version is not [`VERSION`].
    BadVersion(u16),
    /// The kind is not one of [`KINDS`].
    UnknownKind(u8),
    /// The header names a tile other than the one expected.
    KeyMismatch {
        /// The tile expected.
        expected: TileKey,
        /// The tile the header names.
        found: TileKey,
    },
    /// The channels do not hold the kind's number of bytes or values.
    SampleCount(usize),
    /// A value does not fit its channel's type.
    ValueRange {
        /// The channel.
        channel: usize,
        /// The value.
        value: i32,
    },
    /// A row or column above [`MAX_INDEX`].
    IndexTooLarge(TileKey),
    /// A channel the kind does not have.
    NoChannel(usize),
    /// A sampler needed a tile the caller did not supply.
    Missing(u64),
}

impl fmt::Display for TileError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            TileError::Compression(why) => write!(f, "tile: {why}"),
            TileError::BadMagic(m) => write!(
                f,
                "tile: magic {:02x} {:02x} {:02x} {:02x} is not 33 47 57 43",
                m[0], m[1], m[2], m[3]
            ),
            TileError::BadVersion(v) => write!(f, "tile: version {v} is not {VERSION}"),
            TileError::UnknownKind(k) => write!(f, "tile: kind {k} is not known"),
            TileError::KeyMismatch { expected, found } => {
                write!(f, "tile: header names {found}, expected {expected}")
            }
            TileError::SampleCount(n) => write!(f, "tile: {n} is not the kind's channel size"),
            TileError::ValueRange { channel, value } => {
                write!(f, "tile: {value} does not fit channel {channel}")
            }
            TileError::IndexTooLarge(k) => write!(f, "tile: {k} does not fit a tile id"),
            TileError::NoChannel(c) => write!(f, "tile: the kind has no channel {c}"),
            TileError::Missing(id) => write!(f, "tile: id {id:#x} was not supplied"),
        }
    }
}

impl std::error::Error for TileError {}

/// One decoded tile: its key and its channels, kept as the little-endian
/// bytes of the format (module documentation, bytes).
#[derive(Clone, Debug, PartialEq)]
pub struct Tile {
    key: TileKey,
    kind: &'static Kind,
    body: Box<[u8]>,
}

impl Tile {
    /// A tile from its key and its channel bytes in the order of the format.
    pub fn new(key: TileKey, body: Vec<u8>) -> Result<Tile, TileError> {
        let kind = Kind::from_id(key.kind)?;
        if key.row > MAX_INDEX || key.col > MAX_INDEX {
            return Err(TileError::IndexTooLarge(key));
        }
        if body.len() != kind.body_len() {
            return Err(TileError::SampleCount(body.len()));
        }
        Ok(Tile {
            key,
            kind,
            body: body.into_boxed_slice(),
        })
    }

    /// A tile from its key and its values, channel after channel, each
    /// [`TILE_SAMPLES`] values north row first, west column first. Every
    /// value must fit its channel's type.
    pub fn from_values(key: TileKey, values: &[i32]) -> Result<Tile, TileError> {
        let kind = Kind::from_id(key.kind)?;
        if values.len() != kind.channels.len() * TILE_SAMPLES {
            return Err(TileError::SampleCount(values.len()));
        }
        let mut body = Vec::with_capacity(kind.body_len());
        for (ch, c) in kind.channels.iter().enumerate() {
            for &v in &values[ch * TILE_SAMPLES..(ch + 1) * TILE_SAMPLES] {
                if v < c.ty.min() || v > c.ty.max() {
                    return Err(TileError::ValueRange {
                        channel: ch,
                        value: v,
                    });
                }
                match c.ty {
                    ValueType::I16 => body.extend_from_slice(&(v as i16).to_le_bytes()),
                    ValueType::U16 => body.extend_from_slice(&(v as u16).to_le_bytes()),
                    ValueType::U8 => body.push(v as u8),
                }
            }
        }
        Tile::new(key, body)
    }

    /// The tile's key.
    pub fn key(&self) -> TileKey {
        self.key
    }

    /// The tile's id.
    pub fn id(&self) -> u64 {
        self.key.id()
    }

    /// The tile's kind.
    pub fn kind(&self) -> &'static Kind {
        self.kind
    }

    /// The channel bytes, in the order of the format.
    pub fn body(&self) -> &[u8] {
        &self.body
    }

    /// The stored value of channel `ch` at sample index `i`
    /// (`row * TILE_SIZE + col`). Panics if `ch` or `i` is out of range.
    pub fn value(&self, ch: usize, i: usize) -> i32 {
        self.channel(ch).get(i)
    }

    /// Channel `ch`, for reading many values. Panics if `ch` is out of
    /// range.
    pub fn channel(&self, ch: usize) -> ChannelRef<'_> {
        let ty = self.kind.channels[ch].ty;
        let at = self.kind.channel_offset(ch);
        ChannelRef {
            ty,
            bytes: &self.body[at..at + ty.size() * TILE_SAMPLES],
        }
    }

    /// Every stored value of channel `ch`, north row first.
    pub fn channel_values(&self, ch: usize) -> Vec<i32> {
        let c = self.channel(ch);
        (0..TILE_SAMPLES).map(|i| c.get(i)).collect()
    }

    /// The SI value of channel `ch` at sample index `i`.
    pub fn si(&self, ch: usize, i: usize) -> f64 {
        self.kind.channels[ch].to_si(self.value(ch, i))
    }

    /// The uncompressed bytes: header and channels ([`Kind::raw_len`]).
    pub fn raw_bytes(&self) -> Vec<u8> {
        let mut out = Vec::with_capacity(self.kind.raw_len());
        out.extend_from_slice(&MAGIC);
        out.extend_from_slice(&VERSION.to_le_bytes());
        out.push(self.key.kind);
        out.push(self.key.level);
        out.extend_from_slice(&self.key.row.to_le_bytes());
        out.extend_from_slice(&self.key.col.to_le_bytes());
        out.extend_from_slice(&self.body);
        out
    }

    /// The tile bytes the hub stores: [`Tile::raw_bytes`] as one zstd frame
    /// at [`ZSTD_LEVEL`]. Identical tiles give identical bytes.
    pub fn encode(&self) -> Vec<u8> {
        zstd::bulk::compress(&self.raw_bytes(), ZSTD_LEVEL)
            .expect("in-memory zstd compression of a bounded block does not fail")
    }

    /// Decodes tile bytes: exactly one zstd frame, the magic, the version, a
    /// known kind, and exactly the kind's length.
    pub fn decode(bytes: &[u8]) -> Result<Tile, TileError> {
        let raw = decompress(bytes)?;
        if raw.len() < HEADER_LEN {
            return Err(TileError::Compression(format!(
                "{} bytes is shorter than a header",
                raw.len()
            )));
        }
        let magic: [u8; 4] = raw[0..4].try_into().expect("4 bytes");
        if magic != MAGIC {
            return Err(TileError::BadMagic(magic));
        }
        let version = u16::from_le_bytes([raw[4], raw[5]]);
        if version != VERSION {
            return Err(TileError::BadVersion(version));
        }
        let kind = Kind::from_id(raw[6])?;
        if raw.len() != kind.raw_len() {
            return Err(TileError::Compression(format!(
                "zstd frame decompresses to {} bytes, a {} tile is {}",
                raw.len(),
                kind.name,
                kind.raw_len()
            )));
        }
        let key = TileKey {
            kind: raw[6],
            level: raw[7],
            row: u32::from_le_bytes(raw[8..12].try_into().expect("4 bytes")),
            col: u32::from_le_bytes(raw[12..16].try_into().expect("4 bytes")),
        };
        Tile::new(key, raw[HEADER_LEN..].to_vec())
    }

    /// Decodes tile bytes and checks the header names the tile with `id`.
    pub fn decode_id(id: u64, bytes: &[u8]) -> Result<Tile, TileError> {
        let tile = Tile::decode(bytes)?;
        if tile.id() != id {
            return Err(TileError::KeyMismatch {
                expected: TileKey::from_id(id),
                found: tile.key,
            });
        }
        Ok(tile)
    }
}

/// One channel of a [`Tile`]: its value type and its bytes.
#[derive(Copy, Clone, Debug)]
pub struct ChannelRef<'a> {
    ty: ValueType,
    bytes: &'a [u8],
}

impl ChannelRef<'_> {
    /// The stored value at sample index `i`. Panics if `i` is out of range.
    pub fn get(&self, i: usize) -> i32 {
        let b = self.bytes;
        match self.ty {
            ValueType::I16 => i32::from(i16::from_le_bytes([b[2 * i], b[2 * i + 1]])),
            ValueType::U16 => i32::from(u16::from_le_bytes([b[2 * i], b[2 * i + 1]])),
            ValueType::U8 => i32::from(b[i]),
        }
    }
}

/// Exactly one zstd frame that yields at most the largest tile's length.
fn decompress(bytes: &[u8]) -> Result<Vec<u8>, TileError> {
    decompress_max(bytes, max_raw_len())
}

/// Exactly one zstd frame that yields at most `max` bytes.
pub(crate) fn decompress_max(bytes: &[u8], max: usize) -> Result<Vec<u8>, TileError> {
    let frame_len = zstd::zstd_safe::find_frame_compressed_size(bytes).map_err(|e| {
        TileError::Compression(format!(
            "no readable zstd frame ({})",
            zstd::zstd_safe::get_error_name(e)
        ))
    })?;
    if frame_len != bytes.len() {
        return Err(TileError::Compression(format!(
            "{} bytes follow the {frame_len} byte zstd frame",
            bytes.len() - frame_len
        )));
    }
    let invalid = |e: std::io::Error| TileError::Compression(format!("zstd frame ({e})"));
    let decoder = zstd::stream::read::Decoder::with_buffer(bytes)
        .map_err(invalid)?
        .single_frame();
    let mut out = Vec::new();
    decoder
        .take(max as u64 + 1)
        .read_to_end(&mut out)
        .map_err(invalid)?;
    if out.len() > max {
        return Err(TileError::Compression(format!(
            "zstd frame decompresses to more than {max} bytes"
        )));
    }
    Ok(out)
}

/// One sample of a coarser level from the four finer samples it covers
/// (`crate::grid`, values): the mean `sum / 4` in integer arithmetic,
/// rounded half away from zero.
pub const fn coarsen_mean(v: [i32; 4]) -> i32 {
    let s = v[0] as i64 + v[1] as i64 + v[2] as i64 + v[3] as i64;
    if s >= 0 {
        ((s + 2) / 4) as i32
    } else {
        -((-s + 2) / 4) as i32
    }
}

/// One sample of a valid channel of a coarser level: [`VALID`] when all
/// four finer samples are, else 0.
pub const fn coarsen_valid(v: [i32; 4]) -> i32 {
    if v[0] == VALID && v[1] == VALID && v[2] == VALID && v[3] == VALID {
        VALID
    } else {
        0
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// A tile of `kind` whose values sweep each channel's whole range.
    fn ramp(kind: &Kind, level: u8, row: u32, col: u32) -> Tile {
        let mut values = Vec::new();
        for (ch, c) in kind.channels.iter().enumerate() {
            let span = (c.ty.max() - c.ty.min()) as i64 + 1;
            for i in 0..TILE_SAMPLES {
                let v = (i as i64 * 7919 + ch as i64 * 31) % span + c.ty.min() as i64;
                values.push(v as i32);
            }
        }
        let key = TileKey {
            kind: kind.id,
            level,
            row,
            col,
        };
        Tile::from_values(key, &values).unwrap()
    }

    #[test]
    fn ids() {
        let k = TileKey {
            kind: 3,
            level: 4,
            row: 22,
            col: 44,
        };
        assert_eq!(k.id(), (3 << 56) | (4 << 48) | (22 << 24) | 44);
        assert_eq!(TileKey::from_id(k.id()), k);
        let a = TileKey {
            kind: 1,
            level: 8,
            row: 0,
            col: 1,
        }
        .id();
        let b = TileKey {
            kind: 2,
            level: 0,
            row: 0,
            col: 0,
        }
        .id();
        assert!(a < b);
    }

    #[test]
    fn kind_table() {
        assert_eq!(GEOID.raw_len(), 16 + 2 * 57600);
        assert_eq!(TIDES.raw_len(), 16 + (34 * 2 + 1) * 57600);
        assert_eq!(WATER_OPTICS.raw_len(), 16 + (5 * 2 + 1) * 57600);
        assert_eq!(TIDES.channels.len(), 35);
        assert_eq!(CONSTITUENTS[tide_channel(4, false) / 2], "M2");
        assert_eq!(tide_channel(4, true), 9);
        assert_eq!(SEA_ICE.raw_len(), 16 + (5 * 2 + 1) * 57600);
        assert_eq!(Kind::from_id(5), Ok(&SEA_ICE));
        assert_eq!(Kind::from_name("sea-ice"), Some(&SEA_ICE));
        assert_eq!(Kind::from_id(6), Err(TileError::UnknownKind(6)));
        assert_eq!(Kind::from_name("tides"), Some(&TIDES));
        for (k, m) in WAVES.iter().zip(1..) {
            assert_eq!(k.raw_len(), 16 + (4 * 2 + 1) * 57600);
            assert_eq!(k.base_level, 6);
            assert_eq!(k.name, format!("waves-{m:02}"));
            assert_eq!(Kind::from_id(waves::FIRST_KIND + m - 1), Ok(k));
        }
        assert_eq!(Kind::from_id(15), Err(TileError::UnknownKind(15)));
        assert_eq!(Kind::from_id(28), Err(TileError::UnknownKind(28)));
        for (i, k) in KINDS.iter().enumerate() {
            let want = if i < 5 { i + 1 } else { i + 11 };
            assert_eq!(usize::from(k.id), want);
            if let Some(v) = k.valid {
                assert_eq!(k.channels[v].ty, ValueType::U8);
                assert_eq!(v, k.channels.len() - 1);
            }
        }
    }

    #[test]
    fn conversions() {
        let h = GEOID.channels[0];
        assert_eq!(h.from_si(1.0), 200);
        assert_eq!(h.from_si(-0.0125), -3);
        assert_eq!(h.from_si(0.0125), 3);
        assert_eq!(h.from_si(1e9), 32767);
        assert_eq!(h.from_si(-1e9), -32768);
        assert_eq!(h.from_si(f64::NAN), 0);
        assert_eq!(h.to_si(-200), -1.0);
        let chl = WATER_OPTICS.channels[optics::CHLOROPHYLL];
        // 1 mg/m^3 is 1e-6 kg/m^3; saturates at 65.535 mg/m^3.
        assert_eq!(chl.from_si(1e-6), 1000);
        assert_eq!(chl.from_si(1e-3), 65535);
        assert_eq!(chl.from_si(-1.0), 0);
        let kd = WATER_OPTICS.channels[optics::KD490];
        assert_eq!(kd.from_si(0.1), 500);
        let rrs = WATER_OPTICS.channels[optics::RRS0];
        assert_eq!(rrs.from_si(0.01), 5000);
        let valid = TIDES.channels[34];
        assert_eq!(valid.to_si(255), 1.0);
        assert_eq!(TIDES.channels[0].from_si(0.5), 500);
    }

    #[test]
    fn coarsen_rules() {
        assert_eq!(coarsen_mean([1, 2, 3, 4]), 3); // 2.5 -> 3
        assert_eq!(coarsen_mean([-1, -2, -3, -4]), -3); // -2.5 -> -3
        assert_eq!(coarsen_mean([1, 1, 0, 0]), 1); // 0.5 -> 1
        assert_eq!(coarsen_mean([-1, -1, 0, 0]), -1);
        assert_eq!(coarsen_mean([1, 0, 0, 0]), 0);
        assert_eq!(coarsen_mean([-1, 0, 0, 0]), 0);
        assert_eq!(coarsen_mean([32767; 4]), 32767);
        assert_eq!(coarsen_mean([-32768; 4]), -32768);
        assert_eq!(coarsen_mean([65535; 4]), 65535);
        assert_eq!(coarsen_valid([255; 4]), 255);
        assert_eq!(coarsen_valid([255, 255, 0, 255]), 0);
    }

    #[test]
    fn round_trip_every_kind() {
        for kind in KINDS {
            let t = ramp(kind, kind.base_level, 5, 7);
            let bytes = t.encode();
            assert_eq!(bytes, t.encode());
            assert_eq!(Tile::decode(&bytes).unwrap(), t);
            assert_eq!(Tile::decode_id(t.id(), &bytes).unwrap(), t);
            assert!(matches!(
                Tile::decode_id(t.id() + 1, &bytes),
                Err(TileError::KeyMismatch { .. })
            ));
            let raw = t.raw_bytes();
            assert_eq!(raw.len(), kind.raw_len());
            assert_eq!(&raw[0..6], b"3GWC\x01\x00");
            assert_eq!(raw[6], kind.id);
            assert_eq!(raw[7], kind.base_level);
            assert_eq!(&raw[8..16], &[5, 0, 0, 0, 7, 0, 0, 0]);
            for ch in 0..kind.channels.len() {
                let vals = t.channel_values(ch);
                let back = Tile::decode(&bytes).unwrap();
                assert_eq!(back.channel_values(ch), vals);
                // Little-endian, planar.
                let c = kind.channels[ch];
                let at = HEADER_LEN + kind.channel_offset(ch) + 3 * c.ty.size();
                let v = match c.ty {
                    ValueType::I16 => i32::from(i16::from_le_bytes([raw[at], raw[at + 1]])),
                    ValueType::U16 => i32::from(u16::from_le_bytes([raw[at], raw[at + 1]])),
                    ValueType::U8 => i32::from(raw[at]),
                };
                assert_eq!(v, vals[3]);
            }
        }
    }

    #[test]
    fn rejects_bad_bytes() {
        let t = ramp(&GEOID, 3, 0, 0);
        let mut bytes = t.encode();
        bytes.push(0);
        assert!(matches!(
            Tile::decode(&bytes),
            Err(TileError::Compression(_))
        ));
        assert!(matches!(
            Tile::decode(b"nope"),
            Err(TileError::Compression(_))
        ));
        let z = |raw: &[u8]| zstd::bulk::compress(raw, ZSTD_LEVEL).unwrap();
        let mut raw = t.raw_bytes();
        raw[0] = b'X';
        assert!(matches!(
            Tile::decode(&z(&raw)),
            Err(TileError::BadMagic(_))
        ));
        let mut raw = t.raw_bytes();
        raw[4] = 2;
        assert_eq!(Tile::decode(&z(&raw)), Err(TileError::BadVersion(2)));
        let mut raw = t.raw_bytes();
        raw[6] = 9;
        assert_eq!(Tile::decode(&z(&raw)), Err(TileError::UnknownKind(9)));
        // The header of a tides tile on a geoid tile's length.
        let mut raw = t.raw_bytes();
        raw[6] = 3;
        assert!(matches!(
            Tile::decode(&z(&raw)),
            Err(TileError::Compression(_))
        ));
        let raw = t.raw_bytes();
        assert!(matches!(
            Tile::decode(&z(&raw[..raw.len() - 2])),
            Err(TileError::Compression(_))
        ));
        let mut two = t.encode();
        two.extend_from_slice(&t.encode());
        assert!(matches!(Tile::decode(&two), Err(TileError::Compression(_))));
        assert_eq!(
            Tile::new(t.key(), vec![0; 3]),
            Err(TileError::SampleCount(3))
        );
        let mut values = vec![0; TILE_SAMPLES];
        values[9] = 40000;
        assert_eq!(
            Tile::from_values(t.key(), &values),
            Err(TileError::ValueRange {
                channel: 0,
                value: 40000
            })
        );
    }
}
