//! The module's conformance vectors: fixed requests, the fixture tiles each
//! needs, and the SHA-256 of the answer each must produce.
//!
//! Implements the determinism check of `space-model.md` section 4 item 6
//! for this module, as the water module's vectors do. `conformance/waves/`
//! holds, per vector, `NAME.request.bin` (the request bytes of
//! `client-compute.md` section 4), `NAME.frames.bin` (the system module's
//! record of the frame, [`crate::fixture::record`]), `NAME.input-list.bin`
//! (always empty), `NAME.tiles.bin` (the fixture tiles of
//! [`crate::fixture`] for exactly the ids `gx_sources` returns),
//! `NAME.inputs.bin` (the frame record alone), and `NAME.sha256`
//! (lowercase hex of the expected answer), plus `index.json` saying what
//! each covers. The core determinism harness runs the built module over
//! them natively and under Node and requires these hashes from both.
//!
//! Requests carry origin 0 and span seconds 2629746, as the hub sends them
//! to a layer with `usesOrigin` false and that span; the span index picks
//! the month.

use std::fmt::Write as _;
use std::path::Path;

use gx_core::frame_record;
use gx_core::module_io::{
    decode_source_ids, encode_inputs, encode_request, encode_tiles, ModuleRequest, Tile,
};
use gx_core::sha256::{sha256, to_hex};
use gx_module_guest::{run_compile_v2, run_inputs, run_sources_v2};

use crate::{fixture, WavesModule};

/// The layer's span length, seconds: a twelfth of a mean year.
pub const SPAN_SECONDS: u64 = 2_629_746;

/// One conformance vector.
#[derive(Copy, Clone, Debug, PartialEq, Eq)]
pub struct Vector {
    /// File name stem.
    pub name: &'static str,
    /// The chunk key.
    pub key: &'static str,
    /// The span index.
    pub span: u64,
    /// What the vector covers.
    pub why: &'static str,
}

/// The vectors.
pub const VECTORS: [Vector; 9] = [
    v(
        "01-sea-january",
        "s-4-0-6-20-30",
        0,
        "open sea in January (span 0)",
    ),
    v(
        "02-sea-august",
        "s-4-0-6-20-30",
        667,
        "the same key in August (span 667, 667 mod 12 = 7)",
    ),
    v(
        "03-coast",
        "s-4-0-3-5-5",
        3,
        "a coast: covered over the sea only",
    ),
    v(
        "04-land",
        "s-4-0-6-50-6",
        5,
        "land only, all round: the empty overlay tile flagged ENDS",
    ),
    v("05-cell", "4-3-4-4-4", 0, "a cell key: the empty section"),
    v("06-frame", "frame-4", 0, "a frame key: the empty record"),
    v(
        "07-ends",
        "s-4-3-3-1-1",
        5,
        "dry land all round: the empty overlay tile flagged ENDS, no sources",
    ),
    v(
        "08-below-ends",
        "s-4-3-6-9-10",
        5,
        "a key below 07-ends: also the empty overlay tile flagged ENDS",
    ),
    v(
        "09-empty-near-sea",
        "s-4-3-5-0-8",
        5,
        "no sea under the tile but sea within its widened box: the empty overlay tile without ENDS",
    ),
];

const fn v(name: &'static str, key: &'static str, span: u64, why: &'static str) -> Vector {
    Vector {
        name,
        key,
        span,
        why,
    }
}

impl Vector {
    /// The request bytes.
    pub fn request(&self) -> Vec<u8> {
        encode_request(&ModuleRequest {
            origin_utc_ms: 0,
            span_seconds: SPAN_SECONDS,
            span_index: self.span,
            key: self.key.parse().expect("conformance keys parse"),
        })
    }

    /// The frame bytes: one frames slot holding the system module's record
    /// of the frame, none for a frame key.
    pub fn frames(&self) -> Vec<u8> {
        if self.key.starts_with("frame-") {
            return encode_inputs(&[]).expect("no records");
        }
        let record = frame_record::encode(&fixture::record());
        encode_inputs(&[&record]).expect("one record")
    }

    /// The input list the module returns, through its own `gx_inputs`.
    pub fn input_list(&self) -> Result<Vec<u8>, String> {
        run_inputs::<WavesModule>(&self.request(), &self.frames())
    }

    /// The input bytes passed to `gx_compile`: the frame record alone.
    pub fn inputs(&self) -> Vec<u8> {
        self.frames()
    }

    /// The tile ids the module asks for, through its own `gx_sources`.
    pub fn sources(&self) -> Result<Vec<u64>, String> {
        let ids = run_sources_v2::<WavesModule>(&self.request(), &self.frames())?;
        decode_source_ids(&ids).map_err(|e| e.to_string())
    }

    /// The tile bytes: the fixture tiles of [`Vector::sources`].
    pub fn tiles(&self) -> Result<Vec<u8>, String> {
        let encoded = fixture::tiles(&self.sources()?);
        let tiles: Vec<Tile> = encoded
            .iter()
            .map(|(id, bytes)| Tile { id: *id, bytes })
            .collect();
        encode_tiles(&tiles).map_err(|e| e.to_string())
    }

    /// The answer the module returns, computed natively.
    pub fn answer(&self) -> Result<Vec<u8>, String> {
        run_compile_v2::<WavesModule>(&self.request(), &self.tiles()?, &self.inputs())
    }
}

/// Every file of the conformance directory, `(file name, bytes)`, in name
/// order.
pub fn files() -> Result<Vec<(String, Vec<u8>)>, String> {
    let mut out = Vec::new();
    let mut index = String::from("{\n  \"cases\": {\n");
    for (i, vec) in VECTORS.iter().enumerate() {
        let tiles = vec.tiles()?;
        let hash = to_hex(&sha256(&run_compile_v2::<WavesModule>(
            &vec.request(),
            &tiles,
            &vec.inputs(),
        )?));
        out.push((format!("{}.frames.bin", vec.name), vec.frames()));
        out.push((format!("{}.input-list.bin", vec.name), vec.input_list()?));
        out.push((format!("{}.inputs.bin", vec.name), vec.inputs()));
        out.push((format!("{}.request.bin", vec.name), vec.request()));
        out.push((
            format!("{}.sha256", vec.name),
            format!("{hash}\n").into_bytes(),
        ));
        out.push((format!("{}.tiles.bin", vec.name), tiles));
        let sources: Vec<String> = vec
            .sources()?
            .iter()
            .map(|&id| format!("\"{id:#018x}\""))
            .collect();
        let comma = if i + 1 < VECTORS.len() { "," } else { "" };
        let _ = write!(
            index,
            "    \"{}\": {{\n      \"key\": \"{}\",\n      \"origin_utc_ms\": 0,\n      \"span_index\": {},\n      \"span_seconds\": {SPAN_SECONDS},\n      \"sha256\": \"{}\",\n      \"sources\": [{}],\n      \"why\": \"{}\"\n    }}{comma}\n",
            vec.name,
            vec.key,
            vec.span,
            hash,
            sources.join(", "),
            vec.why
        );
    }
    index.push_str("  }\n}\n");
    out.push(("index.json".to_string(), index.into_bytes()));
    out.sort();
    Ok(out)
}

/// Writes every file of [`files`] into `dir`, creating it if needed.
pub fn write(dir: &Path) -> Result<(), String> {
    std::fs::create_dir_all(dir).map_err(|e| format!("{}: {e}", dir.display()))?;
    for (name, bytes) in files()? {
        let p = dir.join(name);
        std::fs::write(&p, bytes).map_err(|e| format!("{}: {e}", p.display()))?;
    }
    Ok(())
}
