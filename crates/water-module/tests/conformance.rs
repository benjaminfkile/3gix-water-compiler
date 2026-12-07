//! The conformance vectors in `conformance/module/` are what the module
//! computes, and every answer passes the core library's sheet layer check.
//!
//! The vectors pin the module's output bytes (`space-model.md` section 4
//! item 6). This test regenerates them natively through the module's own
//! entry points (module ABI v2, with the system module's record of the
//! frame) and requires every file to match the checked-in copy byte for
//! byte; `scripts/ci.sh` then runs the same vectors through the built
//! WebAssembly module natively and under Node with the core determinism
//! harness. To refresh the vectors after an intended change, run
//! `cargo run -p water-module --release -- conformance conformance/module`
//! and review the diff.

use std::path::Path;

use gx_core::frame_record;
use gx_core::key::ChunkKey;
use gx_core::module_io::{encode_inputs, encode_request, encode_tiles, ModuleRequest};
use gx_core::validate::LayerKind;
use gx_core::validate_for_kind;
use gx_module_guest::run_compile_v2;
use water_module::conformance::{files, VECTORS};
use water_module::{compile, fixture, sources, states, WaterModule};

const DIR: &str = concat!(env!("CARGO_MANIFEST_DIR"), "/../../conformance/module");

#[test]
fn checked_in_vectors_match() {
    let dir = Path::new(DIR);
    let generated = files().unwrap();
    let mut on_disk: Vec<String> = std::fs::read_dir(dir)
        .unwrap()
        .map(|e| e.unwrap().file_name().into_string().unwrap())
        .collect();
    on_disk.sort();
    let names: Vec<&String> = generated.iter().map(|(n, _)| n).collect();
    assert_eq!(on_disk.iter().collect::<Vec<_>>(), names);
    for (name, bytes) in &generated {
        let disk = std::fs::read(dir.join(name)).unwrap();
        assert!(
            &disk == bytes,
            "conformance/module/{name} differs from what the module computes"
        );
    }
}

#[test]
fn every_answer_passes_the_sheet_layer_check() {
    for v in VECTORS.iter() {
        let answer = v.answer().unwrap();
        assert_eq!(
            validate_for_kind(v.key, &answer, LayerKind::Sheet),
            Ok(()),
            "{}",
            v.name
        );
    }
}

#[test]
fn the_module_is_the_library() {
    for v in VECTORS.iter() {
        let key: ChunkKey = v.key.parse().unwrap();
        if matches!(key, ChunkKey::Frame(_)) {
            continue;
        }
        let ids = sources(&fixture::frame(), states::compiled(), &key);
        assert_eq!(v.sources().unwrap(), ids, "{}", v.name);
        let tiles = fixture::tiles(&ids);
        let direct = compile(
            &fixture::frame(),
            states::compiled(),
            &key,
            tiles.iter().map(|(id, b)| (*id, b.as_slice())),
        )
        .unwrap();
        assert_eq!(v.answer().unwrap(), direct, "{}", v.name);
    }
}

#[test]
fn records_other_than_one_declared_frame_fail() {
    let req = encode_request(&ModuleRequest {
        origin_utc_ms: 0,
        span_seconds: 0,
        span_index: 0,
        key: "s-4-0-3-4-3".parse().unwrap(),
    });
    let tiles = encode_tiles(&[]).unwrap();
    let record = frame_record::encode(&fixture::record());
    let empty = frame_record::encode(&gx_core::frame_record::FrameRecord::empty(4));
    for inputs in [
        encode_inputs(&[]).unwrap(),
        encode_inputs(&[&record, &record]).unwrap(),
        encode_inputs(&[&empty]).unwrap(),
    ] {
        // The guest kit refuses a wrong number of sections before the
        // module runs; the module refuses an empty record with the reason.
        assert!(run_compile_v2::<WaterModule>(&req, &tiles, &inputs).is_err());
    }
}
