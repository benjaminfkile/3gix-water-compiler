//! The waves module's command line: list the sources of a key in a span,
//! compile and describe a key natively, time a compile, and regenerate
//! the conformance vectors. It calls the same functions the module runs,
//! with the system module's record of frame 4 ([`fixture::record`]) as the
//! layer's frame record.

use std::path::PathBuf;
use std::process::ExitCode;

use gx_core::key::ChunkKey;
use gx_core::sha256::{sha256, to_hex};
use waves_module::cli::{describe, Store};
use waves_module::{conformance, fixture, sources, GRID};

const USAGE: &str = "usage:
  waves-module sources KEY SPAN
  waves-module describe KEY SPAN (--fixture | --tiles DIR)
  waves-module compile KEY SPAN (--fixture | --tiles DIR) --out FILE
  waves-module bench RUNS SPAN KEY... (--fixture | --tiles DIR)
  waves-module conformance DIR

SPAN is the span index of the request: the month is SPAN mod 12, 0 being
January. --tiles DIR reads a directory water-tiler wrote (its tiles/
layout) on the real grid; --fixture uses the synthetic fixture tiles.

bench times what gx_compile does for each key (decode the tile bytes,
compile, encode), RUNS times, and prints the median, minimum, and maximum
in milliseconds. The tiles are read or made once, before timing.";

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match run(&args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("{e}");
            ExitCode::FAILURE
        }
    }
}

fn run(args: &[String]) -> Result<(), String> {
    let cmd = args.first().ok_or(USAGE)?;
    match cmd.as_str() {
        "sources" => {
            let key = parse_key(args.get(1))?;
            let span = parse_span(args.get(2))?;
            for id in sources(&GRID, &fixture::frame(), span, &key) {
                println!("{id:#018x}");
            }
            Ok(())
        }
        "compile" | "describe" => {
            let key = parse_key(args.get(1))?;
            let span = parse_span(args.get(2))?;
            let store = store(&args[3..])?;
            if cmd == "describe" {
                println!("{}", describe(&store, span, &key)?);
                return Ok(());
            }
            let bytes = store.compile(span, &key)?;
            eprintln!("{} bytes sha256 {}", bytes.len(), to_hex(&sha256(&bytes)));
            let out = flag(&args[3..], "--out").ok_or(USAGE)?;
            std::fs::write(&out, &bytes).map_err(|e| format!("{out}: {e}"))
        }
        "bench" => bench(&args[1..]),
        "conformance" => {
            let dir = PathBuf::from(args.get(1).ok_or(USAGE)?);
            conformance::write(&dir)
        }
        _ => Err(USAGE.to_string()),
    }
}

/// `bench RUNS SPAN KEY... (--fixture | --tiles DIR)`: see [`USAGE`].
fn bench(args: &[String]) -> Result<(), String> {
    let runs: usize = args
        .first()
        .ok_or(USAGE)?
        .parse()
        .map_err(|e| format!("runs: {e}"))?;
    let span = parse_span(args.get(1))?;
    let opts = args
        .iter()
        .position(|a| a.starts_with("--"))
        .unwrap_or(args.len());
    let store = store(&args[opts..])?;
    let frame = fixture::frame();
    for k in &args[2.min(opts)..opts] {
        let key = parse_key(Some(k))?;
        let encoded = store.read(&sources(&GRID, &frame, span, &key))?;
        let mut times = Vec::with_capacity(runs);
        let mut out = Vec::new();
        for _ in 0..runs.max(1) {
            let start = std::time::Instant::now();
            out = waves_module::compile(
                &GRID,
                &frame,
                span,
                &key,
                encoded.iter().map(|(id, b)| (*id, b.as_slice())),
            )?;
            times.push(start.elapsed().as_secs_f64() * 1e3);
        }
        times.sort_by(f64::total_cmp);
        println!(
            "{key} tiles {} bytes {} sha256 {} median {:.2} ms min {:.2} max {:.2}",
            encoded.len(),
            out.len(),
            &to_hex(&sha256(&out))[..16],
            times[times.len() / 2],
            times[0],
            times[times.len() - 1]
        );
    }
    Ok(())
}

fn store(args: &[String]) -> Result<Store, String> {
    if args.iter().any(|a| a == "--fixture") {
        return Ok(Store::Fixture);
    }
    Ok(Store::Dir(PathBuf::from(
        flag(args, "--tiles").ok_or(USAGE)?,
    )))
}

fn parse_span(s: Option<&String>) -> Result<u64, String> {
    s.ok_or(USAGE)?.parse().map_err(|e| format!("span: {e}"))
}

fn parse_key(s: Option<&String>) -> Result<ChunkKey, String> {
    s.ok_or(USAGE)?
        .parse::<ChunkKey>()
        .map_err(|e| format!("key: {e}"))
}

fn flag(args: &[String], name: &str) -> Option<String> {
    args.iter()
        .position(|a| a == name)
        .and_then(|i| args.get(i + 1).cloned())
}
