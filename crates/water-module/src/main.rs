//! The water module's command line (W5 brief item 7): list the sources of a
//! key, compile and describe a key natively, find the key holding a place,
//! the tide at a place and time, time a compile, and regenerate the
//! conformance vectors. It calls the same functions the module runs, with
//! the system module's record of frame 4 ([`fixture::record`]) as the
//! layer's frame record.

use std::path::PathBuf;
use std::process::ExitCode;

use gx_core::key::ChunkKey;
use gx_core::sha256::{sha256, to_hex};
use water_module::cli::{describe, key_at, radians, tide_at, Store};
use water_module::{compile, conformance, fixture, sources, states};

const USAGE: &str = "usage:
  water-module sources KEY
  water-module describe KEY (--fixture | --tiles DIR)
  water-module compile KEY (--fixture | --tiles DIR) --out FILE
  water-module tile LAT_DEG LON_DEG LEVEL
  water-module tide LAT_DEG LON_DEG UNIX_SECONDS (--fixture | --tiles DIR)
  water-module bench RUNS KEY... (--fixture | --tiles DIR)
  water-module conformance DIR
  water-module fixture-state FILE

sources lists what the module's gx_sources lists: over the compiled state
map (data/fine-state.3gwm), only the fine tiles it stores, and nothing for
a key whose fine tiles are all dry. --tiles DIR reads a directory
water-tiler wrote (its tiles/ layout) over the directory's own state map
tiles/fine/state.3gwm instead of the compiled one (the grids are its), and
says so. --fixture uses the synthetic fixture tiles on the real grids over
the compiled map.

fixture-state writes the fixture world's state map on the real grids, the
committed data/fine-state.3gwm.

bench times what gx_compile does for each key (decode the tile bytes,
compile, encode), RUNS times, and prints the median, minimum, and maximum
in milliseconds. The tiles are read or made once, before timing.

Every command uses the system module's record of frame 4 as the frame
record.";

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
            for id in sources(&fixture::frame(), states::compiled(), &key) {
                println!("{id:#018x}");
            }
            Ok(())
        }
        "compile" | "describe" => {
            let key = parse_key(args.get(1))?;
            let store = store(&args[2..])?;
            eprintln!("{}", store.note());
            if cmd == "describe" {
                println!("{}", describe(&store, &key)?);
                return Ok(());
            }
            let bytes = store.compile(&key)?;
            eprintln!("{} bytes sha256 {}", bytes.len(), to_hex(&sha256(&bytes)));
            let out = flag(&args[2..], "--out").ok_or(USAGE)?;
            std::fs::write(&out, &bytes).map_err(|e| format!("{out}: {e}"))
        }
        "tile" => {
            let lat = number(args.get(1))?;
            let lon = number(args.get(2))?;
            let level: u8 = args
                .get(3)
                .ok_or(USAGE)?
                .parse()
                .map_err(|e| format!("level: {e}"))?;
            if level > 30 {
                return Err("level: at most 30".into());
            }
            let k = key_at(fixture::FRAME_ID, radians(lat), radians(lon), level);
            println!("{}", ChunkKey::Surface(k));
            Ok(())
        }
        "tide" => {
            let lat = number(args.get(1))?;
            let lon = number(args.get(2))?;
            let t = number(args.get(3))?;
            let store = store(&args[4..])?;
            eprintln!("{}", store.note());
            let h = tide_at(&store, radians(lat), radians(lon), t)?;
            println!("{h:.4}");
            Ok(())
        }
        "bench" => bench(&args[1..]),
        "fixture-state" => {
            let out = args.get(1).ok_or(USAGE)?;
            std::fs::write(out, fixture::state_map().encode()).map_err(|e| format!("{out}: {e}"))
        }
        "conformance" => {
            let dir = PathBuf::from(args.get(1).ok_or(USAGE)?);
            conformance::write(&dir)
        }
        _ => Err(USAGE.to_string()),
    }
}

/// `bench RUNS KEY... (--fixture | --tiles DIR)`: see [`USAGE`].
fn bench(args: &[String]) -> Result<(), String> {
    let runs: usize = args
        .first()
        .ok_or(USAGE)?
        .parse()
        .map_err(|e| format!("runs: {e}"))?;
    let opts = args
        .iter()
        .position(|a| a.starts_with("--"))
        .unwrap_or(args.len());
    let store = store(&args[opts..])?;
    println!("{}", store.note());
    let states = store.states()?;
    let frame = fixture::frame();
    for k in &args[1..opts] {
        let key = parse_key(Some(k))?;
        let ids = sources(&frame, &states, &key);
        let encoded = store.read(&ids)?;
        let mut times = Vec::with_capacity(runs);
        let mut out = Vec::new();
        for _ in 0..runs.max(1) {
            let start = std::time::Instant::now();
            out = compile(
                &frame,
                &states,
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

fn number(s: Option<&String>) -> Result<f64, String> {
    s.ok_or(USAGE)?.parse().map_err(|e| format!("{e}"))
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
