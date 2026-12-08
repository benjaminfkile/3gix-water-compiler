//! The ice module's command line: list the sources of a key, compile and
//! describe a key natively over the fixture tiles, find the key holding a
//! place, time a compile, and regenerate the conformance vectors. It calls
//! the same functions the module runs, with the system module's record of
//! frame 4 (`water_module::fixture::record`) as the layer's frame record,
//! over the compiled state map.

use std::path::PathBuf;
use std::process::ExitCode;

use gx_core::key::ChunkKey;
use gx_core::sha256::{sha256, to_hex};
use gx_core::sheet::Sheet;
use ice_module::{compile, conformance, sources};
use water_module::cli::{key_at, radians};
use water_module::{fixture, states};

const USAGE: &str = "usage:
  ice-module sources KEY
  ice-module describe KEY
  ice-module compile KEY --out FILE
  ice-module tile LAT_DEG LON_DEG LEVEL
  ice-module bench RUNS KEY...
  ice-module conformance DIR
  ice-module fixture-limits FILE

Every command reads the synthetic fixture tiles of the water module on the
real grids over the compiled state map, with the system module's record of
frame 4 as the frame record. bench times what gx_compile does for each key
(decode the tile bytes, compile, encode), RUNS times, and prints the
median, minimum, and maximum in milliseconds; the tiles are made once,
before timing.

fixture-limits writes the sea ice limits of the water module's fixture
tiles of kind 5 on the real grid, the committed data/sea-ice-limits.3gsl.";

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

fn answer(key: &ChunkKey) -> Result<Vec<u8>, String> {
    let ids = sources(&fixture::frame(), states::compiled(), key);
    let tiles = fixture::tiles(&ids);
    compile(
        &fixture::frame(),
        states::compiled(),
        key,
        tiles.iter().map(|(i, b)| (*i, b.as_slice())),
    )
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
        "describe" => {
            let key = parse_key(args.get(1))?;
            let bytes = answer(&key)?;
            let ChunkKey::Surface(sk) = key else {
                println!("{key}: {} bytes", bytes.len());
                return Ok(());
            };
            match gx_core::sheet::decode(&sk, &bytes).map_err(|e| e.to_string())? {
                Sheet::Empty(_) if gx_core::sheet::ends(&bytes) => {
                    println!("{key}: the empty sheet tile, flagged ENDS")
                }
                Sheet::Empty(_) => println!("{key}: the empty sheet tile"),
                Sheet::Tile(t) => {
                    let present = t.presence.iter().filter(|&&p| p > 0).count();
                    let lo = t.top.iter().copied().fold(f32::INFINITY, f32::min);
                    let hi = t.top.iter().copied().fold(f32::NEG_INFINITY, f32::max);
                    println!(
                        "{key}: {} bytes, present at {:.3} of the vertices, top {lo:.3} to {hi:.3} m, {} rhythms",
                        bytes.len(),
                        present as f64 / t.presence.len() as f64,
                        t.rhythm_rates.len()
                    );
                }
            }
            Ok(())
        }
        "compile" => {
            let key = parse_key(args.get(1))?;
            let bytes = answer(&key)?;
            eprintln!("{} bytes sha256 {}", bytes.len(), to_hex(&sha256(&bytes)));
            let out = flag(&args[2..], "--out").ok_or(USAGE)?;
            std::fs::write(&out, &bytes).map_err(|e| format!("{out}: {e}"))
        }
        "tile" => {
            let num = |i: usize| -> Result<f64, String> {
                args.get(i)
                    .ok_or(USAGE)?
                    .parse()
                    .map_err(|e| format!("{e}"))
            };
            let level: u8 = args
                .get(3)
                .ok_or(USAGE)?
                .parse()
                .map_err(|e| format!("level: {e}"))?;
            let k = key_at(fixture::FRAME_ID, radians(num(1)?), radians(num(2)?), level);
            println!("{}", ChunkKey::Surface(k));
            Ok(())
        }
        "bench" => bench(&args[1..]),
        "conformance" => {
            let dir = PathBuf::from(args.get(1).ok_or(USAGE)?);
            conformance::write(&dir)
        }
        "fixture-limits" => {
            let out = args.get(1).ok_or(USAGE)?;
            let l = ice_module::conformance::fixture_limits()?;
            std::fs::write(out, l.encode()).map_err(|e| format!("{out}: {e}"))
        }
        _ => Err(USAGE.to_string()),
    }
}

/// `bench RUNS KEY...`: see [`USAGE`].
fn bench(args: &[String]) -> Result<(), String> {
    let runs: usize = args
        .first()
        .ok_or(USAGE)?
        .parse()
        .map_err(|e| format!("runs: {e}"))?;
    let frame = fixture::frame();
    for k in &args[1..] {
        let key = parse_key(Some(k))?;
        let encoded = fixture::tiles(&sources(&frame, states::compiled(), &key));
        let mut times = Vec::with_capacity(runs);
        let mut out = Vec::new();
        for _ in 0..runs.max(1) {
            let start = std::time::Instant::now();
            out = compile(
                &frame,
                states::compiled(),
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
