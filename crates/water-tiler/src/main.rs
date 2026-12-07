//! `water-tiler`: builds the coarse tile pyramids and uploads them to a hub
//! (`client-compute.md` section 5.3).
//!
//! ```text
//! water-tiler finish <dir> [--grid ROWSxCOLS] [--threads N]
//! water-tiler synth <dir> [--grid ROWSxCOLS] [--threads N]
//! water-tiler upload <dir>
//! ```
//!
//! `finish` builds, for every kind whose base level tiles are in `<dir>`,
//! the levels above its base level, then `manifest.bin` and
//! `summary.json`. `synth` writes the base level tiles of the synthetic
//! world for every kind, then runs `finish`. Both use the 43200 by 86400
//! grid unless `--grid` names a smaller one of the same layout. `upload`
//! reads `GX_HUB_URL` and `GX_API_KEY` from the environment.

use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

use gx_core::sha256::to_hex;
use water_tiler::pyramid::{finish, Options, Report};
use water_tiler::synth::synth;
use water_tiler::upload::{upload, Hub};
use water_tiles::Grid;

const USAGE: &str = "usage:
  water-tiler finish <dir> [--grid ROWSxCOLS] [--threads N]
  water-tiler synth <dir> [--grid ROWSxCOLS] [--threads N]
  water-tiler upload <dir>";

fn main() -> ExitCode {
    let args: Vec<String> = std::env::args().skip(1).collect();
    match run(&args) {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("water-tiler: {e}");
            ExitCode::FAILURE
        }
    }
}

fn run(args: &[String]) -> Result<(), String> {
    match args.first().map(String::as_str) {
        Some("finish") => {
            let (dir, grid, opts) = parse(&args[1..])?;
            let start = Instant::now();
            let r = finish(&dir, grid, opts).map_err(|e| e.to_string())?;
            print_report("finish", &r, start);
            Ok(())
        }
        Some("synth") => {
            let (dir, grid, opts) = parse(&args[1..])?;
            let start = Instant::now();
            let (r, written, skipped) = synth(&dir, grid, opts).map_err(|e| e.to_string())?;
            println!("synth: base levels: {written} tiles written, {skipped} already present");
            print_report("synth", &r, start);
            Ok(())
        }
        Some("upload") => {
            let [dir] = &args[1..] else {
                return Err(USAGE.into());
            };
            let hub = Hub::from_env().map_err(|e| e.to_string())?;
            let r = upload(&PathBuf::from(dir), hub, true).map_err(|e| e.to_string())?;
            println!(
                "upload: {} tiles, {} sent, {} skipped, {} bytes sent",
                r.tiles, r.sent, r.skipped, r.bytes_sent
            );
            println!("manifest {}", to_hex(&r.manifest_hash));
            Ok(())
        }
        _ => Err(USAGE.into()),
    }
}

fn print_report(what: &str, r: &Report, start: Instant) {
    println!(
        "{what}: {} tiles ({} coarse written, {} already present), {} tile bytes, {:.2} s",
        r.tiles,
        r.written,
        r.skipped,
        r.bytes,
        start.elapsed().as_secs_f64()
    );
    println!("manifest {}", to_hex(&r.manifest_hash));
}

fn parse(args: &[String]) -> Result<(PathBuf, Grid, Options), String> {
    let mut positional = Vec::new();
    let mut grid = Grid::WATER;
    let mut opts = Options {
        progress: true,
        ..Options::default()
    };
    let mut it = args.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "--grid" => {
                let v = it.next().ok_or(USAGE)?;
                let (r, c) = v.split_once('x').ok_or_else(|| format!("--grid: {v}"))?;
                let parse = |s: &str| s.parse::<u32>().map_err(|_| format!("--grid: {v}"));
                grid = Grid::new(parse(r)?, parse(c)?)
                    .ok_or_else(|| format!("--grid: {v} is not a pyramid grid"))?;
            }
            "--threads" => {
                let v = it.next().ok_or(USAGE)?;
                opts.threads = v.parse().map_err(|_| format!("--threads: {v}"))?;
            }
            _ => positional.push(a),
        }
    }
    let [dir] = positional[..] else {
        return Err(USAGE.into());
    };
    Ok((PathBuf::from(dir), grid, opts))
}
