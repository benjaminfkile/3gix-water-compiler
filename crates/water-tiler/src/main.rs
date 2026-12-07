//! `water-tiler`: builds the coarse tile pyramids and uploads them to a hub
//! (`client-compute.md` section 5.3).
//!
//! ```text
//! water-tiler finish <dir> [--grid ROWSxCOLS] [--threads N]
//! water-tiler synth <dir> [--grid ROWSxCOLS] [--threads N]
//! water-tiler upload <dir>
//! water-tiler geoid FILE OUT [--box LAT_MIN,LAT_MAX,LON_MIN,LON_MAX] [--grid ROWSxCOLS] [--threads N]
//! water-tiler sea-surface FILE OUT [--box ...] [--grid ...] [--threads N]
//! water-tiler tides DIR OUT [--box ...] [--grid ...] [--threads N]
//! water-tiler optics DIR OUT [--box ...] [--grid ...] [--threads N]
//! water-tiler sample OUT KIND LAT LON [--grid ROWSxCOLS]
//! water-tiler land-water-band BAND RAW_DIR GEOID_DIR OUT [--box ...] [--threads N]
//! water-tiler land-water-done BAND OUT
//! water-tiler land-water-finish OUT [--threads N]
//! ```
//!
//! `land-water-band` cuts one band of four degrees of latitude of the fine
//! tiles ([`water_tiler::land_water`]) from the raw GLO-30 tiles in
//! `RAW_DIR` and the geoid cut in `GEOID_DIR`; with `--box` only the level
//! 0 tiles touching the box, and the band is not marked done.
//! `land-water-done` exits 0 when a band is done, 1 otherwise.
//! `land-water-finish` builds the fine levels above 4, `presence-fine.bin`,
//! then runs `finish` on the directory so one manifest lists the fine tiles
//! and every coarse kind present.
//!
//! `geoid`, `sea-surface`, `tides`, and `optics` read a measured dataset
//! (the modules [`water_tiler::geoid`], [`water_tiler::sea_surface`],
//! [`water_tiler::tides`], [`water_tiler::optics`]) and write the base level
//! tiles of its kind into `OUT`, only those touching `--box` (degrees) when
//! it is given; `finish` then builds the rest once the whole base level is
//! there. `sample` prints every channel of a kind (by name) at one point
//! (degrees) from the base level tiles in `OUT`, to check a cut.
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
use water_tiler::source::{cut, Region, SourceGrid};
use water_tiler::synth::{synth, synth_fine};
use water_tiler::upload::{upload, Hub};
use water_tiler::{geoid, land_water, optics, sea_surface, tides};
use water_tiles::coarse::{CONSTITUENTS, GEOID, SEA_SURFACE, TIDES, WATER_OPTICS};
use water_tiles::Grid;
use water_tiles::Kind;

const USAGE: &str = "usage:
  water-tiler finish <dir> [--grid ROWSxCOLS] [--threads N]
  water-tiler synth <dir> [--grid ROWSxCOLS] [--threads N]
  water-tiler upload <dir>
  water-tiler geoid FILE OUT [--box LAT_MIN,LAT_MAX,LON_MIN,LON_MAX] [--grid ROWSxCOLS] [--threads N]
  water-tiler sea-surface FILE OUT [--box ...] [--grid ROWSxCOLS] [--threads N]
  water-tiler tides DIR OUT [--box ...] [--grid ROWSxCOLS] [--threads N]
  water-tiler optics DIR OUT [--box ...] [--grid ROWSxCOLS] [--threads N]
  water-tiler sample OUT KIND LAT LON [--grid ROWSxCOLS]
  water-tiler land-water-band BAND RAW_DIR GEOID_DIR OUT [--box LAT_MIN,LAT_MAX,LON_MIN,LON_MAX] [--threads N]
  water-tiler land-water-done BAND OUT
  water-tiler land-water-finish OUT [--threads N]";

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
            let fine = synth_fine(&dir, opts.threads).map_err(|e| e.to_string())?;
            println!("synth: {fine} fine level 0 tiles");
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
        Some(cmd @ ("geoid" | "sea-surface" | "tides" | "optics")) => cut_command(cmd, &args[1..]),
        Some("sample") => sample_command(&args[1..]),
        Some("land-water-band") => land_water_band(&args[1..]),
        Some("land-water-done") => {
            let [band, out] = &args[1..] else {
                return Err(USAGE.into());
            };
            let band: u32 = band.parse().map_err(|_| format!("band: {band}"))?;
            if land_water::band_done(&PathBuf::from(out), band) {
                Ok(())
            } else {
                std::process::exit(1)
            }
        }
        Some("land-water-finish") => {
            let (dir, _, opts) = parse(&args[1..])?;
            let start = Instant::now();
            let f = land_water::finish(&dir, opts.threads).map_err(|e| e.to_string())?;
            println!(
                "land-water-finish: {} fine tiles, {} level 0, {} bytes, {:.2} s",
                f.tiles,
                f.level0,
                f.bytes,
                start.elapsed().as_secs_f64()
            );
            let r = finish(&dir, Grid::WATER, opts).map_err(|e| e.to_string())?;
            print_report("land-water-finish", &r, start);
            Ok(())
        }
        _ => Err(USAGE.into()),
    }
}

/// Cuts one band of fine tiles.
fn land_water_band(args: &[String]) -> Result<(), String> {
    let mut rest = Vec::new();
    let mut region = None;
    let mut it = args.iter();
    while let Some(a) = it.next() {
        if a == "--box" {
            let v = it.next().ok_or(USAGE)?;
            region = Some(Region::parse(v).map_err(|e| e.to_string())?);
        } else {
            rest.push(a.clone());
        }
    }
    let (positional, _, opts) = parse_many(&rest)?;
    let [band, raw, geoid, out] = &positional[..] else {
        return Err(USAGE.into());
    };
    let band = band.to_string_lossy();
    let band: u32 = band.parse().map_err(|_| format!("band: {band}"))?;
    let start = Instant::now();
    let w = land_water::cut_band(band, raw, geoid, out, region.as_ref(), opts.threads)
        .map_err(|e| e.to_string())?;
    let bytes: u64 = w.entries.iter().map(|e| e.length).sum();
    println!(
        "land-water-band {band}: {} tiles, {} level 0 with water, {bytes} bytes, {:.2} s",
        w.entries.len(),
        w.level0.len(),
        start.elapsed().as_secs_f64()
    );
    Ok(())
}

/// Prints every channel of a kind at one point of a cut.
fn sample_command(args: &[String]) -> Result<(), String> {
    let (positional, grid, _) = parse_many(args)?;
    let [out, kind, lat, lon] = &positional[..] else {
        return Err(USAGE.into());
    };
    let name = kind.to_string_lossy();
    let kind = Kind::from_name(&name).ok_or_else(|| format!("no kind named {name}"))?;
    let deg = |p: &PathBuf| {
        let s = p.to_string_lossy();
        s.parse::<f64>()
            .map_err(|_| format!("not a number of degrees: {s}"))
    };
    let (lat, lon) = (deg(lat)?, deg(lon)?);
    let v = water_tiler::probe::sample_point(out, grid, kind, lat, lon)?;
    for (ch, x) in v.iter().enumerate() {
        println!("channel {ch}: {x}");
    }
    if kind.id == TIDES.id {
        for (k, c) in CONSTITUENTS.iter().enumerate() {
            let (re, im) = (v[2 * k], v[2 * k + 1]);
            println!(
                "{c}: amplitude {:.2} cm, phase {:.2} degrees",
                re.hypot(im) * 100.0,
                im.atan2(re).to_degrees().rem_euclid(360.0)
            );
        }
    }
    Ok(())
}

/// Reads one dataset and writes its kind's base level tiles.
fn cut_command(cmd: &str, args: &[String]) -> Result<(), String> {
    let mut rest = Vec::new();
    let mut region = None;
    let mut it = args.iter();
    while let Some(a) = it.next() {
        if a == "--box" {
            let v = it.next().ok_or(USAGE)?;
            region = Some(Region::parse(v).map_err(|e| e.to_string())?);
        } else {
            rest.push(a.clone());
        }
    }
    let (positional, grid, opts) = parse_many(&rest)?;
    let [input, out] = &positional[..] else {
        return Err(USAGE.into());
    };
    let start = Instant::now();
    let e = |e: water_tiler::source::SourceError| e.to_string();
    let (kind, src): (&Kind, SourceGrid) = match cmd {
        "geoid" => (
            &GEOID,
            geoid::read(input, geoid::Layout::EGM2008_2_5).map_err(e)?,
        ),
        "sea-surface" => (
            &SEA_SURFACE,
            sea_surface::read(input, sea_surface::Layout::DTU21_1MIN).map_err(e)?,
        ),
        "tides" => (
            &TIDES,
            tides::read(input, tides::Layout::EOT20, opts.threads).map_err(e)?,
        ),
        _ => (
            &WATER_OPTICS,
            optics::read(input, optics::Layout::MODIS_4KM, opts.threads).map_err(e)?,
        ),
    };
    println!(
        "{cmd}: read {} by {} points, {:.2} s",
        src.rows,
        src.cols,
        start.elapsed().as_secs_f64()
    );
    let (written, skipped) =
        cut(out, grid, kind, &src, region.as_ref(), opts.threads).map_err(e)?;
    println!(
        "{cmd}: base level: {written} tiles written, {skipped} already present, {:.2} s",
        start.elapsed().as_secs_f64()
    );
    Ok(())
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
    let (positional, grid, opts) = parse_many(args)?;
    let [dir] = &positional[..] else {
        return Err(USAGE.into());
    };
    Ok((dir.clone(), grid, opts))
}

fn parse_many(args: &[String]) -> Result<(Vec<PathBuf>, Grid, Options), String> {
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
            _ => positional.push(PathBuf::from(a)),
        }
    }
    Ok((positional, grid, opts))
}
