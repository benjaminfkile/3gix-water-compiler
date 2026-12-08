//! `water-tiler`: builds the coarse tile pyramids and uploads them to a hub
//! (`client-compute.md` section 5.3).
//!
//! ```text
//! water-tiler finish <dir> [--grid ROWSxCOLS] [--threads N]
//! water-tiler synth <dir> [--grid ROWSxCOLS] [--fine-grid ROWSxCOLS] [--threads N]
//! water-tiler upload <dir>
//! water-tiler geoid FILE OUT [--box LAT_MIN,LAT_MAX,LON_MIN,LON_MAX] [--grid ROWSxCOLS] [--threads N]
//! water-tiler sea-surface FILE OUT [--box ...] [--grid ...] [--threads N]
//! water-tiler tides DIR OUT [--box ...] [--grid ...] [--threads N]
//! water-tiler optics DIR OUT [--box ...] [--grid ...] [--threads N]
//! water-tiler sea-ice NORTH_FILE SOUTH_FILE OUT [--box ...] [--grid ...] [--threads N]
//! water-tiler waves FILE OUT [--box ...] [--grid ...] [--threads N]
//! water-tiler sample OUT KIND LAT LON [--grid ROWSxCOLS]
//! water-tiler sea-ice-limits OUT FILE [--grid ROWSxCOLS]
//! water-tiler land-water-band BAND RAW_DIR GEOID_DIR OUT [--box ...] [--grid ROWSxCOLS] [--threads N] [--lake-depth INDEX [--lake-depth-dir DIR]] [--ice-south FILE] [--ice-north FILE] [--glaciers DIR]
//! water-tiler land-water-done BAND OUT [--lake-depth INDEX] [--ice-south FILE] [--ice-north FILE] [--glaciers DIR]
//! water-tiler lake-depth-index DIR OUT
//! water-tiler land-water-finish OUT [--grid ROWSxCOLS] [--fine-grid ROWSxCOLS] [--threads N] [--ice-south FILE] [--ice-north FILE] [--glaciers DIR]
//! water-tiler ice-sample FILE (south|north) LAT LON
//! water-tiler glacier SHP DBF RGI_ID
//! ```
//!
//! `glacier` reads one region of the Randolph Glacier Inventory
//! ([`water_tiler::glaciers`]) and prints one glacier's attributes, the
//! estimate (`h_mean`), its window on level 0 of the fine
//! grid, the samples inside, `D`, and the largest thickness, to check
//! against the real files.
//!
//! `ice-sample` reads a BedMachine file as the south or the north sheet
//! ([`water_tiler::ice_sheet`]) and prints the class, top, and thickness
//! at one point (degrees), or that the point is outside the grid.
//!
//! `land-water-band` cuts one band of four degrees of latitude of the fine
//! tiles ([`water_tiler::land_water`]) from the raw GLO-30 tiles in
//! `RAW_DIR` and the geoid cut in `GEOID_DIR`; with `--box` only the level
//! 0 tiles touching the box, and the band is not marked done. It writes a
//! level 0 tile only when it is neither all dry nor all ocean.
//! With `--lake-depth INDEX` lake and river samples take their depth from
//! GLOBathy ([`water_tiler::lake_depth`]), the rasters found beside the
//! index or under `--lake-depth-dir`; a band done with the other setting
//! is an error. `land-water-done` exits 0 when a band is done, 1 otherwise,
//! and exits 2 when it was done with a lake depth setting other than the
//! one given. `--ice-south FILE` and `--ice-north FILE` name the
//! BedMachine files of the two ice sheets ([`water_tiler::ice_sheet`]),
//! either, both, or neither: a band cuts them into its level 0 tiles and
//! marks the inside of a sheet coarse, `land-water-finish` takes the level
//! 4 samples of coarse places from them, and all three commands must be
//! given the same files as the bands were cut with (an error, exit 2 for
//! `land-water-done`, otherwise). `--glaciers DIR` names a directory of
//! the inventory's region pairs ([`water_tiler::glaciers::GlacierDir`]): a
//! band cuts the glaciers into its level 0 tiles, and the three commands
//! check it against the setting the bands recorded as they check the ice
//! sheet files. `lake-depth-index` writes the index of the GLOBathy rasters
//! under `DIR` to `OUT`, or lists every file whose header is not the
//! layout and writes nothing.
//! `land-water-finish` builds the fine levels 1 to 10 and the state map
//! (`tiles/fine/state.3gwm`), then runs `finish` on the directory so one
//! manifest lists the fine tiles and every coarse kind present (the state
//! map is not a source tile: it is compiled into the water module). On `land-water-band` `--grid` names a smaller fine grid of the
//! same layout ([`water_tiler::land_water::fine_grid`]), for tests;
//! `land-water-finish` takes the options of `synth`: `--fine-grid` for the
//! fine grid and `--grid` for the coarse one, so it finishes a directory
//! `synth` made on small grids.
//!
//! `geoid`, `sea-surface`, `tides`, and `optics` read a measured dataset
//! (the modules [`water_tiler::geoid`], [`water_tiler::sea_surface`],
//! [`water_tiler::tides`], [`water_tiler::optics`]) and write the base level
//! tiles of its kind into `OUT`, only those touching `--box` (degrees) when
//! it is given; `finish` then builds the rest once the whole base level is
//! there. `sea-ice` reads the two files of the NOAA/NSIDC sea ice
//! concentration record, north then south ([`water_tiler::sea_ice`]), and
//! writes the base level tiles of kind 5 the same way. `waves` reads the
//! twelve mean months of ERA5 waves ([`water_tiler::waves`]) and writes
//! the base level tiles of kinds 16 to 27 the same way. `sample` prints every channel of a kind (by name) at one point
//! (degrees) from the base level tiles in `OUT`, to check a cut.
//!
//! `sea-ice-limits` reads every base level tile of kind 5 in `OUT` and
//! writes to `FILE` the two latitudes outside which sea ice can occur
//! ([`water_tiles::sea_ice_limits`]), the file the ice module compiles in
//! (its `data/sea-ice-limits.3gsl`), and prints them in degrees.
//!
//! `finish` builds, for every kind whose base level tiles are in `<dir>`,
//! the levels above its base level, then `manifest.bin` and
//! `summary.json`. `synth` writes the base level tiles of the synthetic
//! world for every kind, then runs `finish`; before that it builds the
//! synthetic fine world's whole fine pyramid and state map on the fine grid,
//! or the smaller fine grid `--fine-grid` names. Both use the 43200 by 86400
//! grid unless `--grid` names a smaller one of the same layout. `upload`
//! reads `GX_HUB_URL` and `GX_API_KEY` from the environment.

use std::path::PathBuf;
use std::process::ExitCode;
use std::time::Instant;

use gx_core::sha256::to_hex;
use water_tiler::glaciers::GlacierDir;
use water_tiler::lake_depth::{self, LakeDepth};
use water_tiler::land_water::IceFiles;
use water_tiler::pyramid::{finish, Options, Report};
use water_tiler::source::{cut, Region, SourceGrid};
use water_tiler::synth::{synth, synth_fine};
use water_tiler::upload::{upload, Hub};
use water_tiler::{geoid, land_water, optics, sea_surface, tides};
use water_tiles::coarse::{CONSTITUENTS, GEOID, SEA_SURFACE, TIDES, WATER_OPTICS};
use water_tiles::sea_ice_limits::SeaIceLimits;
use water_tiles::Grid;
use water_tiles::Kind;

const USAGE: &str = "usage:
  water-tiler finish <dir> [--grid ROWSxCOLS] [--threads N]
  water-tiler synth <dir> [--grid ROWSxCOLS] [--fine-grid ROWSxCOLS] [--threads N]
  water-tiler upload <dir>
  water-tiler geoid FILE OUT [--box LAT_MIN,LAT_MAX,LON_MIN,LON_MAX] [--grid ROWSxCOLS] [--threads N]
  water-tiler sea-surface FILE OUT [--box ...] [--grid ROWSxCOLS] [--threads N]
  water-tiler tides DIR OUT [--box ...] [--grid ROWSxCOLS] [--threads N]
  water-tiler optics DIR OUT [--box ...] [--grid ROWSxCOLS] [--threads N]
  water-tiler sea-ice NORTH_FILE SOUTH_FILE OUT [--box ...] [--grid ROWSxCOLS] [--threads N]
  water-tiler waves FILE OUT [--box ...] [--grid ROWSxCOLS] [--threads N]
  water-tiler sample OUT KIND LAT LON [--grid ROWSxCOLS]
  water-tiler sea-ice-limits OUT FILE [--grid ROWSxCOLS]
  water-tiler land-water-band BAND RAW_DIR GEOID_DIR OUT [--box LAT_MIN,LAT_MAX,LON_MIN,LON_MAX] [--grid ROWSxCOLS] [--threads N] [--lake-depth INDEX [--lake-depth-dir DIR]] [--ice-south FILE] [--ice-north FILE] [--glaciers DIR]
  water-tiler land-water-done BAND OUT [--lake-depth INDEX] [--ice-south FILE] [--ice-north FILE] [--glaciers DIR]
  water-tiler lake-depth-index DIR OUT
  water-tiler land-water-finish OUT [--grid ROWSxCOLS] [--fine-grid ROWSxCOLS] [--threads N] [--ice-south FILE] [--ice-north FILE] [--glaciers DIR]
  water-tiler ice-sample FILE (south|north) LAT_DEG LON_DEG
  water-tiler glacier SHP DBF RGI_ID";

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
            let (rest, fine_grid, _) = parse_fine(&args[1..], "--fine-grid")?;
            let (dir, grid, opts) = parse(&rest)?;
            let start = Instant::now();
            let f = synth_fine(&dir, &fine_grid, opts.threads).map_err(|e| e.to_string())?;
            print_fine("synth", &f, start);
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
        Some("sea-ice") => sea_ice_command(&args[1..]),
        Some("waves") => waves_command(&args[1..]),
        Some("sample") => sample_command(&args[1..]),
        Some("sea-ice-limits") => sea_ice_limits_command(&args[1..]),
        Some("ice-sample") => ice_sample(&args[1..]),
        Some("glacier") => glacier(&args[1..]),
        Some("land-water-band") => land_water_band(&args[1..]),
        Some("land-water-done") => {
            let (args, glaciers) = take_glaciers(&args[1..])?;
            let (args, ice) = take_ice(&args)?;
            let (positional, depth) = take_depth(&args)?;
            let [band, out] = &positional[..] else {
                return Err(USAGE.into());
            };
            let band: u32 = band.parse().map_err(|_| format!("band: {band}"))?;
            let hash = depth.as_ref().map(LakeDepth::sha256);
            let ice = ice.hashes().map_err(|e| e.to_string())?;
            let glaciers = glaciers
                .as_ref()
                .map(GlacierDir::sha256)
                .transpose()
                .map_err(|e| e.to_string())?;
            // Exit 1 is reserved for not done: a band done with the other
            // setting exits 2.
            match land_water::band_done_glaciers(&PathBuf::from(out), band, hash, &ice, glaciers) {
                Ok(true) => Ok(()),
                Ok(false) => std::process::exit(1),
                Err(e) => {
                    eprintln!("water-tiler: {e}");
                    std::process::exit(2)
                }
            }
        }
        Some("lake-depth-index") => {
            let [dir, out] = &args[1..] else {
                return Err(USAGE.into());
            };
            let start = Instant::now();
            match lake_depth::build_index(&PathBuf::from(dir), &PathBuf::from(out)) {
                Ok(n) => {
                    println!(
                        "lake-depth-index: {n} lakes, {:.2} s",
                        start.elapsed().as_secs_f64()
                    );
                    Ok(())
                }
                Err(errors) => {
                    for e in &errors {
                        eprintln!("water-tiler: {e}");
                    }
                    Err(format!(
                        "lake-depth-index: {} files are not the GLOBathy layout; no index written",
                        errors.len()
                    ))
                }
            }
        }
        Some("land-water-finish") => {
            // The same grid options as synth: --fine-grid for the fine
            // pyramid, --grid for the coarse pyramids finished with it.
            let (args, glaciers) = take_glaciers(&args[1..])?;
            let (args, ice) = take_ice(&args)?;
            let (rest, fine_grid, _) = parse_fine(&args, "--fine-grid")?;
            let (dir, grid, opts) = parse(&rest)?;
            let start = Instant::now();
            let f = land_water::finish_glaciers(
                &dir,
                &fine_grid,
                &ice,
                glaciers.as_ref(),
                opts.threads,
            )
            .map_err(|e| e.to_string())?;
            print_fine("land-water-finish", &f, start);
            let r = finish(&dir, grid, opts).map_err(|e| e.to_string())?;
            print_report("land-water-finish", &r, start);
            Ok(())
        }
        _ => Err(USAGE.into()),
    }
}

/// Takes `--lake-depth INDEX` and `--lake-depth-dir DIR` out of `args`;
/// returns the other arguments and the index loaded, if named.
fn take_depth(args: &[String]) -> Result<(Vec<String>, Option<LakeDepth>), String> {
    let mut rest = Vec::new();
    let (mut index, mut dir) = (None, None);
    let mut it = args.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "--lake-depth" => index = Some(PathBuf::from(it.next().ok_or(USAGE)?)),
            "--lake-depth-dir" => dir = Some(PathBuf::from(it.next().ok_or(USAGE)?)),
            _ => rest.push(a.clone()),
        }
    }
    let depth = match index {
        Some(i) => Some(LakeDepth::load(&i, dir.as_deref()).map_err(|e| e.to_string())?),
        None if dir.is_some() => return Err("--lake-depth-dir needs --lake-depth".into()),
        None => None,
    };
    Ok((rest, depth))
}

/// Takes `--glaciers DIR` out of `args`; returns the other arguments and
/// the directory's region pairs, if named.
fn take_glaciers(args: &[String]) -> Result<(Vec<String>, Option<GlacierDir>), String> {
    let mut rest = Vec::new();
    let mut dir = None;
    let mut it = args.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "--glaciers" => dir = Some(PathBuf::from(it.next().ok_or(USAGE)?)),
            _ => rest.push(a.clone()),
        }
    }
    let dir = dir
        .map(|d| GlacierDir::open(&d))
        .transpose()
        .map_err(|e| e.to_string())?;
    Ok((rest, dir))
}

/// Takes `--ice-south FILE` and `--ice-north FILE` out of `args`; returns
/// the other arguments and the files named.
fn take_ice(args: &[String]) -> Result<(Vec<String>, IceFiles), String> {
    let mut rest = Vec::new();
    let mut ice = IceFiles::none();
    let mut it = args.iter();
    while let Some(a) = it.next() {
        match a.as_str() {
            "--ice-south" => ice.south = Some(PathBuf::from(it.next().ok_or(USAGE)?)),
            "--ice-north" => ice.north = Some(PathBuf::from(it.next().ok_or(USAGE)?)),
            _ => rest.push(a.clone()),
        }
    }
    Ok((rest, ice))
}

/// Cuts one band of fine tiles.
fn land_water_band(args: &[String]) -> Result<(), String> {
    let (args, glaciers) = take_glaciers(args)?;
    let (args, ice) = take_ice(&args)?;
    let (args, depth) = take_depth(&args)?;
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
    let (positional, grid, opts) = parse_fine(&rest, "--grid")?;
    let [band, raw, geoid, out] = &positional[..] else {
        return Err(USAGE.into());
    };
    let band: u32 = band.parse().map_err(|_| format!("band: {band}"))?;
    let (raw, geoid, out) = (PathBuf::from(raw), PathBuf::from(geoid), PathBuf::from(out));
    let start = Instant::now();
    let w = land_water::cut_band_glaciers(
        &grid,
        band,
        &raw,
        &geoid,
        &out,
        region.as_ref(),
        depth.as_ref(),
        &ice,
        glaciers.as_ref(),
        opts.threads,
    )
    .map_err(|e| e.to_string())?;
    let bytes: u64 = w.entries.iter().map(|e| e.length).sum();
    println!(
        "land-water-band {band}: {} level 0 tiles cut ({} coarse), {} tiles written, {bytes} bytes, {:.2} s",
        w.states.len(),
        w.states
            .iter()
            .filter(|(_, s)| *s == water_tiles::state::TileState::Coarse)
            .count(),
        w.entries.len(),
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

/// `sea-ice-limits OUT FILE`: see the crate documentation.
fn sea_ice_limits_command(args: &[String]) -> Result<(), String> {
    let (positional, grid, _) = parse_many(args)?;
    let [out, file] = &positional[..] else {
        return Err(USAGE.into());
    };
    let limits = SeaIceLimits::from_tiles(&grid, |k| {
        water_tiler::pyramid::read_tile(out, k)
            .map(|(t, _)| t)
            .map_err(|e| e.to_string())
    })?;
    std::fs::write(file, limits.encode()).map_err(|e| format!("{}: {e}", file.display()))?;
    println!(
        "sea-ice-limits: north {} degrees, south {} degrees",
        limits.north.to_degrees(),
        limits.south.to_degrees()
    );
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

/// Reads the two sea ice files and writes kind 5's base level tiles.
fn sea_ice_command(args: &[String]) -> Result<(), String> {
    use water_tiler::sea_ice::{self, Layout};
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
    let [north, south, out] = &positional[..] else {
        return Err(USAGE.into());
    };
    let start = Instant::now();
    let e = |e: water_tiler::source::SourceError| e.to_string();
    let north = sea_ice::read(north, Layout::NORTH).map_err(e)?;
    let south = sea_ice::read(south, Layout::SOUTH).map_err(e)?;
    let held = |g: &sea_ice::SeaIceGrid| g.terms.iter().filter(|t| t.is_some()).count();
    println!(
        "sea-ice: read, {} north and {} south cells hold terms, {:.2} s",
        held(&north),
        held(&south),
        start.elapsed().as_secs_f64()
    );
    let (written, skipped) =
        sea_ice::cut(out, grid, &north, &south, region.as_ref(), opts.threads).map_err(e)?;
    println!(
        "sea-ice: base level: {written} tiles written, {skipped} already present, {:.2} s",
        start.elapsed().as_secs_f64()
    );
    Ok(())
}

fn waves_command(args: &[String]) -> Result<(), String> {
    use water_tiler::waves;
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
    let [file, out] = &positional[..] else {
        return Err(USAGE.into());
    };
    let start = Instant::now();
    let e = |e: water_tiler::source::SourceError| e.to_string();
    let file = waves::read(file).map_err(e)?;
    let (written, skipped) =
        waves::cut(out, grid, &file, region.as_ref(), opts.threads).map_err(e)?;
    println!(
        "waves: base level of 12 months: {written} tiles written, {skipped} already present, {:.2} s",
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

fn ice_sample(args: &[String]) -> Result<(), String> {
    use water_tiler::ice_sheet::{IceSheet, Sheet};
    let [file, sheet, lat, lon] = args else {
        return Err(USAGE.into());
    };
    let sheet = Sheet::parse(sheet).ok_or(USAGE)?;
    let deg = |s: &String| s.parse::<f64>().map_err(|_| format!("not a number: {s}"));
    let (lat, lon) = (deg(lat)?, deg(lon)?);
    let start = Instant::now();
    let ice = IceSheet::open(&PathBuf::from(file), sheet).map_err(|e| e.to_string())?;
    let (x, y) =
        water_tiler::ice_sheet::project(&sheet.projection(), lat.to_radians(), lon.to_radians());
    println!("x {x:.3} m, y {y:.3} m");
    match ice.sample(lat.to_radians(), lon.to_radians()) {
        None => println!("outside the grid"),
        Some(s) => println!(
            "class {}, top {:.3} m, thickness {:.3} m",
            s.class, s.top, s.thickness
        ),
    }
    println!("{:.2} s", start.elapsed().as_secs_f64());
    Ok(())
}

fn glacier(args: &[String]) -> Result<(), String> {
    use water_tiler::glaciers::{rasterize, read_region};
    let [shp, dbf, id] = args else {
        return Err(USAGE.into());
    };
    let start = Instant::now();
    let all = read_region(&PathBuf::from(shp), &PathBuf::from(dbf)).map_err(|e| e.to_string())?;
    let area: f64 = all.iter().map(|g| g.area).sum();
    println!(
        "{} glaciers, {:.2} km2, read in {:.2} s",
        all.len(),
        area / 1e6,
        start.elapsed().as_secs_f64()
    );
    let g = all
        .iter()
        .find(|g| g.id == *id)
        .ok_or_else(|| format!("no glacier {id}"))?;
    println!(
        "{}: area {:.4} km2, box W {} S {} E {} N {}, {} rings",
        g.id,
        g.area / 1e6,
        g.bbox[0],
        g.bbox[1],
        g.bbox[2],
        g.bbox[3],
        g.rings.len()
    );
    let start = Instant::now();
    let r = rasterize(g, &Grid::FINE).map_err(|e| e.to_string())?;
    let e = r.estimate;
    println!("h_mean {:.2} m", e.h_mean);
    let top = r.thickness.iter().fold(0.0f32, |a, &b| a.max(b));
    println!(
        "window row {} col {}, {} by {}; {} samples inside; D {:.1} m; largest thickness {:.2} m; {:.2} s",
        r.row,
        r.col,
        r.rows,
        r.cols,
        r.inside(),
        r.largest_distance,
        top,
        start.elapsed().as_secs_f64()
    );
    Ok(())
}

fn print_fine(what: &str, f: &land_water::Finished, start: Instant) {
    println!(
        "{what}: {} fine source tiles, {} bytes (state map, not listed, {}); level 0: {} all dry, {} all ocean, {} stored, {} coarse; {:.2} s",
        f.tiles,
        f.bytes,
        f.state_bytes,
        f.level0[0],
        f.level0[1],
        f.level0[2],
        f.level0[3],
        start.elapsed().as_secs_f64()
    );
}

/// Takes `flag ROWSxCOLS` (a fine grid: `--grid` on the fine commands,
/// `--fine-grid` on `synth`) and, for the fine commands, `--threads N` out
/// of `args`; returns the other arguments, the fine grid
/// ([`land_water::GRID`] unless named), and the options. For `synth`,
/// `--grid` and `--threads` are left for [`parse`].
fn parse_fine(args: &[String], flag: &str) -> Result<(Vec<String>, Grid, Options), String> {
    let synth = flag == "--fine-grid";
    let mut rest = Vec::new();
    let mut grid = land_water::GRID;
    let mut threads = None;
    let mut it = args.iter();
    while let Some(a) = it.next() {
        if a == flag {
            let v = it.next().ok_or(USAGE)?;
            let (r, c) = v.split_once('x').ok_or_else(|| format!("{flag}: {v}"))?;
            let parse = |s: &str| s.parse::<u32>().map_err(|_| format!("{flag}: {v}"));
            grid = land_water::fine_grid(parse(r)?, parse(c)?)
                .ok_or_else(|| format!("{flag}: {v} is not a fine grid"))?;
        } else if a == "--threads" && !synth {
            let v = it.next().ok_or(USAGE)?;
            threads = Some(v.parse().map_err(|_| format!("--threads: {v}"))?);
        } else {
            rest.push(a.clone());
        }
    }
    let mut opts = Options {
        progress: true,
        ..Options::default()
    };
    if let Some(t) = threads {
        opts.threads = t;
    }
    Ok((rest, grid, opts))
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
