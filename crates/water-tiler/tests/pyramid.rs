//! The pyramid builder on the synthetic world: every coarser level against
//! an independent in-memory pyramid, determinism across thread counts,
//! resuming, and golden hashes of a small synthetic cut.

use std::fs;
use std::path::{Path, PathBuf};

use gx_core::sha256::{sha256, to_hex};
use water_tiler::pyramid::{finish, read_tile, tile_path, Options, Report, MANIFEST_FILE};
use water_tiler::synth::synth;
use water_tiles::coarse::{GEOID, TIDES, VALID};
use water_tiles::fixture::{world, MAX_CHANNELS};
use water_tiles::grid::TILE_SIZE;
use water_tiles::{Grid, Kind, TileKey, KINDS};

/// 4000 by 8000 samples: levels 0 to 5, so every kind has a level above
/// its base level, with padding rows past the south pole and padding
/// columns past 180 degrees.
fn small() -> Grid {
    Grid::new(4000, 8000).unwrap()
}

fn run(name: &str, grid: Grid, threads: usize) -> (PathBuf, Report, u64, u64) {
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join(name);
    let _ = fs::remove_dir_all(&dir);
    let opts = Options {
        threads,
        progress: false,
    };
    let (r, w, s) = synth(&dir, grid, opts).unwrap();
    (dir, r, w, s)
}

/// One level of one channel as a full lattice, row-major.
struct Lattice {
    rows: usize,
    cols: usize,
    v: Vec<i32>,
}

/// `ceil(a / 2^k)`.
fn ceil_shift(a: u32, k: u8) -> usize {
    a.div_ceil(1 << k) as usize
}

/// The independent pyramid of channel `ch` of `kind`: the base level from
/// the world at each sample's center, then every level above by the
/// written rule (rows clamped to the globe, columns wrapped, means rounded
/// half away from zero in `f64`, valid only where all four are).
fn independent(g: &Grid, kind: &Kind, ch: usize) -> Vec<(u8, Lattice)> {
    let top = g.top_level();
    let base = kind.base_level.min(top);
    let tile = TILE_SIZE as usize;
    let lattice = |k: u8| {
        (
            ceil_shift(g.rows(), k).div_ceil(tile) * tile,
            ceil_shift(g.cols(), k).div_ceil(tile) * tile,
        )
    };
    let (rows, cols) = lattice(base);
    let drows = ceil_shift(g.rows(), base);
    let wrap = (g.cols() >> base) as usize;
    let mut one = [0i32; MAX_CHANNELS];
    let mut v = Vec::with_capacity(rows * cols);
    let s = f64::from(1u32 << base);
    for r in 0..rows {
        let rr = r.min(drows - 1);
        let y = ((rr as f64 + 0.5) * s / f64::from(g.rows())).min(1.0);
        for c in 0..cols {
            let cc = c % wrap;
            let x = (cc as f64 + 0.5) * s / f64::from(g.cols());
            world(kind, x, y, &mut one);
            v.push(one[ch]);
        }
    }
    let mut out = vec![(base, Lattice { rows, cols, v })];
    for k in base + 1..=top {
        let below = &out.last().unwrap().1;
        let drows = ceil_shift(g.rows(), k - 1);
        let wrap = (g.cols() >> (k - 1)) as usize;
        let (rows, cols) = lattice(k);
        let mut v = Vec::with_capacity(rows * cols);
        for r in 0..rows {
            for c in 0..cols {
                let mut four = [0i32; 4];
                for i in 0..2 {
                    for j in 0..2 {
                        let fr = (2 * r + i).min(drows - 1);
                        let fc = (2 * c + j) % wrap;
                        four[2 * i + j] = below.v[fr * below.cols + fc];
                    }
                }
                v.push(if kind.valid == Some(ch) {
                    if four.iter().all(|&x| x == VALID) {
                        VALID
                    } else {
                        0
                    }
                } else {
                    (four.iter().map(|&x| f64::from(x)).sum::<f64>() / 4.0).round() as i32
                });
            }
        }
        out.push((k, Lattice { rows, cols, v }));
    }
    out
}

#[test]
fn every_level_matches_an_independent_pyramid_and_golden_hashes() {
    let g = small();
    let (dir, report, _, _) = run("rule", g, 2);
    assert_eq!(g.top_level(), 5);
    let mut valid_seen = [false; 2];
    for kind in KINDS {
        let channels: Vec<usize> = if kind.id == TIDES.id {
            vec![0, 17, 33, 34]
        } else {
            (0..kind.channels.len()).collect()
        };
        for &ch in &channels {
            for (level, lat) in independent(&g, kind, ch) {
                assert_eq!(lat.rows, g.lattice_rows(level) as usize);
                assert_eq!(lat.cols, g.lattice_cols(level) as usize);
                for row in 0..g.tile_rows(level) {
                    for col in 0..g.tile_cols(level) {
                        let key = TileKey {
                            kind: kind.id,
                            level,
                            row,
                            col,
                        };
                        let (t, _) = read_tile(&dir, key).unwrap();
                        let got = t.channel_values(ch);
                        for i in 0..TILE_SIZE as usize {
                            let r = row as usize * TILE_SIZE as usize + i;
                            for j in 0..TILE_SIZE as usize {
                                let c = col as usize * TILE_SIZE as usize + j;
                                let want = lat.v[r * lat.cols + c];
                                let have = got[i * TILE_SIZE as usize + j];
                                assert_eq!(have, want, "{key} channel {ch} sample ({r}, {c})");
                                if kind.valid == Some(ch) && level > kind.base_level.min(5) {
                                    valid_seen[usize::from(have == VALID)] = true;
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    // The synthetic coast gives both values of valid on coarser levels too.
    assert_eq!(valid_seen, [true, true]);
    // No tile below a kind's base level exists.
    assert!(!tile_path(
        &dir,
        TileKey {
            kind: GEOID.id,
            level: 2,
            row: 0,
            col: 0
        }
    )
    .exists());

    // Golden hashes of this small cut.
    let golden = [
        (
            (1, 3, 0, 0),
            "0424266018a755568c6d56f7de71f49482f7bd724d7c7d12dc761c0463c790b1",
        ),
        (
            (2, 2, 4, 8),
            "2bf3b6abd01d80d6b097891e21cccdf34d0ae60ab568fa616f1b4917c1c3a1fe",
        ),
        (
            (3, 4, 1, 2),
            "1f07b7254a0245968875ddf9aee9a59ee37930cfaf5f80b94994bc399db9cbfb",
        ),
        (
            (3, 5, 0, 1),
            "78d8b700a3a4545fe13b4858f4f8dfb7446483d476d82cd95966679ca5659328",
        ),
        (
            (4, 5, 0, 0),
            "ffbd7ef3928635b9c27b21187ad3267ac288413a2ed1be4f379c12ffa0232b07",
        ),
        (
            (5, 5, 0, 1),
            "cb0c2e331eefd1ac7277543f3a0955fa68cbf08b47488cb600c09871b0038c61",
        ),
    ];
    for ((kind, level, row, col), want) in golden {
        let key = TileKey {
            kind,
            level,
            row,
            col,
        };
        let bytes = fs::read(tile_path(&dir, key)).unwrap();
        assert_eq!(to_hex(&sha256(&bytes)), want, "{key}");
    }
    // Geoid levels 3 to 5, sea surface 2 to 5, tides 4 and 5, optics 3 to
    // 5, sea ice 5, the twelve wave kinds 5.
    assert_eq!(report.tiles, 23 + (45 + 23) + 8 + 23 + 2 + 12 * 2);
    assert_eq!(
        to_hex(&report.manifest_hash),
        "d8f1be4c8798e31e936494dcdc35766ba736c730169d9ace50e740c790884b19"
    );
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn the_same_bytes_on_any_thread_count_and_resumable() {
    let g = small();
    let (a, ra, wa, _) = run("threads-1", g, 1);
    let (b, rb, _, _) = run("threads-3", g, 3);
    assert_eq!(ra.manifest_hash, rb.manifest_hash);
    assert_eq!(ra.summary_json(), rb.summary_json());
    assert_eq!(
        fs::read(a.join(MANIFEST_FILE)).unwrap(),
        fs::read(b.join(MANIFEST_FILE)).unwrap()
    );
    // Base levels: geoid 15, sea surface 45, tides 6, optics 15, sea ice 2,
    // each wave kind 2.
    assert_eq!(wa, 15 + 45 + 6 + 15 + 2 + 12 * 2);
    assert_eq!(ra.written + wa, ra.tiles);

    // Running again writes nothing and gives the same manifest.
    let opts = Options {
        threads: 4,
        progress: false,
    };
    let (again, w, s) = synth(&a, g, opts).unwrap();
    assert_eq!((w, again.written), (0, 0));
    assert_eq!(s + again.skipped, again.tiles);
    assert_eq!(again.manifest_hash, ra.manifest_hash);

    // A damaged coarse tile is rewritten by finish.
    let p = tile_path(
        &a,
        TileKey {
            kind: TIDES.id,
            level: 5,
            row: 0,
            col: 1,
        },
    );
    fs::write(&p, b"damaged").unwrap();
    let fixed = finish(&a, g, opts).unwrap();
    assert_eq!(fixed.written, 1);
    assert_eq!(fixed.manifest_hash, ra.manifest_hash);

    // A missing base level tile is an error, never a guess.
    let p = tile_path(
        &a,
        TileKey {
            kind: GEOID.id,
            level: 3,
            row: 2,
            col: 4,
        },
    );
    fs::remove_file(&p).unwrap();
    let e = finish(&a, g, opts).unwrap_err();
    assert!(e.to_string().contains("4.3gwc"), "{e}");
    fs::remove_dir_all(&a).unwrap();
    fs::remove_dir_all(&b).unwrap();
}

#[test]
fn finish_builds_only_the_kinds_present() {
    let g = small();
    let dir = Path::new(env!("CARGO_TARGET_TMPDIR")).join("one-kind");
    let _ = fs::remove_dir_all(&dir);
    water_tiler::pyramid::write_base_level(&dir, g, &GEOID, 2, |row, col| {
        water_tiles::fixture::base_tile(&g, &GEOID, row, col)
    })
    .unwrap();
    let r = finish(&dir, g, Options::default()).unwrap();
    assert_eq!(r.tiles, 15 + 6 + 2);
    assert!(r.levels.iter().all(|l| l.kind == GEOID.id));
    let summary = fs::read_to_string(dir.join("summary.json")).unwrap();
    assert!(summary.contains("\"name\": \"geoid\""), "{summary}");
    assert!(summary.contains(&to_hex(&r.manifest_hash)));
    fs::remove_dir_all(&dir).unwrap();
}
