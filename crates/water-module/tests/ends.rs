//! ENDS (W11 brief item 3): a key that gets ENDS is one whose every
//! descendant the module answers empty by the path without ENDS, checked
//! on the fixture over the compiled state map.

use std::collections::BTreeSet;

use gx_core::key::{ChunkKey, SurfaceKey};
use gx_core::sheet::{self, Sheet};
use water_module::sheet::{sources as plain_sources, Grids};
use water_module::{compile, compile_plain, ends, fixture, states};

/// For every key of levels 0 to 5 of `faces` that gets ENDS (`ends`),
/// checks that every descendant down to level 7 is empty by the path
/// without ENDS (`plain_empty`): all of them on a level with at most
/// [`ALL`] below the key, otherwise [`ALL`] drawn by a fixed generator
/// from a fixed seed. Returns the ENDS keys found and the descendants
/// checked.
fn check_below(
    frame_id: u64,
    faces: &[u8],
    ends: impl Fn(&SurfaceKey) -> bool,
    plain_empty: impl Fn(&SurfaceKey) -> bool,
) -> (usize, usize) {
    const ALL: u64 = 64;
    let mut seed: u64 = 0x5eed_0b5e_55ed_1234;
    let mut next = move || {
        seed = seed
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        seed >> 33
    };
    let mut seen = BTreeSet::new();
    let mut found = 0;
    for &face in faces {
        for level in 0..=5u8 {
            for x in 0..1u32 << level {
                for y in 0..1u32 << level {
                    let k = SurfaceKey::new(frame_id, face, level, x, y).unwrap();
                    if !ends(&k) {
                        continue;
                    }
                    found += 1;
                    assert!(plain_empty(&k), "{k:?} gets ENDS but is not empty");
                    for l in level + 1..=7u8 {
                        let d = l - level;
                        let side = 1u64 << d;
                        let picks: Vec<(u64, u64)> = if side * side <= ALL {
                            (0..side * side).map(|n| (n % side, n / side)).collect()
                        } else {
                            (0..ALL).map(|_| (next() % side, next() % side)).collect()
                        };
                        for (dx, dy) in picks {
                            let cx = (x << d) + dx as u32;
                            let cy = (y << d) + dy as u32;
                            if !seen.insert((face, l, cx, cy)) {
                                continue;
                            }
                            let c = SurfaceKey::new(frame_id, face, l, cx, cy).unwrap();
                            assert!(c.is_below(&k));
                            assert!(plain_empty(&c), "{c:?} below ENDS {k:?} is not empty");
                        }
                    }
                }
            }
        }
    }
    (found, seen.len())
}

/// The share of the level 3 keys of all six faces that get ENDS.
fn level3_share(frame_id: u64, ends: impl Fn(&SurfaceKey) -> bool) -> (usize, usize) {
    let mut n = 0;
    for face in 0..6u8 {
        for x in 0..8 {
            for y in 0..8 {
                n += usize::from(ends(&SurfaceKey::new(frame_id, face, 3, x, y).unwrap()));
            }
        }
    }
    (n, 6 * 64)
}

fn plain(k: &SurfaceKey) -> Vec<u8> {
    let m = states::compiled();
    let g = Grids::of_states(m).unwrap();
    let tiles = fixture::tiles(&plain_sources(&g, m, k));
    compile_plain(
        &fixture::frame(),
        m,
        &ChunkKey::Surface(*k),
        tiles.iter().map(|(i, b)| (*i, b.as_slice())),
    )
    .unwrap()
}

fn is_ends(k: &SurfaceKey) -> bool {
    ends::dry_ends(states::compiled(), k)
}

#[test]
fn nothing_below_an_ends_tile() {
    let (found, checked) = check_below(fixture::FRAME_ID, &[0, 3], is_ends, |k| {
        let b = plain(k);
        matches!(sheet::decode(k, &b), Ok(Sheet::Empty(_))) && !sheet::ends(&b)
    });
    let (n, of) = level3_share(fixture::FRAME_ID, is_ends);
    println!("water: {found} ENDS keys, {checked} below checked; level 3: {n} of {of}");
    assert!(found > 0 && checked > found);
}

#[test]
fn ends_answers() {
    let frame = fixture::frame();
    let m = states::compiled();
    let mut saw = false;
    for x in 0..8 {
        for y in 0..8 {
            let k = SurfaceKey::new(fixture::FRAME_ID, 3, 3, x, y).unwrap();
            let key = ChunkKey::Surface(k);
            if is_ends(&k) {
                let b = compile(&frame, m, &key, std::iter::empty()).unwrap();
                saw = true;
                assert_eq!(b, sheet::encode_empty_ends(&k));
                assert!(water_module::sources(&frame, m, &key).is_empty());
            } else {
                assert!(!sheet::ends(&plain(&k)));
            }
        }
    }
    assert!(saw);
}
