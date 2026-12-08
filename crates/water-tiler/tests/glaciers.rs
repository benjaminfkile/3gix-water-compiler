//! The glacier reader, raster, distance, and thickness (W3b1 brief item 5),
//! on synthetic shapefile pairs written here in the layout of the
//! inventory's files.

use std::f64::consts::PI;
use std::fs;
use std::path::{Path, PathBuf};

use water_tiler::glaciers::{distance, ln, mask, rasterize, read_region, Estimate, Glacier};
use water_tiles::Grid;

type Ring = Vec<[f64; 2]>;

/// One record of the pair: `None` writes a null shape.
struct Rec {
    shape: Option<Vec<Ring>>,
    id: &'static str,
    nums: [&'static str; 4],
}

fn dir(name: &str) -> PathBuf {
    let d = std::env::temp_dir().join(format!("water-glaciers-{name}-{}", std::process::id()));
    let _ = fs::remove_dir_all(&d);
    fs::create_dir_all(&d).unwrap();
    d
}

fn bbox(rings: &[Ring]) -> [f64; 4] {
    let mut b = [f64::MAX, f64::MAX, f64::MIN, f64::MIN];
    for p in rings.iter().flatten() {
        b = [
            b[0].min(p[0]),
            b[1].min(p[1]),
            b[2].max(p[0]),
            b[3].max(p[1]),
        ];
    }
    b
}

fn shp_bytes(recs: &[Rec], shape_type: i32) -> Vec<u8> {
    let mut body = Vec::new();
    for (i, r) in recs.iter().enumerate() {
        let mut c = Vec::new();
        match &r.shape {
            None => c.extend(0i32.to_le_bytes()),
            Some(rings) => {
                c.extend(shape_type.to_le_bytes());
                for v in bbox(rings) {
                    c.extend(v.to_le_bytes());
                }
                let n: usize = rings.iter().map(Vec::len).sum();
                c.extend((rings.len() as i32).to_le_bytes());
                c.extend((n as i32).to_le_bytes());
                let mut at = 0i32;
                for ring in rings {
                    c.extend(at.to_le_bytes());
                    at += ring.len() as i32;
                }
                for p in rings.iter().flatten() {
                    c.extend(p[0].to_le_bytes());
                    c.extend(p[1].to_le_bytes());
                }
                // Z range and values, M range and values: skipped by the
                // reader.
                for _ in 0..2 {
                    c.extend(0f64.to_le_bytes());
                    c.extend(1000f64.to_le_bytes());
                    for _ in 0..n {
                        c.extend(500f64.to_le_bytes());
                    }
                }
            }
        }
        body.extend((i as i32 + 1).to_be_bytes());
        body.extend((c.len() as i32 / 2).to_be_bytes());
        body.extend(c);
    }
    let mut h = vec![0u8; 100];
    h[0..4].copy_from_slice(&9994i32.to_be_bytes());
    h[24..28].copy_from_slice(&(((100 + body.len()) / 2) as i32).to_be_bytes());
    h[28..32].copy_from_slice(&1000i32.to_le_bytes());
    h[32..36].copy_from_slice(&15i32.to_le_bytes());
    h.extend(body);
    h
}

const FIELDS: [(&str, u8, u8); 6] = [
    ("rgi_id", b'C', 80),
    ("o1region", b'C', 2),
    ("area_km2", b'N', 24),
    ("zmin_m", b'N', 24),
    ("zmax_m", b'N', 24),
    ("slope_deg", b'N', 24),
];

fn dbf_bytes(recs: &[Rec], fields: &[(&str, u8, u8)]) -> Vec<u8> {
    let header = 32 + 32 * fields.len() + 1;
    let reclen = 1 + fields.iter().map(|f| f.2 as usize).sum::<usize>();
    let mut b = vec![0u8; 32];
    b[0] = 3;
    b[4..8].copy_from_slice(&(recs.len() as u32).to_le_bytes());
    b[8..10].copy_from_slice(&(header as u16).to_le_bytes());
    b[10..12].copy_from_slice(&(reclen as u16).to_le_bytes());
    for (name, t, len) in fields {
        let mut d = [0u8; 32];
        d[..name.len()].copy_from_slice(name.as_bytes());
        d[11] = *t;
        d[16] = *len;
        d[17] = if *t == b'N' { 15 } else { 0 };
        b.extend(d);
    }
    b.push(0x0D);
    for r in recs {
        b.push(b' ');
        for (name, _, len) in fields {
            let v = match *name {
                "rgi_id" => r.id.to_string(),
                "area_km2" => r.nums[0].to_string(),
                "zmin_m" => r.nums[1].to_string(),
                "zmax_m" => r.nums[2].to_string(),
                "slope_deg" => r.nums[3].to_string(),
                _ => "11".to_string(),
            };
            let len = *len as usize;
            if name == &"rgi_id" {
                b.extend(format!("{v:<len$}").as_bytes());
            } else {
                b.extend(format!("{v:>len$}").as_bytes());
            }
        }
    }
    b.push(0x1A);
    b
}

fn write_pair(d: &Path, recs: &[Rec]) -> (PathBuf, PathBuf) {
    let (shp, dbf) = (d.join("r.shp"), d.join("r.dbf"));
    fs::write(&shp, shp_bytes(recs, 15)).unwrap();
    fs::write(&dbf, dbf_bytes(recs, &FIELDS)).unwrap();
    (shp, dbf)
}

fn square(w: f64, s: f64, e: f64, n: f64) -> Ring {
    vec![[w, s], [w, n], [e, n], [e, s], [w, s]]
}

fn three() -> Vec<Rec> {
    vec![
        Rec {
            shape: Some(vec![
                square(10.0, 40.0, 20.0, 50.0),
                // A hole, wound the same way as the outer ring.
                square(13.0, 43.0, 16.0, 46.0),
            ]),
            id: "RGI2000-v7.0-G-11-00001",
            nums: [
                "81.780000000000001",
                "1578.000000000000000",
                "4092.000000000000000",
                "12.500000000000000",
            ],
        },
        Rec {
            shape: None,
            id: "RGI2000-v7.0-G-11-00002",
            nums: ["1.0", "100", "200", "5"],
        },
        Rec {
            shape: Some(vec![
                square(30.0, 40.0, 33.0, 43.0),
                square(35.0, 40.0, 38.0, 43.0),
            ]),
            id: "RGI2000-v7.0-G-11-00003",
            nums: ["2.5", "2000", "2600", "20"],
        },
        Rec {
            shape: Some(vec![vec![
                [50.2, 10.3],
                [57.7, 11.1],
                [52.9, 18.6],
                [50.2, 10.3],
            ]]),
            id: "RGI2000-v7.0-G-11-00004",
            nums: ["0.5", "3000", "3100", "0.2"],
        },
    ]
}

/// A grid of 1 degree samples centered on half degrees.
fn degree_grid() -> Grid {
    Grid::new(180, 360).unwrap()
}

#[test]
fn reader() {
    let d = dir("reader");
    let (shp, dbf) = write_pair(&d, &three());
    let g = read_region(&shp, &dbf).unwrap();
    assert_eq!(g.len(), 3, "the null shape is skipped");
    assert_eq!(g[0].id, "RGI2000-v7.0-G-11-00001");
    assert_eq!(g[1].id, "RGI2000-v7.0-G-11-00003");
    assert_eq!(g[2].id, "RGI2000-v7.0-G-11-00004");
    assert!((g[0].area - 81.78e6).abs() < 1e-6);
    assert_eq!(g[0].bbox, [10.0, 40.0, 20.0, 50.0]);
    assert_eq!(g[0].rings.len(), 2);
    assert_eq!(g[0].rings[1][2], [16.0, 46.0]);
    assert_eq!(g[1].rings.len(), 2);
    assert_eq!(g[2].rings[0].len(), 4);
}

#[test]
fn reader_errors() {
    let d = dir("errors");
    let recs = three();
    let (shp, dbf) = (d.join("r.shp"), d.join("r.dbf"));

    // Another shape type.
    fs::write(&shp, shp_bytes(&recs, 5)).unwrap();
    fs::write(&dbf, dbf_bytes(&recs, &FIELDS)).unwrap();
    let e = read_region(&shp, &dbf).unwrap_err().0;
    assert!(
        e.contains("r.shp") && e.contains("record 0") && e.contains("type 5"),
        "{e}"
    );

    // A count mismatch.
    fs::write(&shp, shp_bytes(&recs, 15)).unwrap();
    fs::write(&dbf, dbf_bytes(&recs[..3], &FIELDS)).unwrap();
    let e = read_region(&shp, &dbf).unwrap_err().0;
    assert!(
        e.contains("r.shp") && e.contains("r.dbf") && e.contains('3'),
        "{e}"
    );

    // A missing field; the height and slope fields are not needed.
    let fields: Vec<_> = FIELDS
        .iter()
        .copied()
        .filter(|f| f.0 != "zmax_m" && f.0 != "slope_deg")
        .collect();
    fs::write(&dbf, dbf_bytes(&recs, &fields)).unwrap();
    assert_eq!(read_region(&shp, &dbf).unwrap().len(), 3);
    let fields: Vec<_> = FIELDS
        .iter()
        .copied()
        .filter(|f| f.0 != "area_km2")
        .collect();
    fs::write(&dbf, dbf_bytes(&recs, &fields)).unwrap();
    let e = read_region(&shp, &dbf).unwrap_err().0;
    assert!(e.contains("r.dbf") && e.contains("area_km2"), "{e}");

    // A value that is not a number names the record.
    let mut bad = three();
    bad[2].nums[0] = "";
    fs::write(&dbf, dbf_bytes(&bad, &FIELDS)).unwrap();
    let e = read_region(&shp, &dbf).unwrap_err().0;
    assert!(
        e.contains("r.dbf") && e.contains("record 2") && e.contains("area_km2"),
        "{e}"
    );

    // A glacier across 180 degrees.
    let g = Glacier {
        id: "x".into(),
        area: 1.0,
        bbox: [-181.0, 0.0, -179.0, 1.0],
        rings: vec![square(-181.0, 0.0, -179.0, 1.0)],
    };
    assert!(rasterize(&g, &degree_grid()).is_err());
}

fn glacier(rings: Vec<Ring>) -> Glacier {
    Glacier {
        id: "test".into(),
        area: 2.5e6,
        bbox: bbox(&rings),
        rings,
    }
}

#[test]
fn rectangle_on_the_lattice() {
    // Sample centers on all four edges: columns 190.5 to 195.5 (lon 10.5
    // to 15.5), rows with centers 40.5 to 44.5.
    let g = glacier(vec![square(10.5, 40.5, 15.5, 44.5)]);
    let (r0, c0, rows, cols, m) = mask(&g, &degree_grid()).unwrap();
    // Window: every center the box reaches, edges included.
    assert_eq!((r0, c0, rows, cols), (45, 190, 5, 6));
    for i in 0..rows as usize {
        for j in 0..cols as usize {
            // Inside: the west and north edges, not the east or south.
            let want = j < 5 && i < 4;
            assert_eq!(m[i * cols as usize + j], want, "row {i} col {j}");
        }
    }
}

/// An independent test of one point: the crossing count of every edge,
/// with the same rule on ties.
fn inside(rings: &[Ring], x: f64, y: f64) -> bool {
    let mut n = 0;
    for ring in rings {
        for k in 0..ring.len() {
            let (a, b) = (ring[k], ring[(k + 1) % ring.len()]);
            if (a[1] >= y) != (b[1] >= y) {
                let xc = a[0] + (y - a[1]) * (b[0] - a[0]) / (b[1] - a[1]);
                if xc <= x {
                    n += 1;
                }
            }
        }
    }
    n % 2 == 1
}

#[test]
fn triangle_and_hole() {
    let grid = Grid::new(1800, 3600).unwrap();
    let recs = three();
    for rings in [
        recs[3].shape.clone().unwrap(),
        recs[0].shape.clone().unwrap(),
    ] {
        let g = glacier(rings.clone());
        let (r0, c0, rows, cols, m) = mask(&g, &grid).unwrap();
        let mut count = 0;
        for i in 0..rows {
            for j in 0..cols {
                let lat = 90.0 - (f64::from(r0 + i) + 0.5) * 0.1;
                let lon = -180.0 + (f64::from(c0 + j) + 0.5) * 0.1;
                let want = inside(&rings, lon, lat);
                assert_eq!(m[(i * cols + j) as usize], want, "{lat} {lon}");
                count += usize::from(want);
            }
        }
        assert!(count > 100);
    }
    // The hole (13 to 16 E, 43 to 46 N) is outside.
    let g = glacier(recs[0].shape.clone().unwrap());
    let r = rasterize(&g, &degree_grid()).unwrap();
    let at = |lat: f64, lon: f64| {
        let i = ((90.0 - lat) - 0.5) as u32 - r.row;
        let j = ((lon + 180.0) - 0.5) as u32 - r.col;
        (i * r.cols + j) as usize
    };
    assert!(!r.mask[at(44.5, 14.5)]);
    assert_eq!(r.thickness[at(44.5, 14.5)], 0.0);
    assert!(r.mask[at(41.5, 11.5)]);
}

struct Lcg(u64);

impl Lcg {
    fn next(&mut self) -> f64 {
        self.0 = self
            .0
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        (self.0 >> 11) as f64 / (1u64 << 53) as f64
    }
}

#[test]
fn distance_against_brute_force() {
    let mut rng = Lcg(930);
    for case in 0..60 {
        let rows = 1 + (rng.next() * 40.0) as usize;
        let cols = 1 + (rng.next() * 40.0) as usize;
        let fill = rng.next();
        let m: Vec<bool> = (0..rows * cols).map(|_| rng.next() < fill).collect();
        let (dx, dy) = (12.0 + 20.0 * rng.next(), 29.0);
        let got = distance(&m, rows, cols, dx, dy);
        for i in 0..rows {
            for j in 0..cols {
                let want = if !m[i * cols + j] {
                    0.0
                } else {
                    // Every sample of the window with one ring of outside
                    // around it.
                    let mut best = f64::MAX;
                    for a in -1..=rows as i64 {
                        for b in -1..=cols as i64 {
                            let out = a < 0
                                || b < 0
                                || a >= rows as i64
                                || b >= cols as i64
                                || !m[a as usize * cols + b as usize];
                            if out {
                                let (ey, ex) =
                                    ((a - i as i64) as f64 * dy, (b - j as i64) as f64 * dx);
                                best = best.min(ey * ey + ex * ex);
                            }
                        }
                    }
                    best
                };
                let g = got[i * cols + j];
                assert!(
                    (g - want).abs() <= 1e-9 * want.max(1.0),
                    "case {case} ({rows} by {cols}) at {i} {j}: {g} vs {want}"
                );
            }
        }
    }
}

#[test]
fn scaling_law() {
    for a in [0.01f64, 1.0, 81.78, 8000.0] {
        let want = 34.0 * a.powf(0.375);
        let got = Estimate::new(a * 1e6).h_mean;
        assert!(
            (got - want).abs() <= 1e-9 * want,
            "{a} km2: {got} vs {want}"
        );
        // The volume relation it comes from: V = 0.034 A^1.375 km3.
        let v = 0.034 * a.powf(1.375);
        assert!((got / 1000.0 * a - v).abs() <= 1e-9 * v);
    }
    // The largest glacier of the Alps: 177 m.
    assert_eq!(Estimate::new(81.78e6).h_mean.round(), 177.0);
    assert_eq!(Estimate::new(0.0).h_mean, 0.0);
    for x in [1e-300, 1e-6, 0.3, 0.75, 1.0, 1.5, 2.0, 3.7, 1e9, 1e300] {
        assert!(
            (ln(x) - x.ln()).abs() <= 1e-13 * x.ln().abs().max(1.0),
            "{x}"
        );
    }
    assert!(ln(0.0).is_nan() && ln(-1.0).is_nan());
}

#[test]
fn thickness() {
    let grid = Grid::new(43200, 86400).unwrap();
    // An irregular outline with a hole, at 60 N.
    let rings = vec![
        vec![
            [10.0, 60.0],
            [10.31, 60.02],
            [10.4, 60.13],
            [10.2, 60.2],
            [10.05, 60.15],
            [10.0, 60.0],
        ],
        square(10.15, 60.05, 10.2, 60.08),
    ];
    let g = glacier(rings);
    let r = rasterize(&g, &grid).unwrap();
    let e = Estimate::of(&g);
    assert_eq!(r.estimate, e);
    let n = r.inside();
    assert!(n > 1000, "{n}");
    let (mut sum, mut top, mut at_top) = (0.0f64, 0.0f32, 0);
    for (k, (&t, &m)) in r.thickness.iter().zip(&r.mask).enumerate() {
        if m {
            assert!(t >= 0.1);
            sum += f64::from(t);
            if t > top {
                top = t;
                at_top = k;
            }
        } else {
            assert_eq!(t, 0.0);
        }
    }
    let mean = sum / n as f64;
    assert!(
        (mean - e.h_mean).abs() <= 1e-6 * e.h_mean,
        "{mean} vs {}",
        e.h_mean
    );
    // The largest value is at the sample farthest from the edge.
    let dy = 6_371_008.8 * PI / 43200.0;
    let dx = dy * gx_core::detmath::cos((60.0 + 60.2) / 2.0 * PI / 180.0);
    let d = distance(&r.mask, r.rows as usize, r.cols as usize, dx, dy);
    let far = d.iter().cloned().fold(0.0, f64::max);
    assert_eq!(d[at_top], far);
    assert!((far.sqrt() - r.largest_distance).abs() < 1e-9);

    // A glacier of one sample.
    let g = glacier(vec![square(10.0, 60.0, 10.003, 60.003)]);
    let r = rasterize(&g, &grid).unwrap();
    assert_eq!(r.inside(), 1);
    let t = r.thickness.iter().cloned().fold(0.0, f32::max);
    assert_eq!(t, r.estimate.h_mean as f32);
}

#[test]
fn same_bytes_twice() {
    let grid = Grid::new(43200, 86400).unwrap();
    let g = glacier(vec![vec![
        [-70.0, -33.0],
        [-69.7, -32.9],
        [-69.8, -32.6],
        [-70.0, -33.0],
    ]]);
    let a = rasterize(&g, &grid).unwrap();
    let b = rasterize(&g, &grid).unwrap();
    let bits = |r: &water_tiler::glaciers::GlacierRaster| -> Vec<u32> {
        r.thickness.iter().map(|t| t.to_bits()).collect()
    };
    assert_eq!(
        (a.row, a.col, a.rows, a.cols),
        (b.row, b.col, b.rows, b.cols)
    );
    assert_eq!(a.mask, b.mask);
    assert_eq!(bits(&a), bits(&b));
    assert!(a.inside() > 1000);
}

/// Times a synthetic glacier of about 10 million samples on the fine grid:
/// `cargo test --release -p water-tiler --test glaciers -- --ignored --nocapture`.
#[test]
#[ignore]
fn time_ten_million() {
    // An ellipse 0.94 by 0.95 degrees at the equator: 3840 samples a
    // degree, so about 13 million samples in the window and 10 million
    // inside.
    let n = 2000;
    let ring: Ring = (0..=n)
        .map(|k| {
            let t = 2.0 * PI * f64::from(k % n) / f64::from(n);
            [0.5 + 0.47 * t.cos(), 0.5 * t.sin() * 0.95]
        })
        .collect();
    let g = glacier(vec![ring]);
    let start = std::time::Instant::now();
    let r = rasterize(&g, &Grid::FINE).unwrap();
    let t = start.elapsed().as_secs_f64();
    println!(
        "window {} by {} ({} samples), {} inside, {:.2} s",
        r.rows,
        r.cols,
        u64::from(r.rows) * u64::from(r.cols),
        r.inside(),
        t
    );
}
