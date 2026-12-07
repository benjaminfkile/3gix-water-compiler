//! `synth` and `land-water-finish` on the same small grids (W5 brief item
//! 8): the finish takes `synth`'s `--grid` and `--fine-grid`, so it
//! finishes the directory `synth` made, and the second run writes the same
//! manifest.

use std::path::PathBuf;
use std::process::Command;

const GRIDS: [&str; 4] = ["--grid", "960x1920", "--fine-grid", "15360x30720"];

fn run(args: &[&str]) {
    let out = Command::new(env!("CARGO_BIN_EXE_water-tiler"))
        .args(args)
        .output()
        .unwrap();
    assert!(
        out.status.success(),
        "{args:?}: {}",
        String::from_utf8_lossy(&out.stderr)
    );
}

#[test]
fn land_water_finish_takes_the_grids_of_synth() {
    let dir: PathBuf = std::env::temp_dir().join(format!("water-tiler-cli-{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&dir);
    let d = dir.to_str().unwrap();
    let mut synth = vec!["synth", d];
    synth.extend(GRIDS);
    run(&synth);
    let manifest = std::fs::read(dir.join("manifest.bin")).unwrap();
    assert!(dir.join("tiles/fine/state.3gwm").exists());
    let mut finish = vec!["land-water-finish", d];
    finish.extend(GRIDS);
    run(&finish);
    assert_eq!(std::fs::read(dir.join("manifest.bin")).unwrap(), manifest);
    std::fs::remove_dir_all(&dir).unwrap();
}
