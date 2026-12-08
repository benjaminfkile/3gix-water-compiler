//! Rebuilds the module when its compiled sea ice limits change
//! (`data/sea-ice-limits.3gsl`, see `src/limits.rs`).

fn main() {
    println!("cargo:rerun-if-changed=data/sea-ice-limits.3gsl");
    println!("cargo:rerun-if-changed=build.rs");
}
