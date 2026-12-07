//! Rebuilds the module when its compiled state map changes
//! (`data/fine-state.3gwm`, see `src/states.rs`).

fn main() {
    println!("cargo:rerun-if-changed=data/fine-state.3gwm");
    println!("cargo:rerun-if-changed=build.rs");
}
