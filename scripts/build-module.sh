#!/bin/sh
# Builds the modules: each library's cdylib for wasm32-unknown-unknown,
# copied to target/module/water.wasm (the water module),
# target/module/waves.wasm (the waves module), and target/module/ice.wasm
# (the ice module), and prints each one's size
# and SHA-256 (the module hash the hub stores it under, client-compute.md
# section 2.1).
set -eu

cd "$(dirname "$0")/.."

mkdir -p target/module
# --compress-relocations makes the linker write every call_indirect table
# index as the single zero byte WebAssembly 1.0 requires; padded, it is a
# reference-types encoding the core library's module host refuses ("zero
# byte expected").
for m in water waves ice; do
    cargo rustc -q --locked --release -p "$m-module" --lib --crate-type cdylib \
        --target wasm32-unknown-unknown -- -C link-arg=--compress-relocations
    cp "target/wasm32-unknown-unknown/release/${m}_module.wasm" "target/module/$m.wasm"
    size=$(wc -c < "target/module/$m.wasm" | tr -d ' ')
    hash=$(sha256sum "target/module/$m.wasm" | cut -d ' ' -f 1)
    echo "target/module/$m.wasm $size bytes sha256 $hash"
done
