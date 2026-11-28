#!/bin/sh
set -eu
export CARGO_BUILD_JOBS=1 CARGO_PROFILE_RELEASE_CODEGEN_UNITS=1 CARGO_PROFILE_RELEASE_LTO=thin CARGO_PROFILE_RELEASE_OPT_LEVEL=3
export LLVM_PARALLEL_LINK_JOBS=1
export TMPDIR="$PWD/target/local-tmp"
export GRH_CONCURRENT_JOBS='[]'
dest=bench/results-2b1/profile-check
cargo build --release --offline --locked --bin grhprime --target-dir target/profile-check > "$dest/build.log" 2>&1
target/profile-check/release/grhprime bench --bits 1024 --out "$dest/thin" --seed 20261127
bench/results-2b1/single/grhprime bench --bits 1024 --out "$dest/control" --seed 20261127
