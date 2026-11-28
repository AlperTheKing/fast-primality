#!/bin/sh
set -eu
cd "$(dirname "$0")/../../.."
export TMPDIR="$PWD/target/local-tmp" CARGO_BUILD_JOBS=1 LLVM_PARALLEL_LINK_JOBS=1 RUST_TEST_THREADS=1
unset CARGO_PROFILE_RELEASE_LTO CARGO_PROFILE_RELEASE_CODEGEN_UNITS CARGO_PROFILE_RELEASE_OPT_LEVEL
dest=bench/results-2b1/build
cargo build --release --offline --locked --verbose > "$dest/build.log" 2>&1
RUSTC_BOOTSTRAP=1 cargo build -Z unstable-options --unit-graph --release --offline --locked --bin grhprime > "$dest/units.json"
python3 -B "$dest/record.py"
cargo test --release --offline --locked -- --nocapture > "$dest/test.log" 2>&1
cargo build --release --offline --locked --example decision_campaign > "$dest/example.log" 2>&1
