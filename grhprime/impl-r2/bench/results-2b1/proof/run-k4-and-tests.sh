#!/bin/sh
set -eu
cd "$(dirname "$0")/../../.."
export TMPDIR="$PWD/target/local-tmp"
export CARGO_BUILD_JOBS=1 CARGO_PROFILE_RELEASE_CODEGEN_UNITS=1 RUST_TEST_THREADS=1
proof=bench/results-2b1/proof
python3 -B "$proof/run.py" 1024 miller 4 --concurrent-jobs "None. Other project runs paused for this four-worker proof."
python3 -B "$proof/run.py" 2048 miller 4 --concurrent-jobs "None. Other project runs paused for this four-worker proof."
cargo build --release --offline --locked > "$proof/build-release.log" 2>&1
cargo test --release --offline --locked -- --nocapture > "$proof/test-release.log" 2>&1
