#!/bin/sh
set -eu
cd "$(dirname "$0")/../../.."
export TMPDIR="$PWD/target/local-tmp" CARGO_BUILD_JOBS=1 CARGO_PROFILE_RELEASE_CODEGEN_UNITS=1 RUST_TEST_THREADS=1
export GRH_AUDIT_BITS=768,1024,2048
out=bench/results-2b1/correctness
cp tests/verdicts.rs "$out/random-harness.rs"
python3 -B "$out/record.py" random -- cargo test --release --offline --locked --test verdicts random_odd_census -- --exact --ignored --nocapture --test-threads=1
