#!/bin/sh
# Run from the project root. All generated replay files and logs stay here.
set -eu
out=bench/results-2b2/sqft3
export CARGO_BUILD_JOBS=1 RAYON_NUM_THREADS=1 RUST_TEST_THREADS=1
python3 -B "$out/reference.py" > "$out/reference.json"
python3 -B "$out/counts.py" > "$out/counts.json"
cargo test --release --offline --locked -j1 --lib --no-run > "$out/validation-build.log" 2>&1
for pair in vectors:vectors reference_decisions:decisions counts:counts; do
    test_name=${pair%:*}
    log=${pair#*:}
    cargo test --release --offline --locked -j1 --lib "sqft3::validation::$test_name" -- --exact --ignored --nocapture --test-threads=1 > "$out/$log.log" 2>&1
done
