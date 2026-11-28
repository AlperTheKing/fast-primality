#!/bin/sh
# Run after the isolated timing campaigns, from any working directory.
set -eu
cd "$(dirname "$0")/../../.."
export TMPDIR="$PWD/target/local-tmp" PYTHONDONTWRITEBYTECODE=1
export CARGO_BUILD_JOBS=1 LLVM_PARALLEL_LINK_JOBS=1 RAYON_NUM_THREADS=1 RUST_TEST_THREADS=1
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
out=bench/results-2b2/correctness
cargo test --release --offline --locked -- --nocapture --test-threads=1 > bench/results-2b2/build/test.log 2>&1
for test in sqft3::validation::vectors sqft3::validation::reference_decisions sqft3::validation::counts rqft::verification::replay rqft::verification::exhaustive_small_pairs; do
    name=$(echo "$test" | tr ':' '-')
    cargo test --release --offline --locked --lib "$test" -- --ignored --exact --nocapture --test-threads=1 > "$out/$name.log" 2>&1
done
cargo test --release --offline --locked --test verdicts frobenius_random_census -- --ignored --exact --nocapture --test-threads=1 > "$out/random.log" 2>&1
for stage in vectors corpus extremal; do
    python3 -B "$out/campaign.py" "$stage" --lanes 4
done
python3 -B "$out/summarize.py"
