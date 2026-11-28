#!/bin/sh
# GRH_CONCURRENT_JOBS lists this launcher's other running jobs and must be [].
# GRH_INDEPENDENT_JOBS and GRH_SUSPENDED_JOBS list known sibling and paused jobs.
set -eu
cd "$(dirname "$0")/../.."
results=bench/results-2b1
archive=$results/single/scripts
case "$#:${1-}" in
    0:) stage_only=false ;;
    1:--stage-only) stage_only=true ;;
    *) echo "Usage: sh $results/replay.sh [--stage-only]" >&2; exit 2 ;;
esac
if [ "$stage_only" = false ]; then
    : "${GRH_CONCURRENT_JOBS:?Set the launcher workload inventory to [] when its other jobs are idle}"
    python3 -B -c 'import json, os; assert json.loads(os.environ["GRH_CONCURRENT_JOBS"]) == [], "other launcher-controlled workloads must be idle"'
fi

mkdir -p target
replay=$(mktemp -d "$PWD/target/replay-2b1.XXXXXXXX")
echo "Replay directory $replay"
copy_paths() {
    base=$1
    shift
    for path do
        mkdir -p "$replay/$(dirname "$path")"
        cp -R "$base/$path" "$replay/$path"
    done
}
# Use the production code and timing scripts captured with the measured binary.
copy_paths "$archive" Cargo.toml Cargo.lock build.rs native.c grh_bound.c .cargo/config.toml src vendor \
    bench/archive_v2.py \
    bench/corpus/verify.py bench/corpus/proof.c "$results/build/run.sh" "$results/build/record.py"
copy_paths . tests examples evidence/verdict_fixtures.tsv bench/fixtures bench/campaign_2b1.py bench/campaign_files.py \
    bench/corpus/manifest.csv bench/corpus/inputs bench/corpus/certs \
    "$results/proof/run.py" "$results/proof/tables.py" "$results/proof/proof_baseline.c" \
    "$results/verify_single.py" "$results/replay.sh"
cd "$replay"
export CARGO_TARGET_DIR="$replay/target" TMPDIR="$replay/target/local-tmp"
unset RUSTFLAGS CARGO_ENCODED_RUSTFLAGS
mkdir -p "$TMPDIR"
if [ "$stage_only" = true ]; then exit 0; fi

sh "$results/build/run.sh"
python3 -B bench/campaign_files.py "$results/build/manifest.json"
for bits in 1024 2048; do
    python3 -B "$results/proof/run.py" "$bits" flint 1 --concurrent-jobs "$GRH_CONCURRENT_JOBS"
done
python3 -B "$results/proof/run.py" 1024 miller 1 --concurrent-jobs "$GRH_CONCURRENT_JOBS"
for bits in 1024 2048; do
    python3 -B "$results/proof/run.py" "$bits" miller 4 --concurrent-jobs "$GRH_CONCURRENT_JOBS"
done
python3 -B bench/campaign_files.py "$results"/proof/*-k*.json
python3 -B "$results/proof/tables.py"
python3 -B bench/campaign_2b1.py threads
python3 -B bench/campaign_2b1.py single
python3 -B "$results/verify_single.py" > "$results/verify-single.log"
echo "Replay results $replay/$results"
