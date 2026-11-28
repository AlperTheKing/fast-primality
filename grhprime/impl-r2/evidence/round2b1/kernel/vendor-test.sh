#!/bin/sh
# Run from the crate root. The upstream parallel tests start four workers.
set -eu
cd "$(dirname "$0")/../../.."
export TMPDIR="$PWD/target/round2b1-tmp" CARGO_BUILD_JOBS=1 CARGO_PROFILE_RELEASE_CODEGEN_UNITS=1
export CARGO_PROFILE_RELEASE_OPT_LEVEL=3 CARGO_PROFILE_RELEASE_LTO=thin
export RUST_TEST_THREADS=1 RAYON_NUM_THREADS=1 RUSTC_WORKER_THREADS=1
mkdir -p "$TMPDIR"
out=evidence/round2b1/kernel
profile=${1:?release or checked}
case "$profile" in
  release) unset RUSTFLAGS ;;
  checked) export RUSTFLAGS='-C overflow-checks=on' ;;
  *) exit 2 ;;
esac
testname=${2:-}
export CARGO_TARGET_DIR="$PWD/target/round2b1-vendor-$profile"
log="$out/vendor-$profile${testname:+-$testname}"
printf 'concurrent_project_jobs=%s\n' "${PROJECT_JOBS:?describe known project jobs}" > "$log.manifest"
printf 'command=sh evidence/round2b1/kernel/vendor-test.sh %s %s\n' "$profile" "$testname" >> "$log.manifest"
printf 'release_profile=opt-level=3,lto=thin,codegen-units=1\nrustflags=%s\n' "${RUSTFLAGS:-}" >> "$log.manifest"
shasum -a 256 vendor/neon-kernel-r2/Cargo.toml "$out/vendor-sha256.csv" "$out/vendor-test.sh" >> "$log.manifest"
uptime >> "$log.manifest"
if [ -n "$testname" ]; then
    cargo test --manifest-path vendor/neon-kernel-r2/Cargo.toml --release --offline --locked --test correctness -- "$testname" --exact --nocapture --test-threads=1 > "$log.log" 2>&1
else
    cargo test --manifest-path vendor/neon-kernel-r2/Cargo.toml --release --offline --locked -- --nocapture --test-threads=1 > "$log.log" 2>&1
fi
uptime >> "$log.manifest"
shasum -a 256 "$log.log" >> "$log.manifest"
