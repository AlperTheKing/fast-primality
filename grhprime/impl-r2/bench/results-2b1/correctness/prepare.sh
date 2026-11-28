#!/bin/sh
set -eu
cd "$(dirname "$0")/../../.."
export TMPDIR="$PWD/target/local-tmp" CARGO_BUILD_JOBS=1 CARGO_PROFILE_RELEASE_CODEGEN_UNITS=1
cargo build --release --offline --locked --example decision_campaign
cp target/release/examples/decision_campaign target/decision-campaign-2b1
cp examples/decision_campaign.rs bench/results-2b1/correctness/decision_campaign.rs
