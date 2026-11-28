#!/bin/sh
set -eu
cd "$(dirname "$0")/../../.."
export TMPDIR="$PWD/target/local-tmp"
python3 -B -u ../bench/vectors/verify_vectors.py > bench/results-2b1/correctness/certificates.log
