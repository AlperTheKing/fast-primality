#!/bin/sh
set -eu
cd "$(dirname "$0")/../../.."
: "${GRH_CONCURRENT_JOBS:?Set the JSON array of other known project jobs for this run}"
case ${1-} in
1|3) workers=$1 ;;
*) echo 'usage: resume-proofs.sh 1|3' >&2; exit 2 ;;
esac
exec python3 -B bench/results-2b1/correctness/vectors.py proofs --workers "$workers" \
    --prebuilt-sha dbe7e8f8adcdb66c6ad764b5dd25e44e0fc53956ccc8edea47c620e223bf09ae
