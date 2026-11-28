#!/bin/sh
set -eu
cd "$(dirname "$0")/../../.."
export TMPDIR="$PWD/target/local-tmp"
export GRH_CONCURRENT_JOBS='[]'
export GRH_SUSPENDED_JOBS='["Serial D1 regression proof stopped by SIGSTOP, launcher blocked on FIFO. Kernel differential stopped between checkpoints."]'
exec python3 -B bench/campaign_2b1.py single "$@"
