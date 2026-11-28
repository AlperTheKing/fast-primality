#!/bin/sh
set -eu
cd "$(dirname "$0")/../../.."
proof=bench/results-2b1/proof
python3 -B "$proof/run.py" 1024 miller 1 --concurrent-jobs "Extremal acceptance campaign, integrated kernel differential campaign, and release test build."
python3 -B "$proof/run.py" 1024 miller 4 --concurrent-jobs "None."
python3 -B "$proof/run.py" 2048 miller 4 --concurrent-jobs "None."
python3 -B "$proof/tables.py"
GRH_CONCURRENT_JOBS='[]' python3 -B bench/campaign_2b1.py threads
python3 -B "$proof/verify-resumed.py"
