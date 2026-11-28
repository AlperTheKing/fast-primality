#!/bin/sh
# referee's sequential job queue (one process at a time)
cd "$(dirname "$0")"
while pgrep -f "transfer_lp.py" > /dev/null; do sleep 10; done
python3 prime_law.py --mc 2000000 > results/prime_law.txt 2>&1
python3 limits.py levels > results/limits_levels.txt 2>&1
python3 limits.py expo > results/limits_expo.txt 2>&1
python3 attack.py > results/attack.txt 2>&1
python3 t2_big.py > results/t2_big.txt 2>&1
echo done > results/queue.done
