#!/bin/sh
# coin-exact differential runs (single-threaded, sequential)
cd "$(dirname "$0")"
for mode in 0 1 2; do
  echo "=== range 1..1000001 K=20 mode=$mode no-trial"; python3 seeded_diff.py range 1 1000001 -k 20 --mode $mode
done
for K in 6 8 12 40 64 128; do
  for mode in 0 1 2; do
    echo "=== range 1..200001 K=$K mode=$mode no-trial"; python3 seeded_diff.py range 1 200001 -k $K --mode $mode
  done
done
for mode in 0 1 2; do
  echo "=== range 1..300001 K=20 mode=$mode WITH trial"; python3 seeded_diff.py range 1 300001 -k 20 --mode $mode --trial
  echo "=== range 4180001..4210001 K=20 mode=$mode WITH trial (bound^2 = 4194304)"; python3 seeded_diff.py range 4180001 4210001 -k 20 --mode $mode --trial
done
for B in 2 3 5 7 64 100 1000 5000; do
  for mode in 0 2; do
    echo "=== range 1..100001 K=24 mode=$mode -B $B no-trial"; python3 seeded_diff.py range 1 100001 -k 24 --mode $mode -B $B
    echo "=== range 1..100001 K=24 mode=$mode -B $B WITH trial"; python3 seeded_diff.py range 1 100001 -k 24 --mode $mode -B $B --trial
  done
done
