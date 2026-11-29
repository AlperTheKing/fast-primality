#!/bin/sh
# Timing panels of README.md: a4v2 (default and -P) and version 1 on the certified primes
# of ../data/holdout_*.txt and on the semiprimes of data/, in one process each, three at a time.
# usage: data/run_bench.sh        (from the v2 directory; results/ receives one file per panel)
set -e
mkdir -p results
run() { # tag binary options file bits k
  out=results/$1_$5_k$6.txt
  { echo "# load before: $(sysctl -n vm.loadavg)"; $2 $3 -k $6 bench $4 3 5; echo "# load after: $(sysctl -n vm.loadavg)"; } > $out
}
for k in 128 256; do
  for b in 512 1024 2048 4096 8192; do
    run v2 target/a4v2 "" ../data/holdout_$b.txt $b $k &
    run v2P target/a4v2 "-P" ../data/holdout_$b.txt $b $k &
    run v1 ../target/a4 "" ../data/holdout_$b.txt $b $k &
    wait
  done
  for b in 1024 2048 4096; do
    run semi-v2 target/a4v2 "" data/semiprimes_$b.txt $b $k &
    run semi-v2P target/a4v2 "-P" data/semiprimes_$b.txt $b $k &
    run semi-v1 ../target/a4 "" data/semiprimes_$b.txt $b $k &
    wait
  done
done
