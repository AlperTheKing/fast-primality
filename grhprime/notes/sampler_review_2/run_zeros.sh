#!/bin/sh
# Referee 2: zeros with FLINT for the 13 primitive characters used in r2_zero_checks.py
# (arguments: modulus, Conrey number, height H, grid step).  At most 4 processes.
# Conductor 1009 (H = 40) was in the first plan and was dropped: too slow on the loaded machine.
cd "$(dirname "$0")"
mkdir -p zeros
cc -O2 r2_zeros.c -o r2_zeros $(pkg-config --cflags --libs flint) || exit 1
printf '%s\n' \
 "3 2 600 0.02" "4 3 600 0.02" "5 4 600 0.02" "5 2 600 0.02" \
 "7 3 600 0.02" "7 2 600 0.02" "8 5 600 0.02" "8 3 600 0.02" \
 "11 2 400 0.02" "13 2 400 0.02" "13 4 400 0.02" "101 2 120 0.02" \
 "163 162 100 0.02" |
 xargs -P 4 -L 1 sh -c 'nice -n 5 ./r2_zeros $0 $1 $2 $3 > zeros/z_$0_$1.txt'
