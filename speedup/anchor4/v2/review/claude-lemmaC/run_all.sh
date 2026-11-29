#!/bin/sh
# Commands of the review in review/claude-lemmaC, in the order they were run (zsh/sh, macOS, Apple clang, GMP from Homebrew).
# Everything writes inside this directory only.  Approximate cost: 14 CPU-minutes, at most 4 processes at a time.
set -e
cd "$(dirname "$0")"
mkdir -p logs build
GMP=/opt/homebrew/opt/gmp

# 1. abstract Lemma C: q in {3,5,7}, w in {1,2,3}, b_i in 1..3, v = max b and max b + 1, j in 1..min b
cc -O3 -std=c11 -o lemmaC_abstract lemmaC_abstract.c
./lemmaC_abstract 600000000 > logs_abstract_c_naive6e8.txt          # 336 configurations, 233364 (configuration, Gamma) pairs
python3 lemmaC_abstract.py 200000 > logs_abstract_py.txt            # literal Python twin on the 196 smallest configurations

# 2./3. (Z/n)^*: reference in Python, twin in C, identical lines
python3 zn_lifted.py 9 6000 3000 > logs/zn_py_9_6000.txt
cc -O3 -std=c11 -o zn_lifted zn_lifted.c
./zn_lifted 9 6000 3000 > logs/zn_c_9_6000.txt
./zn_lifted 9 6000 3000 -nofilter > logs/zn_c_9_6000_nofilter.txt
for f in logs/zn_py_9_6000.txt logs/zn_c_9_6000.txt logs/zn_c_9_6000_nofilter.txt; do grep -v '^#' $f | sort > $f.sorted; done
cmp logs/zn_py_9_6000.txt.sorted logs/zn_c_9_6000.txt.sorted
cmp logs/zn_py_9_6000.txt.sorted logs/zn_c_9_6000_nofilter.txt.sorted
rm logs/*.sorted
for k in 0 1 2 3; do ./zn_lifted 6001 300000 0 -q -part $k 4 > logs/zn_c_6001_300000.part$k.txt & done; wait
python3 sum_parts.py logs/zn_c_6001_300000.part*.txt > logs/zn_c_6001_300000.summary.txt
./zn_lifted 3 3 40000 -q -pv2 > logs/zn_c_primes_pv2_40000.txt      # primes below 40000 with q^2 | n-1
python3 redundancy_check.py > logs/redundancy_check.txt

# torus half of Section 5 and Lemma 3' (first part): H and T enumerated
cc -O3 -std=c11 -o torus_lifted torus_lifted.c
./torus_lifted 9 6000 -all -pmax 5000 > logs/torus_c_9_6000_all.txt
./torus_lifted 6001 40000 -pmax 1500 > logs/torus_c_6001_40000.txt &
./torus_lifted 40001 80000 -pmax 1500 > logs/torus_c_40001_80000.txt &
./torus_lifted 80001 120000 -pmax 1500 > logs/torus_c_80001_120000.txt &
./torus_lifted 120001 160000 -pmax 1500 > logs/torus_c_120001_160000.txt &
wait
python3 torus_lifted_check.py 35 2 65 3 77 2 95 7 119 11 125 2 143 -1 175 3 245 2 275 2   # literal twin, 10 moduli

# the program itself: build/a4v2_scalarcount.c = ../../a4v2.c with the include path made absolute and one
# line changed (A4_SCALAR_ONLY skips the n^2 ring elements of "count"); the acceptance code is untouched
cc -isystem $GMP/include -O3 -std=c11 -Wno-unused-function build/a4v2_scalarcount.c -L$GMP/lib -lgmp -lm -o build/a4v2_scalarcount
JOBS=4 python3 prog_scalar_conformance.py 9 6000 400 > logs/prog_scalar_9_6000.txt
JOBS=4 python3 prog_scalar_conformance.py 6001 120000 120 > logs/prog_scalar_6001_120000.txt
LIST=logs/prog_scalar_list.txt JOBS=4 python3 prog_scalar_conformance.py 0 0 40 > logs/prog_scalar_list_result.txt
PRIMES=1 JOBS=4 python3 prog_scalar_conformance.py 9 12000 400 > logs/prog_scalar_primes_12000.txt
# ring round with a TORUS anchor of partial order (unmodified ../../target/a4v2)
JOBS=4 python3 prog_ring_conformance.py 5000 40 0 > logs/prog_ring_probe_5000.txt
PLANS="125:37:57,485:8:22,611:33:610,1469:10:437,2231:21:2230" python3 prog_ring_conformance.py 0 0 > logs/prog_ring_torus_partial_a.txt
PLANS="2627:168:2626,3725:21:193,3977:14:2586" JOBS=3 python3 prog_ring_conformance.py 0 0 > logs/prog_ring_torus_partial_b.txt
JOBS=4 python3 find_torus_height2.py 401 1600 3869 > logs/find_torus_height_3869.txt
PLANS="3869:573:1560" JOBS=1 python3 prog_ring_conformance.py 0 0 > logs/prog_ring_torus_partial_c.txt
# sanitizer build of the same copy, eight plans with anchors of partial order
cc -isystem $GMP/include -O1 -g -std=c11 -fsanitize=address,undefined -fno-omit-frame-pointer build/a4v2_scalarcount.c -L$GMP/lib -lgmp -lm -o build/a4v2_san
./build/a4v2_san --no-trial --no-fallback -k 12 -J -t 37 -a 57 count 125
./build/a4v2_san --no-trial --no-fallback -k 12 -J -t 8 -a 22 count 485
./build/a4v2_san --no-trial --no-fallback -k 12 -J -t 33 -a 610 count 611
./build/a4v2_san --no-trial --no-fallback -k 12 -J -t 10 -a 437 count 1469
./build/a4v2_san --no-trial --no-fallback -k 12 -a 10 count 91
./build/a4v2_san --no-trial --no-fallback -k 12 -a 27 count 703
A4_SCALAR_ONLY=1 ./build/a4v2_san --no-trial --no-fallback -k 12 -a 1572 count 17767
A4_SCALAR_ONLY=1 ./build/a4v2_san --no-trial --no-fallback -k 12 -a 300 count 1420579
