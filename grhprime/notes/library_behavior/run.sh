#!/bin/sh
# run.sh -- the commands that produced the files in this folder (notes/library_behavior.md, Part 2).
# Run from this folder.  Nothing here uses more than four single-thread processes at a time.
# Requirements: GMP 6.3.0, FLINT 3.5.0 (pkg-config gmp flint), OpenSSL 3 (only for ossl_rounds), python3.
set -e
GF="$(pkg-config --cflags --libs gmp flint)"
G="$(pkg-config --cflags --libs gmp)"
O=/opt/homebrew/opt/openssl@3

cc -O2 -Wall -o gen_inputs   gen_inputs.c   $G
cc -O2 -Wall -o bench        bench.c        $GF
cc -O2 -Wall -o facts        facts.c        $GF
cc -O2 -Wall -o class_scan   class_scan.c   $GF
cc -O2 -Wall -o probe_sched  probe_sched.c  $G
cc -O2 -Wall -o probe_align  probe_align.c  $GF
cc -O2 -Wall -o probe_align2 probe_align2.c $G
cc -O2 -Wall -o isprime_once isprime_once.c $GF
cc -O2 -Wall -o ossl_rounds  ossl_rounds.c  -I$O/include -L$O/lib -lcrypto $G
mkdir -p out raw

# 1. inputs (deterministic: one seed per input); 28 lines "BITS ID KIND HEX"
: > inputs.txt
for b in 1024 2048 4096 8192; do for i in 0 1 2 3 4 5 6; do ./gen_inputs $b $i >> inputs.txt 2>> gen_log.txt; done; done
: > inputs.sha256
while read -r bits id kind hex; do
  echo "$bits $id $kind $(printf '%s' "$hex" | shasum -a 256 | cut -d' ' -f1)" >> inputs.sha256
done < inputs.txt

# 2. behavioural checks behind Part 1
./facts inputs.txt > out/facts.txt
./ossl_rounds inputs.txt > out/ossl_rounds.txt

# 3. main benchmark: BITS REPS INNER [IDs]; four processes in parallel
( ./bench inputs.txt raw/raw_1024.csv 1024 101 8; ./bench inputs.txt raw/raw_2048.csv 2048 61 2 ) &
./bench inputs.txt raw/raw_4096.csv 4096 31 1 &
./bench inputs.txt raw/raw_8192_a.csv 8192 15 1 0 1 2 6 &
./bench inputs.txt raw/raw_8192_b.csv 8192 15 1 3 4 5 &
wait
cat raw/raw_8192_a.csv > raw/raw_8192.csv; tail -n +2 raw/raw_8192_b.csv >> raw/raw_8192.csv
python3 -I make_tables.py raw/raw_1024.csv raw/raw_2048.csv raw/raw_4096.csv raw/raw_8192.csv > out/tables.md
python3 -I analyze.py raw/raw_1024.csv raw/raw_2048.csv raw/raw_4096.csv raw/raw_8192.csv > out/analyze_full.md

# 4. replication of the two small sizes
./bench inputs.txt raw/rep2_1024.csv 1024 41 8
./bench inputs.txt raw/rep2_2048.csv 2048 25 2

# 5. residue classes: BITS primes-per-cell repetitions
./class_scan 1024 20 7 raw/class_1024.csv
./class_scan 2048 12 5 raw/class_2048.csv
./class_scan 4096 6 5 raw/class_4096.csv
python3 -I class_analyze.py raw/class_1024.csv raw/class_2048.csv raw/class_4096.csv > out/class_tables.md

# 6. stack placement: INPUTS BITS ID REPS STEP COUNT
( ./probe_align inputs.txt 1024 0 9 32 40; ./probe_align inputs.txt 1024 1 9 32 40
  ./probe_align inputs.txt 2048 0 7 32 40; ./probe_align inputs.txt 2048 1 7 32 40 ) > out/probe_align_small.txt
./probe_align inputs.txt 4096 0 6 32 40 > out/probe_align_4096_0.txt
./probe_align inputs.txt 4096 1 6 32 40 > out/probe_align_4096_1.txt
./probe_align inputs.txt 8192 0 4 64 24 > out/probe_align_8192_0.txt
./probe_align inputs.txt 8192 1 4 64 24 > out/probe_align_8192_1.txt
( ./probe_align2 inputs.txt 1024 0 25 64 16; ./probe_align2 inputs.txt 2048 0 21 64 16
  ./probe_align2 inputs.txt 4096 0 15 64 16; ./probe_align2 inputs.txt 4096 0 12 256 20
  ./probe_align2 inputs.txt 8192 0 9 64 16 ) > out/probe_align2.txt

# 7. the proving routine, once per size
./isprime_once inputs.txt 1024 4 > out/isprime_1024.txt
./isprime_once inputs.txt 2048 4 > out/isprime_2048.txt

# 8. check runs after the timing loops were changed to use every result (section 5.7 of the note)
./bench inputs.txt raw/check_1024.csv 1024 5 8 0 1 6
./bench inputs.txt raw/check_2048.csv 2048 3 2 0
./class_scan 1024 20 3 raw/class_1024_check.csv
