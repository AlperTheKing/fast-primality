#!/usr/bin/env python3
"""Random probable primes for the timing panels (reproducible).

Candidates are uniform odd integers with the top bit set, drawn from
random.Random(seed).  A candidate is kept when target/a4 reports it as
(probable) prime at 2^-128.  Usage: gen_primes.py BITS COUNT SEED > file
"""
import random, subprocess, sys
bits, count, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3])
sys.set_int_max_str_digits(0)
rnd = random.Random(seed)
small = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]
found = 0
while found < count:
    batch = []
    while len(batch) < 64:
        n = rnd.getrandbits(bits) | (1 << (bits - 1)) | 1
        if all(n % p for p in small):
            batch.append(n)
    out = subprocess.run(["target/a4"], input="\n".join(map(str, batch)) + "\n", capture_output=True, text=True).stdout.split("\n")
    for n, line in zip(batch, out):
        if line.startswith("prime") or line.startswith("probable-prime"):
            print(n, flush=True)
            found += 1
            if found >= count:
                break
