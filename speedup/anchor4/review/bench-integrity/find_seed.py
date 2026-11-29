#!/usr/bin/env python3
"""Recover the seed of data/gen_primes.py for one data file by brute force over small seeds.

Usage: find_seed.py BITS [MAX_SEED] [MAX_CANDIDATES]
The candidate stream of gen_primes.py is rnd.getrandbits(bits) | top | 1 for
rnd = random.Random(seed); the first number of the data file must occur early in it.
"""
import os, random, sys

sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
bits = int(sys.argv[1])
max_seed = int(sys.argv[2]) if len(sys.argv) > 2 else 5000
max_cand = int(sys.argv[3]) if len(sys.argv) > 3 else 3000
prefix = os.environ.get('PANEL', 'random')
nums = [int(l) for l in open(os.path.join(ROOT, 'data', f'{prefix}_{bits}.txt')) if l.strip()]
target = nums[0]
top = (1 << (bits - 1)) | 1
extra = [bits, 2026, 20261128, 1128, 42, 12345, 31337, 0xC0FFEE, 123456789]
for seed in list(range(max_seed)) + extra:
    rnd = random.Random(seed)
    for i in range(max_cand):
        if rnd.getrandbits(bits) | top == target:
            print(f'{prefix} bits={bits}: seed={seed} (first data number is candidate #{i})')
            sys.exit(0)
print(f'bits={bits}: no seed found in 0..{max_seed - 1} + {extra}')
