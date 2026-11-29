#!/usr/bin/env python3
"""Is data/random_<bits>.txt exactly the list of ALL primes of the generator's stream?

gen_primes.py keeps the candidates that target/a4 accepts.  If A4 rejected some primes
(for instance a class of awkward inputs), they would be missing from the timing sample.
This script replays the candidate stream (seed recovered by find_seed.py: 1000 + bits),
decides every candidate with an independent filter (stream_check.c: trial division and
GMP's mpz_probab_prime_p, no A4 code) and compares the two lists.

Usage: check_stream.py BITS [FIRST_PRIME_INDEX LAST_PRIME_INDEX]
       (the optional range restricts the work to the stretch of the stream between two
        data-file primes, 1-based inclusive, so that a long job can be split)
"""
import os, random, subprocess, sys

sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
bits = int(sys.argv[1])
prefix = os.environ.get('PANEL', 'random')          # PANEL=holdout checks data/holdout_<bits>.txt
seed = int(os.environ.get('SEED', 1000 + bits))     # random panel: 1000 + bits; holdout panel: 7000 + bits
nums = [int(l) for l in open(os.path.join(ROOT, 'data', f'{prefix}_{bits}.txt')) if l.strip()]
first = int(sys.argv[2]) if len(sys.argv) > 3 else 1
last = int(sys.argv[3]) if len(sys.argv) > 3 else len(nums)
small = [3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97]

rnd = random.Random(seed)
cands = []            # filtered candidates in stream order
pos = {}              # data-file index -> position in cands
want = {n: i for i, n in enumerate(nums)}
raw = 0
while len(pos) < len(nums):
    n = rnd.getrandbits(bits) | (1 << (bits - 1)) | 1
    raw += 1
    if all(n % p for p in small):
        if n in want:
            pos[want[n]] = len(cands)
        cands.append(n)
    if raw > 50_000_000:
        sys.exit('stream does not contain the data file: wrong seed?')
order_ok = all(pos[i] < pos[i + 1] for i in range(len(nums) - 1))
lo = 0 if first == 1 else pos[first - 2] + 1
hi = pos[last - 1]
seg = cands[lo:hi + 1]
print(f'{prefix} bits={bits} seed={seed}: raw candidates {raw}, after the small-prime filter {len(cands)}, '
      f'data primes {len(nums)} in stream order: {order_ok}; checking stream positions {lo}..{hi} ({len(seg)} candidates)')
out = subprocess.run([os.path.join(HERE, 'stream_check')], input='\n'.join(format(n, 'x') for n in seg) + '\n',
                     capture_output=True, text=True).stdout.split()
assert len(out) == len(seg)
mine = [n for n, o in zip(seg, out) if o == '1']
theirs = nums[first - 1:last]
missing = [n for n in mine if n not in want]          # primes of the stream that the data file lacks
extra = [n for n in theirs if n not in set(mine)]     # data-file numbers my filter rejects
print(f'   independent filter: {len(mine)} probable primes in the segment; data file has {len(theirs)} there')
print(f'   primes of the stream missing from the data file: {len(missing)}')
print(f'   data-file numbers rejected by the independent filter: {len(extra)}')
for n in missing[:5]:
    print('   MISSING', n)
for n in extra[:5]:
    print('   EXTRA', n)
print('   RESULT:', 'identical' if not missing and not extra and mine == theirs else 'DIFFERENT')
