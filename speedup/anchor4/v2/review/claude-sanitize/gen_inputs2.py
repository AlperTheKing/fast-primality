#!/usr/bin/env python3
"""More inputs (deterministic), written into in/.

learn.txt        primes n with n-1 = 2^e * 3*5*7*11*13 * m, m without prime factors below 2^20: the anchors
                 are small, scalar rounds are planned, and an unused axis q <= 47 is likely (learning);
                 e >= 3 gives the 2-part doubling instead
small_sweep.txt  the odd numbers 3..2999 and 1500 odd numbers below 10^6 (for the heavy builds:
                 --no-trial -B 64 -k 40, as in the self test)
holdout_4096_5.txt, holdout_8192_2.txt   shorter prefixes for the differential runs
crlf.txt         a few inputs with CR LF line ends and blank lines
"""
import os, random

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "in")
rnd = random.Random(20261130)
exec(open(os.path.join(HERE, "gen_inputs.py")).read().split("# ---- holdouts and constructed composites")[0].split("rnd = random.Random(20261129)")[1])

learn = []
base = 3 * 5 * 7 * 11 * 13
small = [p for p in PR if p < 3000]
for bits in (72, 100, 128, 160, 192, 256, 384, 512, 768, 1024):
    for e in (1, 1, 2, 3, 5):
        while True:
            m = rnd.getrandbits(bits - base.bit_length() - e) | 1 | (1 << (bits - base.bit_length() - e - 1))
            if any(m % p == 0 for p in small):
                continue
            n = (2**e) * base * m + 1
            if is_prime(n):
                learn.append(n)
                break
write("learn.txt", learn)
sweep = list(range(3, 3000, 2)) + sorted(rnd.sample(range(3001, 10**6, 2), 1500))
write("small_sweep.txt", sweep)
for name, cnt in (("holdout_4096", 5), ("holdout_8192", 2)):
    lines = open(os.path.join(OUT, name + ".txt")).read().split()
    write("%s_%d.txt" % (name, cnt), [int(x) for x in lines[:cnt]])
with open(os.path.join(OUT, "crlf.txt"), "w") as f:
    f.write("1000003\r\n\r\n\n18446744073709551557\r\n  340282366920938463463374607431768211297\n+97\n")
print("crlf.txt written")
