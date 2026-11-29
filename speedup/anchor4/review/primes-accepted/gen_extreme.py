"""Primes whose least prime quadratic non-residue is very large.

N = 8 P j + 1 with P = product of the odd primes <= x: N = 1 mod 8 and N = 1 mod p, so
every prime <= x is a quadratic residue of N (reciprocity, N = 1 mod 4).  Proved by
Pocklington from the fully factored F = 8 P ... > sqrt(N).

  x = 4093 (every prime below 4096): A4 finds no small non-residue -> its Miller-Rabin branch
  x = 4091 and (4093/N) = -1: a = c = 4093, the largest values A4 can choose
  x = 1000, 2000: a just above x
"""
import os
import random
import sys
import time

import plib
from plib import SMALL, jacobi, pocklington
from genlib import Certs, window, run_pp, prod

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "lists")
rng = random.Random("a4-review-extreme")
certs = Certs(os.path.join(OUT, "certs_extreme.jsonl"))
found = []
t0 = time.time()


def search(x, want_a=None, count=1, jbits=40):
    primes = [p for p in SMALL if p <= x]
    P = prod(primes[1:])
    A = 8 * P
    got = 0
    while got < count:
        j0 = rng.getrandbits(jbits) | (1 << (jbits - 1))
        cands = window(A, 1, j0, 6000)
        if want_a:
            cands = [n for n in cands if jacobi(want_a, n) == -1]
        while cands and got < count:
            n = run_pp(cands)
            if n is None:
                break
            cands = cands[cands.index(n) + 1 :]
            if pocklington(n, primes):
                certs.add(n, "pocklington", primes, "extreme x=%d" % x)
                lnr = next((p for p in SMALL if jacobi(p, n) == -1), None)
                assert all(jacobi(p, n) == 1 for p in primes)
                found.append(n)
                got += 1
                print("extreme x=%d: %d bits, least prime non-residue %s, mod 24 = %d, %.0fs" % (x, n.bit_length(), lnr, n % 24, time.time() - t0), flush=True)


search(1000, count=2)
search(2000, count=2)
search(4091, want_a=4093, count=2)
search(4093, count=2)
certs.close()
with open(os.path.join(OUT, "c_extreme.txt"), "w") as f:
    f.write("\n".join(map(str, found)) + "\n")
print("extreme: %d primes in %.0f s" % (len(found), time.time() - t0))
