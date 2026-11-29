"""List (d): the primes of grhprime/bench/vectors/primes.jsonl (field "hex").
Their certificates are re-checked here with this directory's own code: every Pocklington
node (F | n-1, F^2 > n, witness per prime of F), every trial-division leaf, the Proth node."""
import json
import os
import sys
from math import gcd

import plib
from plib import trial_prime, proth

HERE = os.path.dirname(os.path.abspath(__file__))
SRC = os.path.join(HERE, "..", "..", "..", "..", "grhprime", "bench", "vectors", "primes.jsonl")
OUT = os.path.join(HERE, "lists")


def check(cert):
    n = int(cert["n"], 16)
    t = cert["type"]
    if t == "trial_division":
        assert n < plib.SIEVE_LIMIT ** 2
        return n if trial_prime(n) else None
    if t == "proth":
        k = int(cert["k"], 16)
        m = cert["m"]
        a = cert["a"]
        assert n == k * (1 << m) + 1 and k < (1 << m)
        if pow(a, (n - 1) // 2, n) != n - 1:
            return None
        return n
    if t == "pocklington":
        F = 1
        for f in cert["factors"]:
            q = check(f["cert"])
            if q is None:
                return None
            e, a = f["e"], f["a"]
            if (n - 1) % (q ** e):
                return None
            F *= q ** e
            if pow(a, n - 1, n) != 1 or gcd(pow(a, (n - 1) // q, n) - 1, n) != 1:
                return None
        if F * F <= n:
            return None
        return n
    raise ValueError("certificate type %s" % t)


rows = [json.loads(l) for l in open(SRC)]
out = []
names = []
for r in rows:
    n = int(r["hex"], 16)
    assert int(r["certificate"]["n"], 16) == n
    assert n.bit_length() == r["bits"]
    ok = check(r["certificate"])
    print("%-22s %6d bits  mod 24 = %2d  %s" % (r["id"], r["bits"], n % 24, "proved" if ok == n else "NOT PROVED"), flush=True)
    if ok == n:
        out.append(n)
        names.append(r["id"])
for lim, name in ((4096, "d_vectors_le4096.txt"), (8192, "d_vectors_8192.txt"), (16384, "d_vectors_16384.txt")):
    sel = [n for n in out if (n.bit_length() <= 4096 if lim == 4096 else n.bit_length() == lim)]
    with open(os.path.join(OUT, name), "w") as f:
        f.write("\n".join(map(str, sel)) + "\n")
    print(name, len(sel))
print("vectors proved: %d of %d" % (len(out), len(rows)))
