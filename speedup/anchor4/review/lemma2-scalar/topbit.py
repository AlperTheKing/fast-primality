#!/usr/bin/env python3
"""Moduli whose bit length is a multiple of 64 (top limb has its top bit set, nsh = 0):
(1) primes just below 2^64, 2^128, 2^192, 2^256, 2^320: binary verdict and 60 scalar rounds on the real state;
(2) composites p1*p2 with bit length exactly 64, 128, 192: synthetic state, structured coins."""
import sys, os, random, subprocess
from math import gcd
sys.set_int_max_str_digits(0)
import verify_code as V
HERE = os.path.dirname(os.path.abspath(__file__))
A4 = os.environ.get("A4", os.path.join(HERE, "a4"))
rng = random.Random(31)
bad = 0
# (1) primes at the top of the limb range
primes = []
for L in (64, 128, 192, 256, 320):
    n = 2 ** L - 1
    got = 0
    while got < 6:
        if V.is_probable_prime(n, 40):
            primes.append(n)
            got += 1
        n -= 2
p = subprocess.run([A4, "-v", "--seeded"], input="\n".join(map(str, primes)) + "\n", capture_output=True, text=True)
for n, line in zip(primes, p.stdout.splitlines()):
    if line.split()[0] not in ("prime", "probable-prime"):
        bad += 1
        print("WRONG VERDICT", n, line[:200])
reqs = []
for n in primes:
    bs = [rng.randrange(1, n) for _ in range(57)] + [1, n - 1, n - 2]
    reqs.append(f"A {n} 128 1 0 {len(bs)} " + " ".join(map(str, bs)))
res = V.run_harness(reqs)
rounds = 0
for n, r in zip(primes, res):
    if r["hook"] == "1":
        rounds += len(r["M"])
        if "0" in r["M"]:
            bad += 1
            print("SCALAR ROUND REJECTS PRIME", n, r["anchors"], r["M"])
    elif r.get("verdict") == "composite":
        bad += 1
        print("PRIME REJECTED", n, r["raw"][:200])
print(f"(1) {len(primes)} primes with bit length in (64,128,192,256,320): scalar rounds run {rounds}, wrong {bad}")
# (2) composites with bit length a multiple of 64
ck = V.Checker()
reqs = []
meta = []
plans = [[(2, 2), (3, 2)], [(2, 3), (53, 1)], [(2, 1), (3, 1), (5, 1), (7, 1), (61, 2)], [(2, 4), (1009, 1)], [(2, 2), (3, 5), (257, 1)]]
for L in (64, 128, 192):
    made = 0
    while made < 12:
        qk = rng.choice(plans)
        M = 1
        spec_q = []
        for (q, kap) in qk:
            v = kap + rng.choice([0, 0, 1])
            spec_q.append((q, v, kap))
            M *= q ** v
        if M.bit_length() > L // 2 - 12:
            continue        # keep enough candidates for the prime search
        p1 = V.find_prime_1mod(M, L // 2, rng)
        p2 = V.find_prime_1mod(M, L - p1.bit_length() + rng.choice([0, 1]), rng)
        n = p1 * p2
        if p1 == p2 or n.bit_length() != L or any(V.vq(n - 1, q) != v for (q, v, kap) in spec_q):
            continue
        ps = [p1, p2]
        spec = []
        for (q, v, kap) in spec_q:
            g = V.crt([V.element_of_order(p, p, q, v, rng) for p in ps], ps)
            spec.append((q, v, kap, g))
        d = 1
        for (q, v, kap, g) in spec:
            d *= q ** kap
        def rand_L():
            return V.crt([pow(rng.randrange(1, p), (p - 1) // gcd(n - 1, p - 1), p) for p in ps], ps)
        bs = []
        for _ in range(30):
            b = pow(rand_L(), d, n)
            for (q, v, kap, g) in spec:
                b = b * pow(g, rng.randrange(q ** v), n) % n
            bs.append(b)
            (q, v, kap, g) = rng.choice(spec)
            j = q ** rng.randrange(0, v) * rng.randrange(1, q)
            i = rng.randrange(2)
            bs.append(b * V.crt([pow(g, j, p) if t == i else 1 for t, p in enumerate(ps)], ps) % n)
        bs += [rand_L() for _ in range(10)] + [rng.randrange(1, n) for _ in range(10)] + [1, n - 1, n - 2, p1, p2]
        reqs.append(f"B {n} {rng.choice([1, 13, 52])} {len(spec)} " + " ".join(f"{a} {b} {c} {g}" for a, b, c, g in spec)
                    + f" {len(bs)} " + " ".join(map(str, bs)))
        meta.append((n, spec, bs))
        made += 1
res = V.run_harness(reqs)
acc = rej = 0
for (n, spec, bs), r in zip(meta, res):
    sets = ck.anchor_sets(n, r["anchors"])
    exp = ck.compare_listed(r, sets, bs, f"topbit n={n}")
    acc += exp.count("1"); rej += exp.count("0")
print(f"(2) {len(meta)} composites with bit length in (64,128,192): coins {ck.rounds}, predicate accepts {acc} rejects {rej}, mismatches {len(ck.bad)}")
print("RESULT:", "FAILED" if (bad or ck.bad) else "ok")
