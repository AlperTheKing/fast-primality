#!/usr/bin/env python3
"""Baby-step giant-step coverage sweep: for primes n and a prime q > 48 with q^kap | n-1,
the real anchor_build is called with every `uses` in 1..52 (every table size T that the
program can choose for that q and level), and every b in [1,n-1] is run through the real
scalar_round.  n is prime, so every coin must be accepted (all q residues at every digit
are reachable).  Also composite n = p1*p2 with both primes = 1 mod q for the same sweep,
compared with the predicate."""
import sys, os, random
from math import gcd
sys.set_int_max_str_digits(0)
import verify_code as V
rng = random.Random(1)
ck = V.Checker()
reqs = []; meta = []
# primes n = t*q^kap + 1, smallest t
cases = []
for q in [p for p in range(53, 3000) if V.is_prime_small(p)]:
    for kap in (1, 2):
        if q ** kap > 300000:
            continue
        t = 2
        while not V.is_prime_small(t * q ** kap + 1) or (t % q == 0):
            t += 2
        n = t * q ** kap + 1
        if n > 700000 or (kap == 1 and q > 700 and q % 7 != 3):
            continue
        cases.append((n, q, kap))
for (n, q, kap) in cases:
    v = V.vq(n - 1, q)
    # an element of exact order q^v
    while True:
        g = pow(rng.randrange(2, n - 1), (n - 1) // q ** v, n)
        if pow(g, q ** (v - 1), n) != 1:
            break
    for uses in range(1, 53):
        reqs.append(f"B {n} {uses} 1 {q} {v} {kap} {g} 0")
        meta.append((n, q, kap, uses))
print(f"tsweep primes: {len(cases)} (n,q,kap) cases, {len(reqs)} requests", flush=True)
res = V.run_harness(reqs)
Ts = set(); rounds = 0
for (n, q, kap, uses), r in zip(meta, res):
    Ts.add((q, kap, r["anchors"][0][3]))
    rounds += r["total"]
    if r["count"] != n - 1 or r["total"] != n - 1:
        ck.fail(f"prime n={n} q={q} kap={kap} uses={uses} T={r['anchors'][0][3]}: accepted {r['count']} of {n-1}")
print(f"tsweep primes: scalar rounds {rounds}, distinct (q,kap,T) tables {len(Ts)}, mismatches {len(ck.bad)}", flush=True)
# composites
reqs = []; meta = []
for q in (53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149):
    ps = V.primes_cong1(2 * q, 6)
    done = False
    for i in range(len(ps)):
        for j in range(i + 1, len(ps)):
            n = ps[i] * ps[j]
            if V.vq(n - 1, q) == 1 and n < 400000 and not done:
                gs = V.all_anchors(n, q, 1)
                g = rng.choice(gs)
                for uses in range(1, 53):
                    reqs.append(f"B {n} {uses} 1 {q} 1 1 {g} 0")
                    meta.append((n, q, uses, g))
                done = True
print(f"tsweep composites: {len(reqs)} requests", flush=True)
res = V.run_harness(reqs)
cache = {}
rounds = 0
for (n, q, uses, g), r in zip(meta, res):
    key = (n, g)
    if key not in cache:
        S = set(pow(g, j, n) for j in range(q))
        e = (n - 1) // q
        acc = [b for b in range(1, n) if pow(b, e, n) in S]
        s = sum(acc) & V.MASK
        x = 0
        for b in acc:
            x ^= (b * V.K) & V.MASK
        cache[key] = (len(acc), s, x)
    rounds += r["total"]
    if (r["count"], r["sum"], r["xor"]) != cache[key]:
        ck.fail(f"composite n={n} q={q} uses={uses} T={r['anchors'][0][3]}: code accepts {r['count']}, predicate {cache[key][0]}")
print(f"tsweep composites: {len(cache)} moduli, scalar rounds {rounds}, mismatches {len(ck.bad)}")
print("RESULT:", "FAILED" if ck.bad else "ok")
