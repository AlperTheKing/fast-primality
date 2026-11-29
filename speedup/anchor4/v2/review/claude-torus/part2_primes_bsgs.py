#!/usr/bin/env python3
"""Part 2, primes through the program at large q: a torus anchor of partial order whose
membership test uses the baby-step table (q > 48), which the self test of the program
(n < 10^5, bound 64) reaches rarely or never.

For q in a list and v in {2, 3} with q^v <= 2^20: primes n = q^v m - 1 (q not dividing m) of
BITS bits; for the discriminant c of the program, every t <= TMAX with ((t^2-c)/n) = -1 is
tried in Python until g' = u0^((n+1)/q^v) has order q^j with 0 < j < v.  Then
    a4v2 -k 128 -J -v -t T n        (seeded once, without the ladder once, OS coins RUNS times)
must answer probable-prime every time; the anchor list is read to see that q^j~(v-j) is in use.

usage: part2_primes_bsgs.py [SEED] [RUNS]
"""
import os, random, subprocess, sys, time
from common import is_prime, jacobi, rpow

BIN = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "target", "a4v2")
ONE = (1, 0)
seed = int(sys.argv[1]) if len(sys.argv) > 1 else 11
RUNS = int(sys.argv[2]) if len(sys.argv) > 2 else 8
rng = random.Random(seed)
t0 = time.time()
tally, bad = {}, []


def add(k, v=1):
    tally[k] = tally.get(k, 0) + v


def params(n):
    if n % 4 == 3:
        return -1
    if n % 8 == 5:
        return 2
    return next(a for a in range(3, 4096, 2) if is_prime(a) and jacobi(a, n) == -1)


def gen(q, v, bits):
    Q = q ** v
    while True:
        m = 2 * rng.getrandbits(bits - Q.bit_length() - 1) | (1 << (bits - Q.bit_length()))
        if m % q == 0:
            continue
        n = Q * m - 1
        if n % 8 == 1 and rng.random() < 0.7:
            continue  # keep the search for c short
        if is_prime(n):
            return n


SPEC = [(53, 2), (59, 2), (61, 2), (67, 2), (97, 2), (127, 2), (251, 2), (509, 2), (1021, 2), (53, 3), (67, 3), (101, 3)]
for q, v in SPEC:
    for bits in (128, 192):
        n = gen(q, v, bits)
        c = params(n)
        found = []
        ex = (n + 1) // q ** v
        for t in range(2 if c == -1 else 1, 4096):
            d = t * t - c
            if jacobi(d, n) != -1:
                continue
            di = pow(d, -1, n)
            g = rpow(((t * t + c) * di % n, (-2 * t * di) % n), ex, c, n)
            j, x = 0, g
            while x != ONE:
                x = rpow(x, q, c, n)
                j += 1
            assert j <= v
            if 0 < j < v:
                found.append((t, j))
                if len(found) == 2:
                    break
        add("primes generated")
        if not found:
            add("primes without a suitable t below 4096")
            continue
        for t, j in found:
            add("pairs (n, t) with a torus component of order q^j, 0 < j < v")
            want = "%d^%d~%d" % (q, j, v - j)
            for label, extra, reps in (("seeded", ["--seeded"], 1), ("seeded, no ladder", ["--seeded", "--no-ladder"], 1), ("OS coins", [], RUNS)):
                for _ in range(reps):
                    r = subprocess.run([BIN, "-k", "128", "-J", "-v", "-t", str(t)] + extra + [str(n)], capture_output=True, text=True)
                    line = r.stdout.strip()
                    f = dict(x.partition("=")[::2] for x in line.split()[1:] if "=" in x)
                    add("runs")
                    if not line.startswith("probable-prime"):
                        bad.append(("PRIME REJECTED", q, v, j, n, t, label, line))
                        continue
                    if f.get("fallback") == "1":
                        add("runs handed to the fallback test")
                        continue
                    if want in f.get("ta", "").split("."):
                        add("runs accepted with the anchor %s-type (q > 48, partial order) in use" % "q^j~gap")
                        add("  q = %d, v = %d" % (q, v))
                        if int(f.get("dlp", "0")) > 0:
                            add("  with giant steps counted (dlp > 0)")
                    else:
                        add("runs accepted, anchor at q not in the plan (ta=%s)" % ("other" if f.get("ta") else "?"))
for k in sorted(tally):
    print("%8d  %s" % (tally[k], k))
print("mismatches: %d" % len(bad))
for x in bad[:10]:
    print("  MISMATCH", x)
print("seed %d, %.1f s" % (seed, time.time() - t0))
sys.exit(1 if bad else 0)
