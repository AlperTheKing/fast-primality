#!/usr/bin/env python3
"""Independent re-verification of the round-2a timing corpus (written by the lead, not by the implementer).

Usage: python3 -I verify_corpus_independent.py /path/to/impl-r2/bench/corpus

Checks, with Python integers only:
  * every manifest row: SHA-256 of the input file, exact bit length, class modulo 8, Jacobi symbol (5/N);
  * every prime: its certificate, by the large-factor criterion
        F = q^e divides N-1, F^2 > N, a^(N-1) = 1 (mod N), gcd(a^((N-1)/q) - 1, N) = 1,  q a proven prime,
    where q is proven either by a chain of the same criterion down to a leaf below 2^32 (trial division)
    or as a Mersenne prime 2^m - 1 by the Lucas-Lehmer recurrence (m proven by trial division);
  * every composite: equals the product of its two proven prime factors.
"""
import csv, hashlib, json, math, os, sys, time

def is_prime_small(n):
    if n < 2: return False
    if n % 2 == 0: return n == 2
    r = math.isqrt(n)
    f = 3
    while f <= r:
        if n % f == 0: return False
        f += 2
    return True

def lucas_lehmer(m):
    q = (1 << m) - 1
    s = 4
    for _ in range(m - 2):
        s = (s * s - 2) % q
    return s == 0

def jacobi(a, n):
    assert n > 0 and n % 2 == 1
    a %= n
    t = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5): t = -t
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3: t = -t
        a %= n
    return t if n == 1 else 0

def criterion(N, q, e, a):
    """Large-factor criterion; q must already be proven prime by the caller."""
    F = q ** e
    if N <= 2 or N % 2 == 0: return "N not odd > 2"
    if (N - 1) % F: return "F does not divide N-1"
    if F * F <= N: return "F^2 <= N"
    if not (1 < a < N): return "bad witness"
    y = pow(a, (N - 1) // q, N)
    if math.gcd(y - 1, N) != 1: return "gcd condition fails"
    if pow(y, q, N) != 1: return "a^(N-1) != 1"
    return None

proven = {}          # certificate path -> proven prime (int)
mersenne_ok = {}

def prove(cdir, rel):
    if rel in proven: return proven[rel]
    c = json.load(open(os.path.join(cdir, rel)))
    t = c["type"]
    if t == "root_power":
        m, e, k, a = int(c["m"]), int(c["power"]), int(c["k"], 16), int(c["a"])
        if m not in mersenne_ok:
            mersenne_ok[m] = is_prime_small(m) and m % 2 == 1 and lucas_lehmer(m)
        if not mersenne_ok[m]: raise SystemExit(f"{rel}: 2^{m}-1 not proven prime")
        q = (1 << m) - 1
        N = k * q ** e + 1
        err = criterion(N, q, e, a)
        if err: raise SystemExit(f"{rel}: {err}")
    elif t == "chain":
        leaf = int(c["leaf"], 16)
        if not (2 <= leaf < 2 ** 32 and is_prime_small(leaf)): raise SystemExit(f"{rel}: bad leaf")
        known = {leaf}
        steps = [(int(n, 16), int(q, 16), int(a, 16)) for n, q, a in c["steps"]]
        steps.append((int(c["top"][0], 16), None, int(c["top"][1], 16)))
        pending = list(steps)
        N = int(c["top"][0], 16)
        progress = True
        while pending and progress:
            progress = False
            rest = []
            for n, q, a in pending:
                if q is None:
                    # the top-level step: its q is the largest proven value dividing n-1 with q^2 > n
                    cands = [x for x in known if (n - 1) % x == 0 and x * x > n]
                    if not cands: rest.append((n, q, a)); continue
                    q2 = max(cands)
                else:
                    if q not in known: rest.append((n, q, a)); continue
                    q2 = q
                err = criterion(n, q2, 1, a)
                if err: raise SystemExit(f"{rel}: step for a {n.bit_length()}-bit number: {err}")
                known.add(n); progress = True
            pending = rest
        if pending: raise SystemExit(f"{rel}: {len(pending)} chain steps could not be linked")
        if N not in known: raise SystemExit(f"{rel}: top not proven")
    else:
        raise SystemExit(f"{rel}: not a prime certificate ({t})")
    proven[rel] = N
    return N

def main(cdir):
    rows = list(csv.DictReader(open(os.path.join(cdir, "manifest.csv"))))
    counts = {}
    t0 = time.time()
    for r in rows:
        raw = open(os.path.join(cdir, r["file"]), "rb").read()
        if hashlib.sha256(raw).hexdigest() != r["sha256"]: raise SystemExit(f"{r['file']}: hash mismatch")
        N = int(raw.decode().strip(), 16)
        bits = int(r["bits"])
        if N.bit_length() != bits: raise SystemExit(f"{r['file']}: bit length {N.bit_length()}")
        cls = {1: "phi8", 5: "phi4", 3: "s7", 7: "s7"}[N % 8]
        if r["kind"] == "prime":
            if cls != r["class"]: raise SystemExit(f"{r['file']}: class {cls} != {r['class']}")
            if jacobi(5, N) != int(r["jacobi5"]): raise SystemExit(f"{r['file']}: (5/N) mismatch")
            P = prove(cdir, r["certificate"])
            if P != N: raise SystemExit(f"{r['file']}: certificate proves a different number")
            counts[(bits, cls, int(r["jacobi5"]))] = counts.get((bits, cls, int(r["jacobi5"])), 0) + 1
        else:
            c = json.load(open(os.path.join(cdir, r["certificate"])))
            if c["type"] != "product": raise SystemExit(f"{r['file']}: composite without product certificate")
            p, q = (prove(cdir, f) for f in c["factors"])
            if p * q != N or p == q: raise SystemExit(f"{r['file']}: not the product of its two factors")
            if p.bit_length() * 2 != bits or q.bit_length() * 2 != bits: raise SystemExit(f"{r['file']}: unbalanced")
            counts[(bits, "composite", 0)] = counts.get((bits, "composite", 0), 0) + 1
        print(f"ok {r['file']}  ({time.time()-t0:.0f}s)", flush=True)
    print("ALL OK")
    for key in sorted(counts): print(key, counts[key])
    print("primes:", sum(v for k, v in counts.items() if k[1] != "composite"), "composites:", sum(v for k, v in counts.items() if k[1] == "composite"))

if __name__ == "__main__":
    main(sys.argv[1])
