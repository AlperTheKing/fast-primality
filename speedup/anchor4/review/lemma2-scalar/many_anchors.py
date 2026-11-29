#!/usr/bin/env python3
"""Primes whose n-1 has very many small prime factors (more hits than the 48-entry
list, many primes above 48 retained by the planner at large targets k).
Checks: verdict is never 'composite'; the dm printed by -v equals the product of the
q^kappa listed in sa= (detects truncated or inconsistent plan output)."""
import sys, os, random, subprocess
sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__))
A4 = os.environ.get("A4", os.path.join(HERE, "a4"))
SMALL = [p for p in range(2, 30000) if all(p % d for d in range(2, int(p ** 0.5) + 1))]

def is_prime(n, rng, rounds=40):
    for p in SMALL[:300]:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2; s += 1
    for _ in range(rounds):
        a = rng.randrange(2, n - 1)
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

def prime_with(M, extra_bits, rng):
    while True:
        t = rng.getrandbits(extra_bits) | (1 << (extra_bits - 1))
        n = 1 + M * t
        if is_prime(n, rng):
            return n

rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 5)
ns = []
# (a) all primes up to P
for P in (230, 400, 700):
    M = 1
    for p in SMALL:
        if p <= P:
            M *= p
    ns.append(prime_with(M, 40, rng))
    ns.append(prime_with(M * 2 ** 20 * 3 ** 15 * 5 ** 9, 300, rng))
# (b) 2 and many primes above 48 (the planner may keep or drop them)
for lo, cnt in ((53, 47), (53, 60), (211, 47), (1009, 47), (2003, 40), (10007, 47)):
    M = 2
    for p in [p for p in SMALL if p >= lo][:cnt]:
        M *= p
    ns.append(prime_with(M, 64, rng))
    ns.append(prime_with(M, 700, rng))
# (c) squares of primes above 48
M = 2
for p in [p for p in SMALL if p >= 53][:24]:
    M *= p * p
ns.append(prime_with(M, 100, rng))
ns.append(prime_with(M, 900, rng))
print(f"{len(ns)} primes, {min(n.bit_length() for n in ns)}..{max(n.bit_length() for n in ns)} bits", flush=True)
bad = 0
for opts in ([], ["-S"], ["-J"], ["-k", "256"], ["-k", "1024", "-S", "--no-sqft3"], ["-k", "2048", "-S", "--no-sqft3"],
             ["-k", "4096", "-S", "--no-sqft3"], ["-k", "4096", "-J", "--no-sqft3"], ["-k", "4096"],
             ["-k", "1024", "-S", "--no-sqft3", "-B", "1000000"]):
    p = subprocess.run([A4, "-v", "--seeded"] + opts, input="\n".join(map(str, ns)) + "\n", capture_output=True, text=True)
    lines = p.stdout.splitlines()
    if p.returncode != 0 or len(lines) != len(ns):
        print(f"opts {opts}: rc={p.returncode} lines={len(lines)} stderr={p.stderr[-600:]}")
        bad += 1
        continue
    most = 0; trunc = 0; nscal = 0; fb = 0
    for n, line in zip(ns, lines):
        verdict = line.split()[0]
        kv = dict(tok.split("=", 1) for tok in line.split() if "=" in tok)
        if verdict not in ("prime", "probable-prime"):
            bad += 1
            print(f"WRONG VERDICT opts={opts} n={n}: {line[:400]}")
            continue
        if kv.get("fallback") == "1":
            fb += 1
            continue
        sa = kv.get("sa", "-")
        if sa != "-":
            prod = 1
            items = sa.split(".")
            most = max(most, len(items))
            ok_parse = True
            for it in items:
                try:
                    q, e = it.split("^")
                    prod *= int(q) ** int(e)
                except ValueError:
                    ok_parse = False
            if not ok_parse or str(prod) != kv.get("dm"):
                trunc += 1
                if trunc <= 2:
                    print(f"PLAN OUTPUT INCONSISTENT opts={opts} bits={n.bit_length()}: anchors listed={len(items)} "
                          f"sa parsed={ok_parse} len(sa)={len(sa)} product has {len(str(prod))} digits, printed dm has {len(kv.get('dm',''))} digits")
                    print("   n =", n)
        if int(kv.get("scalar", "0")) > 0:
            nscal += 1
    print(f"opts {opts}: verdicts ok, fallback {fb}, with scalar rounds {nscal}, max scalar anchors listed {most}, "
          f"inconsistent plan lines {trunc}", flush=True)
print("RESULT:", "FAILED" if bad else "ok (verdicts)")
