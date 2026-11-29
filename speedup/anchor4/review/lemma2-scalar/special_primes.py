#!/usr/bin/env python3
"""Completeness on primes whose n-1 is built to stress the scalar anchors:
high powers of 2 / 3 (tested level below the full power, prime powers above 2^62),
squares and cubes of primes above 48 (multi-digit baby-step giant-step), more than 48
small primes dividing n-1 (the hit list is capped), primes just below the anchor bound.

Every such n is a prime (reviewer's own Miller-Rabin, 40 random bases), so every verdict
other than "prime"/"probable-prime" is a wrong verdict.  The binary is run with several
option sets; in addition the harness runs 40 extra scalar rounds per prime on the state
that a4_decide built (mode A, listed coins) and every one of them must accept.

Usage: special_primes.py [seed] [count_per_family]
"""
import sys
import os
import random
import subprocess

sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__))
A4 = os.environ.get("A4", os.path.join(HERE, "a4"))
HARNESS = os.environ.get("HARNESS", os.path.join(HERE, "harness"))
SMALL = [p for p in range(2, 2000) if all(p % d for d in range(2, int(p ** 0.5) + 1))]


def is_prime(n, rng, rounds=40):
    if n < 2:
        return False
    for p in SMALL:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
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


def prime_with(M, bits, rng):
    """prime n = 1 + M*t with about `bits` bits (M even)"""
    assert M % 2 == 0
    tb = max(1, bits - M.bit_length())
    while True:
        t = rng.getrandbits(tb) | (1 << (tb - 1))
        n = 1 + M * t
        if is_prime(n, rng):
            return n


def families(rng, cnt):
    out = []
    for e in (17, 18, 20, 33, 62, 63, 64, 65, 100, 200):
        for _ in range(cnt):
            out.append((f"2^{e}", prime_with(2 ** e, rng.choice([e + 24, e + 80, 256, 520]), rng)))
    for e in (12, 13, 14, 20, 39, 40, 41, 45, 80):
        for _ in range(cnt):
            out.append((f"2*3^{e}", prime_with(2 * 3 ** e, rng.choice([int(e * 1.6) + 30, 300, 700]), rng)))
    for q, e in ((5, 9), (7, 8), (47, 3), (47, 4), (53, 2), (53, 3), (53, 4), (59, 3), (101, 3), (101, 4),
                 (1021, 2), (1021, 3), (2039, 1), (2039, 2), (2039, 6), (65521, 1), (65521, 2)):
        for _ in range(cnt):
            out.append((f"2*{q}^{e}", prime_with(2 * q ** e, rng.choice([q.bit_length() * e + 40, 400, 1100]), rng)))
    # many small primes
    for P in (60, 150, 230, 300, 450):
        M = 1
        for p in SMALL:
            if p <= P:
                M *= p
        for _ in range(cnt):
            out.append((f"primorial<= {P}", prime_with(M, M.bit_length() + rng.choice([20, 200, 600]), rng)))
    # mixed smooth part with high powers
    for _ in range(3 * cnt):
        M = 2 ** rng.randint(1, 70)
        for p in rng.sample(SMALL[1:300], rng.randint(3, 30)):
            M *= p ** rng.choice([1, 1, 1, 2, 3])
        out.append(("mixed", prime_with(M, M.bit_length() + rng.choice([30, 300]), rng)))
    # plain random primes
    for bits in (64, 65, 127, 128, 129, 200, 512, 1024):
        for _ in range(cnt):
            out.append((f"random{bits}", prime_with(2, bits, rng)))
    return out


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 7
    cnt = int(sys.argv[2]) if len(sys.argv) > 2 else 2
    rng = random.Random(seed)
    fam = families(rng, cnt)
    ns = [n for _, n in fam]
    print(f"{len(ns)} primes, {min(n.bit_length() for n in ns)}..{max(n.bit_length() for n in ns)} bits", flush=True)
    bad = 0
    option_sets = [[], ["-S"], ["-J"], ["--no-sqft3"], ["-S", "--no-sqft3"], ["-k", "256", "-S", "--no-sqft3"],
                   ["-k", "64"], ["-k", "20", "-S", "--no-sqft3"], ["-B", "70000", "--no-sqft3", "-S"]]
    for opts in option_sets:
        p = subprocess.run([A4, "-v", "--seeded"] + opts, input="\n".join(map(str, ns)) + "\n",
                           capture_output=True, text=True)
        lines = p.stdout.splitlines()
        if p.returncode != 0 or len(lines) != len(ns):
            print(f"opts {opts}: binary failed rc={p.returncode} lines={len(lines)} stderr={p.stderr[:300]}")
            bad += 1
            continue
        nscal = nfb = nbig = 0
        for (name, n), line in zip(fam, lines):
            verdict = line.split()[0]
            if verdict not in ("prime", "probable-prime"):
                bad += 1
                print(f"WRONG VERDICT opts={opts} family={name} n={n}: {line[:300]}")
            kv = dict(tok.split("=", 1) for tok in line.split() if "=" in tok)
            if kv.get("fallback") == "1":
                nfb += 1
            elif int(kv.get("scalar", "0")) > 0:
                nscal += 1
        print(f"opts {opts}: {len(ns)} verdicts, with scalar rounds {nscal}, fallback {nfb}, wrong {bad}", flush=True)
    # extra scalar rounds on the real state, 40 coins each, two modes and two targets
    for (k, mode, bound) in ((128, 1, 0), (128, 0, 0), (256, 1, 0), (64, 2, 0), (128, 1, 70000)):
        reqs = []
        coins = []
        for n in ns:
            bs = [rng.randrange(1, n) for _ in range(38)] + [1, n - 1]
            coins.append(bs)
            reqs.append(f"A {n} {k} {mode} {bound} {len(bs)} " + " ".join(map(str, bs)))
        p = subprocess.run([HARNESS, "selftest"], input="\n".join(reqs) + "\n", capture_output=True, text=True)
        if p.returncode != 0:
            print(f"harness failed: {p.stderr[:300]}")
            bad += 1
            continue
        hooked = rounds = 0
        maxlev = 0
        cur = None
        anch = {}
        for line in p.stdout.splitlines():
            tag, _, rest = line.partition(" ")
            if tag == "R":
                cur = int(rest.split()[0])
                if " hook=1" in rest:
                    hooked += 1
                elif "verdict=composite" in rest:
                    bad += 1
                    print(f"WRONG VERDICT (harness) k={k} mode={mode}: {rest[:300]}")
            elif tag == "H":
                q, v, kap, T, h = rest.split()
                anch.setdefault(cur, []).append((int(q), int(v), int(kap)))
            elif tag == "M":
                rounds += len(rest.strip())
                if "0" in rest:
                    bad += 1
                    print(f"SCALAR ROUND REJECTS A PRIME k={k} mode={mode} n={cur} anchors={anch.get(cur)} bits={rest.strip()}")
        lowered = sum(1 for n in anch if any(kap < v for (q, v, kap) in anch[n]))
        bsgs_multi = sum(1 for n in anch if any(q > 48 and kap > 1 for (q, v, kap) in anch[n]))
        most = max((len(a) for a in anch.values()), default=0)
        print(f"harness k={k} mode={mode} bound={bound}: reached rounds {hooked}/{len(ns)}, scalar rounds {rounds}, "
              f"primes with kap<v: {lowered}, with q>48 and kap>1: {bsgs_multi}, max anchors in use: {most}, wrong so far {bad}",
              flush=True)
    print("RESULT:", "FAILED" if bad else "ok")
    sys.exit(1 if bad else 0)


if __name__ == "__main__":
    main()
