#!/usr/bin/env python3
"""Test driver for rqft_ref.py (reference) and rqft_fast.c (fast evaluation).  See rqft_spec.md section 7.

    RQFT_FAST=/path/to/rqft_fast python3 rqft_test.py <subcommand> [args]

Subcommands
    small HI              reference against fast, every pair 1 <= b, c < n, every odd n <= HI (S1, S2 omitted)
    primes COUNT SEED     COUNT random primes of 40..600 bits plus special primes: every qualifying pair must pass
    agree COUNT SEED      reference against fast on COUNT random (n, b, c), primes and composites of many kinds
    bigagree COUNT SEED   reference, fast and literal evaluation on n of 2700..4200 bits (block reduction path)
    identities HI COUNT SEED   the formulas of spec section 4 (triples of the source) against the reference
    lemmas HI             exact counts for every odd composite n <= HI against the counting bounds of the source
    mc SCALE SEED         acceptance counts for composites whose prime factors all exceed 50000
    mccheck TRIALS SEED   the sampling mode against exact enumeration, small composites with large acceptance
    scaled TRIALS SEED    exact and sampled acceptance for composites with small prime factors (S1, S2 omitted)
    search SEED           exact acceptance for all products of 2, 3, 5, 7 small primes in given ranges
    vectors FILE SEED     write the test vectors (JSON lines)

The fast binary is built with:  cc -O2 -o rqft_fast rqft_fast.c $(pkg-config --cflags --libs gmp)
"""
import json
import os
import random
import subprocess
import sys
import time
from fractions import Fraction
from math import gcd, isqrt

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rqft_ref as R

FAST = os.environ.get("RQFT_FAST", "./rqft_fast")
BOUND = R.BOUND


# ---------------------------------------------------------------------------------------------------------
# helpers

def run_fast(args, text):
    proc = subprocess.run([FAST] + args, input=text, capture_output=True, text=True)
    if proc.returncode != 0:
        sys.stdout.write(proc.stderr[-2000:])
        raise SystemExit("fast binary failed: %s (exit %d)" % (" ".join(args), proc.returncode))
    return proc.stdout, proc.stderr


def fast_pairs(cases, core=False, check=False):
    """cases: list of (n, b, c).  Returns the list of result lines of the fast binary."""
    text = "".join("%d %d %d\n" % t for t in cases)
    args = ["pair"] + (["--core"] if core else []) + (["--check"] if check else [])
    out, _ = run_fast(args, text)
    lines = out.split("\n")
    if lines and lines[-1] == "":
        lines.pop()
    if len(lines) != len(cases):
        raise SystemExit("fast binary returned %d lines for %d cases" % (len(lines), len(cases)))
    return lines


def gen_primes(count, minbits, maxbits, seed):
    out, _ = run_fast(["genprimes", str(count), str(minbits), str(maxbits), str(seed)], "")
    return [int(x) for x in out.split()]


SMALL_PRIMES = R.primes_upto(2000)


def is_probable_prime(n):
    """Trial division, base-2 power test, then the library test of sympy (used for test inputs only)."""
    if n < 2:
        return False
    for p in SMALL_PRIMES:
        if n == p:
            return True
        if n % p == 0:
            return False
    if pow(2, n - 1, n) != 1:
        return False
    from sympy import isprime
    return bool(isprime(n))


def v2(m):
    k = 0
    while m % 2 == 0:
        m //= 2
        k += 1
    return k


def crt2(r1, m1, r2, m2):
    """x = r1 mod m1, x = r2 mod m2 (coprime moduli), 0 <= x < m1 m2."""
    return (r1 + m1 * (((r2 - r1) * pow(m1, -1, m2)) % m2)) % (m1 * m2)


def factor_small(n):
    f = {}
    d = 3
    m = n
    while d * d <= m:
        while m % d == 0:
            f[d] = f.get(d, 0) + 1
            m //= d
        d += 2
    if m > 1:
        f[m] = f.get(m, 0) + 1
    return f


# arithmetic in F_q[i]/(i^2 - d), d a non-residue; elements are (u0, u1) = u0 + u1 i

def f2_mul(u, v, q, d):
    return ((u[0] * v[0] + d * u[1] * v[1]) % q, (u[0] * v[1] + u[1] * v[0]) % q)


def f2_pow(u, e, q, d):
    r = (1, 0)
    for bit in bin(e)[2:]:
        r = f2_mul(r, r, q, d)
        if bit == "1":
            r = f2_mul(r, u, q, d)
    return r


def nonresidue(q, rng):
    while True:
        d = rng.randrange(2, q)
        if R.symbol(d, q) == -1:
            return d


# ---------------------------------------------------------------------------------------------------------
# the family n = p q with q = j (p - 1) - 1: explicit pairs that pass, or fail in step 4 or 5 (spec 7.4)

def family_modulus(p, parity, rng, jmax=200000):
    """Smallest-ish j of the given parity (0 even, 1 odd), from a random start, with q = j (p-1) - 1 prime."""
    j = rng.randrange(2, 400) * 2 + parity
    for _ in range(jmax):
        q = j * (p - 1) - 1
        if q > BOUND and is_probable_prime(q):
            return j, q
        j += 2
    raise SystemExit("no prime q found")


def unit_fp(p, u, rng):
    """a in F_p^*, a != +-1, whose order has 2-part exactly 2^u."""
    v = v2(p - 1)
    odd = (p - 1) >> v
    assert u <= v
    while True:
        a = pow(rng.randrange(2, p - 1), 1 << (v - u), p)
        if a in (1, p - 1):
            continue
        if u == 0 or pow(a, odd << (u - 1), p) == p - 1:
            return a


def unit_fq2(p, q, d, u, rng):
    """y in F_{q^2} \\ F_q of order dividing p - 1 (which divides q + 1), 2-part of the order exactly 2^u."""
    v = v2(p - 1)
    odd = (p - 1) >> v
    assert (q + 1) % (p - 1) == 0 and u <= v
    cof = (q * q - 1) // (p - 1)
    while True:
        y = f2_pow((rng.randrange(q), rng.randrange(1, q)), cof << (v - u), q, d)
        if y[1] == 0:
            continue
        if u == 0 or f2_pow(y, odd << (u - 1), q, d) == (q - 1, 0):
            return y


def family_pair(p, q, kind, rng, u=0):
    """kind 'pass': 2-parts 2^u at both primes; 'step5': 2-parts differ; 'step4': norm differs from w^2."""
    n = p * q
    d = nonresidue(q, rng)
    v = v2(p - 1)
    if kind == "pass":
        a = unit_fp(p, u, rng)
        y = unit_fq2(p, q, d, u, rng)
        bp, cp = (a + pow(a, -1, p)) % p, p - 1
    elif kind == "step5":
        up = rng.randrange(0, v + 1)
        uq = rng.choice([t for t in range(0, v + 1) if t != up])
        a = unit_fp(p, up, rng)
        y = unit_fq2(p, q, d, uq, rng)
        bp, cp = (a + pow(a, -1, p)) % p, p - 1
    elif kind == "step4":
        while True:
            a1 = pow(rng.randrange(2, p), 2, p)
            a2 = pow(rng.randrange(2, p), 2, p)
            if a1 != a2 and (a1 * a2) % p != 1 and (a1 + a2) % p != 0:
                break
        y = unit_fq2(p, q, d, rng.randrange(0, v + 1), rng)
        bp, cp = (a1 + a2) % p, (-a1 * a2) % p
    else:
        raise ValueError(kind)
    bq, cq = (2 * y[0]) % q, q - 1          # trace and minus the norm (the norm is 1)
    return crt2(bp, p, bq, q), crt2(cp, p, cq, q)


def family_case(p, q, kind, rng, u=0):
    """As family_pair, repeated until the reference confirms the intended outcome (a pair whose b shares a
    factor with n, for example, is discarded)."""
    want = {"pass": "pass", "step4": "step4", "step5": "step5"}[kind]
    for _ in range(200):
        b, c = family_pair(p, q, kind, rng, u)
        if b == 0 or c == 0:
            continue
        res = R.rqft_pair(p * q, b, c)
        if res["stage"] == want and (kind != "pass" or res["j"] == u - 1):
            return b, c
    raise SystemExit("family construction failed: %s" % kind)


# ---------------------------------------------------------------------------------------------------------
# subcommand: small

def cmd_small(hi):
    t0 = time.time()
    total = 0
    stages = {}
    for n in range(3, hi + 1, 2):
        cases = [(n, b, c) for b in range(1, n) for c in range(1, n)]
        fast = fast_pairs(cases, core=True)
        for (nn, b, c), line in zip(cases, fast):
            res = R.rqft_pair(nn, b, c, prescreen=False)
            ref = R.format_result(res)
            if ref != line:
                raise SystemExit("MISMATCH n=%d b=%d c=%d\n ref : %s\n fast: %s" % (nn, b, c, ref, line))
            stages[res["stage"]] = stages.get(res["stage"], 0) + 1
            if res["stage"] in ("step3", "step4", "step5") and is_probable_prime(nn):
                raise SystemExit("PRIME REJECTED n=%d b=%d c=%d" % (nn, b, c))
        total += len(cases)
    print("small: odd n in [3, %d], all pairs 1 <= b, c < n: %d pairs, reference == fast on every one"
          % (hi, total))
    print("small: stage counts", dict(sorted(stages.items())), "seconds %.1f" % (time.time() - t0))


# ---------------------------------------------------------------------------------------------------------
# subcommand: primes

def special_primes():
    out = []
    for e in (61, 89, 107, 127, 521, 607):                 # 2^e - 1 (n + 1 a power of two)
        out.append(("2^%d-1" % e, (1 << e) - 1))
    found = 0
    for e in (40, 64, 96, 128, 200, 256, 300, 400, 500, 590):  # k 2^e + 1 and k 2^e - 1, k small odd
        for sign in (1, -1):
            k = 3
            while True:
                n = k * (1 << e) + sign
                if is_probable_prime(n):
                    out.append(("%d*2^%d%+d" % (k, e, sign), n))
                    found += 1
                    break
                k += 2
    return out


def cmd_primes(count, seed):
    t0 = time.time()
    rng = random.Random(seed)
    primes = gen_primes(count, 40, 600, seed)
    specials = special_primes()
    allp = primes + [n for _, n in specials]
    hist = {}
    for n in allp:
        hist[n % 8] = hist.get(n % 8, 0) + 1
    print("primes: %d random primes of 40..600 bits (seed %d) + %d special primes; n mod 8 histogram %s"
          % (len(primes), seed, len(specials), dict(sorted(hist.items()))))
    # (a) fast evaluation, 120 random pairs per prime, full procedure including S1, S2
    text = "".join("%d %d %d\n" % (n, 120, rng.getrandbits(62) + 1) for n in allp)
    out, err = run_fast(["mc"], text)
    tot_trials = tot_qual = tot_pass = bad = 0
    for n, line in zip(allp, out.strip().split("\n")):
        f = line.split()
        if f[1] == "prescreen":
            print("primes: PRIME REJECTED by the pre-screen", n)
            bad += 1
            continue
        trials, g, skip, qual, s3, s4, s5, ok = (int(x) for x in f[1:])
        tot_trials += trials
        tot_qual += qual
        tot_pass += ok
        if g or s3 or s4 or s5 or ok != qual:
            print("primes: PRIME REJECTED", line)
            bad += 1
    print("primes: fast: %d pairs drawn, %d qualified, %d accepted, %d primes with any rejection"
          % (tot_trials, tot_qual, tot_pass, bad))
    # (b) fast against literal evaluation inside the binary, 2 qualifying pairs for every 4th prime
    sub = allp[::4]
    cases = []
    for n in sub:
        got = 0
        while got < 2:
            b, c = rng.randrange(1, n), rng.randrange(1, n)
            if R.pair_stage(n, b, c) is None:
                cases.append((n, b, c))
                got += 1
    lines = fast_pairs(cases, check=True)
    notpass = [l for l in lines if not l.startswith("probable_prime pass")]
    print("primes: fast == literal (inside the binary) on %d qualifying pairs of %d primes; not accepted: %d"
          % (len(cases), len(sub), len(notpass)))
    # (c) reference, one qualifying pair for every prime, compared with the fast result line
    cases = []
    for n in allp:
        while True:
            b, c = rng.randrange(1, n), rng.randrange(1, n)
            if R.pair_stage(n, b, c) is None:
                cases.append((n, b, c))
                break
    lines = fast_pairs(cases)
    refbad = 0
    jhist = {}
    for (n, b, c), line in zip(cases, lines):
        res = R.rqft_pair(n, b, c)
        if res["verdict"] != "probable_prime":
            print("primes: PRIME REJECTED by the reference", n, b, c, res["stage"])
            refbad += 1
        if R.format_result(res) != line:
            raise SystemExit("MISMATCH n=%d b=%d c=%d\n ref : %s\n fast: %s" % (n, b, c, R.format_result(res), line))
        jhist[res["j"]] = jhist.get(res["j"], 0) + 1
    print("primes: reference: %d primes, one qualifying pair each, rejected %d; result lines equal to fast"
          % (len(cases), refbad))
    print("primes: histogram of the accepting index j (-1 means x^s = 1):", dict(sorted(jhist.items())))
    print("primes: seconds %.1f" % (time.time() - t0))
    return bad + refbad + len(notpass)


# ---------------------------------------------------------------------------------------------------------
# subcommand: agree

def qualifying_pair(n, rng, tries=60):
    for _ in range(tries):
        b, c = rng.randrange(1, n), rng.randrange(1, n)
        if R.pair_stage(n, b, c) is None:
            return b, c
    return b, c


def product_6_12_18(rng, bits):
    """(6m+1)(12m+1)(18m+1) with three prime factors, m of about `bits` bits."""
    m = rng.getrandbits(bits) | (1 << (bits - 1))
    while True:
        if all(is_probable_prime(k * m + 1) for k in (6, 12, 18)):
            return (6 * m + 1) * (12 * m + 1) * (18 * m + 1)
        m += 1


def make_cases(count, seed):
    rng = random.Random(seed)
    big = gen_primes(3000, 40, 600, seed + 1)             # primes used as n
    part = gen_primes(4000, 17, 300, seed + 2)            # factors (all above 2^16 > 50000)
    part_small = [p for p in part if p.bit_length() <= 150]
    tiny = [p for p in R.primes_upto(BOUND) if p > 2]
    fam = []                                              # (p, q) with q = j (p-1) - 1
    for p in rng.sample([p for p in part if p.bit_length() <= 120], 60):
        j, q = family_modulus(p, rng.randrange(2), rng)
        fam.append((p, q))
    univ = [product_6_12_18(rng, bits) for bits in (16, 20, 24, 30, 40, 50, 60, 80) for _ in range(2)]
    cases = []
    kinds = {}

    def add(kind, n, b, c):
        cases.append((n, b, c))
        kinds[kind] = kinds.get(kind, 0) + 1

    while len(cases) < count:
        u = rng.random()
        if u < 0.30:                                      # prime
            n = rng.choice(big)
            b, c = qualifying_pair(n, rng) if rng.random() < 0.6 else (rng.randrange(1, n), rng.randrange(1, n))
            add("prime", n, b, c)
        elif u < 0.62:                                    # product of 2..5 primes above 50000
            k = rng.choice([2, 2, 2, 3, 3, 4, 5])
            pool = part if k <= 2 else part_small
            n = 1
            for _ in range(k):
                n *= rng.choice(pool)
            b, c = qualifying_pair(n, rng) if rng.random() < 0.7 else (rng.randrange(1, n), rng.randrange(1, n))
            add("product%d" % k, n, b, c)
        elif u < 0.67:                                    # random odd integer
            n = rng.getrandbits(rng.randrange(40, 601)) | 1 | (1 << 39)
            add("random_odd", n, rng.randrange(1, n), rng.randrange(1, n))
        elif u < 0.70:                                    # one prime factor <= 50000
            n = rng.choice(tiny) * rng.choice(part)
            add("small_factor", n, rng.randrange(1, n), rng.randrange(1, n))
        elif u < 0.74:                                    # prime powers and squares
            p = rng.choice(part_small)
            n = rng.choice([p * p, p ** 3, p ** 4, p * p * rng.choice(part_small), (p * rng.choice(part_small)) ** 2])
            b, c = qualifying_pair(n, rng, tries=20)
            add("power", n, b, c)
        elif u < 0.80:                                    # forced common factor with b, c or b^2 + 4c
            p, q = rng.choice(part_small), rng.choice(part_small)
            if p == q:
                continue
            n = p * q
            which = rng.randrange(4)
            if which == 0:
                b, c = p * rng.randrange(1, q), rng.randrange(1, n)
            elif which == 1:
                b, c = rng.randrange(1, n), p * rng.randrange(1, q)
            elif which == 2:                              # b^2 + 4c = 0 mod p only
                b = rng.randrange(1, n)
                c = crt2((-b * b * pow(4, -1, p)) % p, p, rng.randrange(1, q), q)
            else:                                         # b^2 + 4c = 0 mod n: not a proper divisor
                b = rng.randrange(1, n)
                c = (-b * b * pow(4, -1, n)) % n
            if b == 0 or c == 0:
                continue
            add("forced_gcd%d" % which, n, b, c)
        elif u < 0.84:                                    # numbers of the form (6m+1)(12m+1)(18m+1)
            n = rng.choice(univ)
            b, c = qualifying_pair(n, rng)
            add("form_6_12_18", n, b, c)
        elif u < 0.97:                                    # family n = p q, q = j (p-1) - 1, explicit pairs
            p, q = rng.choice(fam)
            kind = rng.choice(["pass", "pass", "step4", "step5", "random"])
            if kind == "random":
                b, c = qualifying_pair(p * q, rng)
            elif kind == "pass":
                b, c = family_pair(p, q, "pass", rng, u=rng.randrange(0, v2(p - 1) + 1))
            else:
                b, c = family_pair(p, q, kind, rng)
            if b == 0 or c == 0:
                continue
            add("family_" + kind, p * q, b, c)
        else:                                             # edge pairs
            n = rng.choice(big + [p * q for p, q in fam])
            b = rng.choice([1, 2, n - 1, n - 2, (n + 1) // 2])
            c = rng.choice([1, 2, n - 1, n - 2, (n - 1) // 2])
            add("edge", n, b, c)
    return cases, kinds


def cmd_agree(count, seed):
    t0 = time.time()
    cases, kinds = make_cases(count, seed)
    print("agree: %d cases (seed %d); kinds %s" % (len(cases), seed, dict(sorted(kinds.items()))))
    fast = fast_pairs(cases)
    t1 = time.time()
    stages = {}
    composite_pass = 0
    for (n, b, c), line in zip(cases, fast):
        res = R.rqft_pair(n, b, c)
        ref = R.format_result(res)
        if ref != line:
            raise SystemExit("MISMATCH n=%d b=%d c=%d\n ref : %s\n fast: %s" % (n, b, c, ref, line))
        key = res["verdict"] + "/" + res["stage"]
        stages[key] = stages.get(key, 0) + 1
    bits = [n.bit_length() for n, _, _ in cases]
    print("agree: reference == fast on all %d cases (verdict, stage, j, x^((n+1)/2), x^(n+1))" % len(cases))
    print("agree: outcomes %s" % dict(sorted(stages.items())))
    print("agree: bits of n: min %d max %d mean %.0f; seconds fast %.1f reference %.1f"
          % (min(bits), max(bits), sum(bits) / len(bits), t1 - t0, time.time() - t1))


def cmd_bigagree(count, seed):
    """Reference, fast and literal evaluation on n of 2700..4200 bits (at least 43 limbs, so the fast
    program's chain uses its block reduction __gmpn_redc_n, which the smaller tests never reach)."""
    t0 = time.time()
    rng = random.Random(seed)
    cases, kinds = [], {}

    def add(kind, n, b, c):
        cases.append((n, b, c))
        kinds[kind] = kinds.get(kind, 0) + 1

    primes = gen_primes(count // 3, 2700, 4200, seed + 11)
    for n in primes:
        add("prime", n, *qualifying_pair(n, rng))
    for i in range(count // 6):
        k = 2 + i % 2
        fs = gen_primes(k, 2700 // k + 1, 4200 // k, seed + 100 + i)
        n = 1
        for p in fs:
            n *= p
        add("product%d" % k, n, *qualifying_pair(n, rng))
    while len(cases) < count:
        p = gen_primes(1, 1350, 2000, rng.getrandbits(30))[0]
        j, q = family_modulus(p, rng.randrange(2), rng)
        n = p * q
        for kind in ("pass", "step4", "step5"):
            u = rng.randrange(0, v2(p - 1) + 1) if kind == "pass" else 0
            add("family_" + kind, n, *family_case(p, q, kind, rng, u))
    fast = fast_pairs(cases, check=True)                  # aborts on any fast/literal difference
    t1 = time.time()
    stages = {}
    for (n, b, c), line in zip(cases, fast):
        res = R.rqft_pair(n, b, c)
        ref = R.format_result(res)
        if ref != line:
            raise SystemExit("MISMATCH n=%d b=%d c=%d\n ref : %s\n fast: %s" % (n, b, c, ref, line))
        key = res["verdict"] + "/" + res["stage"]
        stages[key] = stages.get(key, 0) + 1
    bits = [n.bit_length() for n, _, _ in cases]
    print("bigagree: %d cases (seed %d); kinds %s" % (len(cases), seed, dict(sorted(kinds.items()))))
    print("bigagree: reference == fast == literal on all cases (verdict, stage, j, x^((n+1)/2), x^(n+1))")
    print("bigagree: outcomes %s" % dict(sorted(stages.items())))
    print("bigagree: bits of n: min %d max %d (limbs %d..%d); seconds binary %.1f reference %.1f"
          % (min(bits), max(bits), (min(bits) + 63) // 64, (max(bits) + 63) // 64, t1 - t0, time.time() - t1))


# ---------------------------------------------------------------------------------------------------------
# subcommand: identities (the formulas of spec section 4: the triple (A_j, B_j, C_j) of the source)

def triple_eval(n, b, c):
    """Steps S3..S5 evaluated with the triples of spec section 4 only:
    A_j = x^j + (b-x)^j, B_j = (x^j - (b-x)^j)/(2x-b), C_j = c^j.  Returns (verdict, stage, j, w, y)."""
    inv2 = (n + 1) // 2
    disc = (b * b + 4 * c) % n

    def dbl(T, j):                                        # j -> 2j
        A, Bv, C = T
        return ((A * A - 2 * (-1) ** (j % 2) * C) % n, (A * Bv) % n, (C * C) % n)

    def inc(T):                                           # j -> j + 1, chain addition with (b, 1, c)
        A, Bv, C = T
        return (((A * b + disc * Bv) * inv2) % n, ((A + b * Bv) * inv2) % n, (C * c) % n)

    def triple(e):                                        # left-to-right binary chain from (A_0, B_0, C_0)
        T, j = (2 % n, 0, 1 % n), 0
        for bit in bin(e)[2:]:
            T, j = dbl(T, j), 2 * j
            if bit == "1":
                T, j = inc(T), j + 1
        return T

    def power_of_x(T):                                    # x^j = B_j x + (A_j - b B_j)/2
        A, Bv, _ = T
        return (Bv, ((A - b * Bv) * inv2) % n)

    class3 = n % 4 == 3
    base = n + 1 if class3 else n - 1
    rp, sp = 0, base
    while sp % 2 == 0:
        sp //= 2
        rp += 1
    t = (sp - 1) // 2
    Tt = triple(t)
    chain = [inc(dbl(Tt, t))]                             # exponent s' = 2t + 1
    for e in range(1, rp):
        chain.append(dbl(chain[-1], sp << (e - 1)))       # exponents 2^e s', e = 1..r'-1
    half = chain[rp - 1]                                  # exponent (n-1)/2 (class 1) or (n+1)/2 (class 3)
    m = (n + 1) // 2
    Tm = half if class3 else inc(half)
    w = power_of_x(Tm)
    y = power_of_x(dbl(Tm, m))
    if w[0] != 0:
        return ("composite", "step3", None, w, y)
    if (w[1] * w[1] + c) % n != 0:
        return ("composite", "step4", None, w, y)
    qt = ((-1) ** (t % 2) * Tt[2]) % n                     # (-c)^t
    if class3:
        A, Bv, _ = chain[0]
        if Bv == 0:
            if (A - 2 * w[1] * qt) % n == 0:
                return ("probable_prime", "pass", -1, w, y)
            if (A + 2 * w[1] * qt) % n == 0:
                return ("probable_prime", "pass", 0, w, y)
        for e in range(0, rp - 1):                        # e = 0..r'-2
            if chain[e][0] == 0:
                return ("probable_prime", "pass", e + 1, w, y)
    else:
        h = (w[1] * qt) % n
        if h == 1:
            return ("probable_prime", "pass", -1, w, y)
        if h == n - 1:
            return ("probable_prime", "pass", 0, w, y)
        for e in range(0, rp - 1):
            val = chain[e][2] if e >= 1 else (-chain[e][2]) % n   # (-c)^(2^e s')
            if val == n - 1:
                return ("probable_prime", "pass", e + 1, w, y)
    return ("composite", "step5", None, w, y)


def cmd_identities(hi, count, seed):
    t0 = time.time()
    rng = random.Random(seed)
    # (1) addition and doubling formulas, x^j from (A_j, B_j), on random data
    checks = 0
    for _ in range(3000):
        n = rng.getrandbits(rng.randrange(8, 200)) | 1
        if n < 5:
            continue
        b, c = rng.randrange(n), rng.randrange(n)
        disc = (b * b + 4 * c) % n
        if gcd(disc, n) != 1:
            continue
        inv2 = (n + 1) // 2
        x, sx = (1, 0), (n - 1, b)                        # x and b - x
        dinv = pow(disc, -1, n)

        def AB(j):
            u, v = R.ring_pow(x, j, n, b, c), R.ring_pow(sx, j, n, b, c)
            a = ((u[0] + v[0]) % n, (u[1] + v[1]) % n)
            dlt = ((u[0] - v[0]) % n, (u[1] - v[1]) % n)
            bb = R.ring_mul(dlt, ((2 * dinv) % n, (-b * dinv) % n), n, b, c)   # divide by 2x - b
            assert a[0] == 0 and bb[0] == 0
            return a[1], bb[1], pow(c, j, n)

        j, k = rng.randrange(0, 5000), rng.randrange(0, 5000)
        Aj, Bj, Cj = AB(j)
        Ak, Bk, Ck = AB(k)
        assert AB(j + k) == (((Aj * Ak + disc * Bj * Bk) * inv2) % n, ((Aj * Bk + Ak * Bj) * inv2) % n, (Cj * Ck) % n)
        assert AB(2 * j) == ((Aj * Aj - 2 * (-1) ** (j % 2) * Cj) % n, (Aj * Bj) % n, (Cj * Cj) % n)
        assert R.ring_pow(x, j, n, b, c) == (Bj, ((Aj - b * Bj) * inv2) % n)
        checks += 1
    print("identities: addition, doubling and x^j formulas of the triple verified on %d random (n, b, c, j, k)" % checks)
    # (2) exponent identities used for step 5
    for n in range(3, 20001, 2):
        r, s = 0, n * n - 1
        while s % 2 == 0:
            s //= 2
            r += 1
        base = n - 1 if n % 4 == 1 else n + 1
        rp, sp = 0, base
        while sp % 2 == 0:
            sp //= 2
            rp += 1
        t = (sp - 1) // 2
        assert r == rp + 1
        if n % 4 == 1:
            assert s == n * t + t + (n - 1) // 2 + 1 == sp * (n + 1) // 2
            assert all((s << (e + 1)) == n * (sp << e) + (sp << e) for e in range(r))
        else:
            assert s == n * t - t + (n + 1) // 2 - 1 == sp * (n - 1) // 2
            assert all((s << (e + 1)) == n * (sp << e) - (sp << e) for e in range(r))
    print("identities: exponent identities for s and 2^(e+1) s verified for all odd n < 20001")
    # (2b) w^(n-1) = -1 mod n has no solution for odd n (so j = r - 1 cannot occur in S5 once S3 has passed)
    for n in range(3, 3001, 2):
        for wv in range(1, n):
            if pow(wv, n - 1, n) == n - 1:
                raise SystemExit("w^(n-1) = -1 mod n has a solution: n=%d w=%d" % (n, wv))
    print("identities: w^(n-1) = -1 mod n has no solution for odd n < 3001 (all w)")
    # (3) the triple evaluation of S3..S5 against the reference: all pairs with symbols (-1, +1), small n
    total = 0
    for n in range(3, hi + 1, 2):
        for b in range(0, n):
            for c in range(1, n):
                if R.symbol(b * b + 4 * c, n) != -1 or R.symbol(-c, n) != 1:
                    continue
                if R.ring_steps(n, b, c) != triple_eval(n, b, c):
                    raise SystemExit("MISMATCH triple evaluation n=%d b=%d c=%d: %s / %s"
                                     % (n, b, c, R.ring_steps(n, b, c), triple_eval(n, b, c)))
                total += 1
    print("identities: triple evaluation == reference on all %d pairs with symbols (-1,+1), 0 <= b < n, odd n <= %d"
          % (total, hi))
    # (3b) pair search with two symbols only (spec 5.9): (D/n) and (-c b^2 / n) decide unless one is 0
    def pair_stage_two_symbols(n, b, c):
        disc = b * b + 4 * c
        s1 = R.symbol(disc, n)
        s2 = R.symbol((-c * b * b) % n, n)
        if s1 != 0 and s2 != 0:
            return None if (s1 == -1 and s2 == 1) else "symbols"
        for value in (disc, b, c):                        # a symbol is 0: decide with the gcds
            d = gcd(value, n)
            if 1 < d < n:
                return "gcd"
        return "symbols"

    total2 = 0
    for n in range(3, min(hi, 121) + 1, 2):
        for b in range(1, n):
            for c in range(1, n):
                if pair_stage_two_symbols(n, b, c) != R.pair_stage(n, b, c):
                    raise SystemExit("MISMATCH two-symbol pair search n=%d b=%d c=%d" % (n, b, c))
                total2 += 1
    # (4) the same on random larger inputs (primes, products, the family with explicit pairs)
    cases, kinds = make_cases(count, seed)
    for n, b, c in cases:
        if pair_stage_two_symbols(n, b, c) != R.pair_stage(n, b, c):
            raise SystemExit("MISMATCH two-symbol pair search n=%d b=%d c=%d" % (n, b, c))
    print("identities: pair search with the two symbols (D/n), (-c b^2/n) == steps P2, P3 on %d small pairs "
          "and %d random cases" % (total2, len(cases)))
    done = 0
    stages = {}
    for n, b, c in cases:
        if R.prescreen_stage(n) is not None or R.pair_stage(n, b, c) is not None:
            continue
        ref = R.ring_steps(n, b, c)
        if ref != triple_eval(n, b, c):
            raise SystemExit("MISMATCH triple evaluation n=%d b=%d c=%d" % (n, b, c))
        stages[ref[1]] = stages.get(ref[1], 0) + 1
        done += 1
    print("identities: triple evaluation == reference on %d qualifying random cases; stages %s; seconds %.1f"
          % (done, dict(sorted(stages.items())), time.time() - t0))


# ---------------------------------------------------------------------------------------------------------
# exact counts for squarefree n from local tables (Chinese remainder theorem), spec section 7.6

def local_table(p, n):
    """Pairs (b, c) modulo the prime p | n with c != 0 and D != 0 mod p that pass S3 and S4 modulo (p, f),
    classified by (type, (D/p), (-c/p), b != 0 mod p); type = -1 if x^s = 1 mod (p, f), j if
    x^(2^j s) = -1 mod (p, f) with 0 <= j <= r - 2 (pairs with no type are dropped).
    Also returns the counts of all pairs with c, D != 0 by ((D/p), (-c/p), b != 0)."""
    m = (n + 1) // 2
    r, s = 0, n * n - 1
    while s % 2 == 0:
        s //= 2
        r += 1
    order = p * p - 1                                     # x^(p^2-1) = 1 in F_p[x]/(f) when c D != 0
    m, s = m % order, s % order
    table, symbols = {}, {}
    for b in range(p):
        for c in range(1, p):
            disc = (b * b + 4 * c) % p
            if disc == 0:
                continue
            e1, e2 = R.symbol(disc, p), R.symbol(-c, p)
            key0 = (e1, e2, b != 0)
            symbols[key0] = symbols.get(key0, 0) + 1
            w = R.ring_pow((1, 0), m, p, b, c)
            if w[0] != 0 or (w[1] * w[1] + c) % p != 0:
                continue
            u = R.ring_pow((1, 0), s, p, b, c)
            tau = None
            if u == (0, 1):
                tau = -1
            else:
                for j in range(0, r - 1):
                    if u == (0, p - 1):
                        tau = j
                        break
                    if u == (0, 1):
                        break
                    u = R.ring_mul(u, u, p, b, c)
            if tau is None:
                continue
            key = (tau, e1, e2, b != 0)
            table[key] = table.get(key, 0) + 1
    return table, symbols


def exact_counts(primes):
    """For squarefree n = product of the given distinct odd primes: (passing pairs modulo n with symbols
    (-1,+1); passing pairs of the algorithm, i.e. 1 <= b, c < n and gcd(b, n) = 1; M_alg(n); the passing
    pairs modulo n whose symbols (D/p) are all -1)."""
    n = 1
    for p in primes:
        n *= p
    tables = [local_table(p, n) for p in primes]
    taus = set(key[0] for t, _ in tables for key in t)

    def combine(dicts):
        # dicts: per prime, {(e1, e2): count}; number of global pairs with prod e1 = -1 and prod e2 = +1
        state = {(1, 1): 1}
        for d in dicts:
            new = {}
            for (a1, a2), cnt in state.items():
                for (e1, e2), c2 in d.items():
                    key = (a1 * e1, a2 * e2)
                    new[key] = new.get(key, 0) + cnt * c2
            state = new
        return state.get((-1, 1), 0)

    pass_all = pass_alg = pass_inert = 0
    for tau in taus:
        d_all, d_alg, d_inert = [], [], []
        for t, _ in tables:
            a, g, i = {}, {}, {}
            for (tt, e1, e2, bunit), cnt in t.items():
                if tt != tau:
                    continue
                a[(e1, e2)] = a.get((e1, e2), 0) + cnt
                if bunit:
                    g[(e1, e2)] = g.get((e1, e2), 0) + cnt
                if e1 == -1:
                    i[(e1, e2)] = i.get((e1, e2), 0) + cnt
            d_all.append(a)
            d_alg.append(g)
            d_inert.append(i)
        pass_all += combine(d_all)
        pass_alg += combine(d_alg)
        pass_inert += combine(d_inert)
    good_bunit = combine([{(e1, e2): sum(c for (f1, f2, bu), c in sy.items() if bu and (f1, f2) == (e1, e2))
                           for e1 in (1, -1) for e2 in (1, -1)} for _, sy in tables])
    units = 1
    phi = 1
    for p in primes:
        units *= (p - 1) * (p - 2)                        # b, c, D all nonzero mod p
        phi *= p - 1
    skip = (units - good_bunit) + phi                     # second term: n | D with b, c units
    m_alg = (n - 1) ** 2 - skip
    return pass_all, pass_alg, m_alg, pass_inert


# ---------------------------------------------------------------------------------------------------------
# subcommand: search (exact acceptance counts by counting exponents in cyclic groups; spec section 7.6)
#
# A third, independent way to count passing pairs for squarefree n, fast enough to scan many n.
# For a prime p | n write the image of x modulo p as a power of a generator:
#   (D/p) = -1: x = g^i in F_{p^2}^*, i mod p^2-1, (p+1) not dividing i; the pair (b, c) is {i, p i}.
#   (D/p) = +1: x = (h^i1, h^i2) in F_p^* x F_p^*, i1 != i2 mod p-1; the pair is the set {i1, i2}.
# Every condition of S3, S4, S5 and both symbols become congruences on the exponents.

def _levels(np, t, N, r):
    """Type of each exponent product t = i s mod N: -1 if t = 0, j if t 2^j = N/2 (0 <= j <= r-2), else -2."""
    tau = np.full(t.shape, -2, dtype=np.int64)
    tau[t == 0] = -1
    cur = t.copy()
    for j in range(0, r - 1):
        tau[(cur == N // 2) & (tau == -2)] = j
        cur = (cur * 2) % N
        if not cur.any():
            break
    return tau


def local_counts_fast(p, n, r, s):
    """{(tau, e1, e2, b_unit): number of pairs (b, c) mod p passing S3 and S4 modulo (p, f)}."""
    import numpy as np
    m = (n + 1) // 2
    out = {}
    # inert
    N = p * p - 1
    i = np.arange(N, dtype=np.int64)
    ok = (i % (p + 1) != 0) & ((i * (m % (p + 1))) % (p + 1) == 0) & ((i * ((n - p) % N)) % N == 0)
    idx = i[ok]
    tau = _levels(np, (idx * (s % N)) % N, N, r)
    e2 = np.where(idx % 2 == 0, 1, -1)
    bunit = (idx % (p + 1)) != (p + 1) // 2
    for tv in set(tau.tolist()):
        if tv == -2:
            continue
        for ev in (1, -1):
            for bu in (True, False):
                cnt = int(np.count_nonzero((tau == tv) & (e2 == ev) & (bunit == bu)))
                if cnt:
                    assert cnt % 2 == 0
                    out[(tv, -1, ev, bu)] = cnt // 2
    # split
    N = p - 1
    i1 = np.arange(N, dtype=np.int64)
    i2 = (i1 * (n % N)) % N
    ok = (i1 != i2) & ((i2 * (n % N)) % N == i1) & (((i1 - i2) * (m % N)) % N == 0)
    a, bb = i1[ok], i2[ok]
    t1 = _levels(np, (a * (s % N)) % N, N, r)
    t2 = _levels(np, (bb * (s % N)) % N, N, r)
    bunit = bb != (a + N // 2) % N
    good = (t1 == t2) & (t1 != -2)
    for tv in set(t1[good].tolist()):
        for bu in (True, False):
            cnt = int(np.count_nonzero(good & (t1 == tv) & (bunit == bu)))
            if cnt:
                assert cnt % 2 == 0
                out[(tv, 1, 1, bu)] = cnt // 2
    return out


def exact_counts_fast(primes):
    """Same four numbers as exact_counts, from exponent counting."""
    n = 1
    for p in primes:
        n *= p
    r, s = 0, n * n - 1
    while s % 2 == 0:
        s //= 2
        r += 1
    tables = [local_counts_fast(p, n, r, s) for p in primes]
    taus = set(key[0] for t in tables for key in t)

    def combine(dicts):
        state = {(1, 1): 1}
        for d in dicts:
            new = {}
            for (a1, a2), cnt in state.items():
                for (e1, e2), c2 in d.items():
                    key = (a1 * e1, a2 * e2)
                    new[key] = new.get(key, 0) + cnt * c2
            state = new
        return state.get((-1, 1), 0)

    pass_all = pass_alg = pass_inert = 0
    for tau in taus:
        d_all, d_alg, d_inert = [], [], []
        for t in tables:
            a, g, i = {}, {}, {}
            for (tt, e1, e2, bunit), cnt in t.items():
                if tt != tau:
                    continue
                a[(e1, e2)] = a.get((e1, e2), 0) + cnt
                if bunit:
                    g[(e1, e2)] = g.get((e1, e2), 0) + cnt
                if e1 == -1:
                    i[(e1, e2)] = i.get((e1, e2), 0) + cnt
            d_all.append(a)
            d_alg.append(g)
            d_inert.append(i)
        pass_all += combine(d_all)
        pass_alg += combine(d_alg)
        pass_inert += combine(d_inert)
    # pairs with b != 0 by symbols, closed form: all pairs minus the pairs (0, c)
    sym = []
    for p in primes:
        e = R.symbol(-1, p)
        d = {(1, 1): (p - 1) * (p - 3) // 4, (-1, -1): (p * p - 1) // 4,
             (1, -1): (p - 1) ** 2 // 4, (-1, 1): (p - 1) ** 2 // 4}
        d[(1, e)] -= (p - 1) // 2
        d[(-1, -e)] -= (p - 1) // 2
        sym.append(d)
    good_bunit = combine(sym)
    units = phi = 1
    for p in primes:
        units *= (p - 1) * (p - 2)
        phi *= p - 1
    m_alg = (n - 1) ** 2 - (units - good_bunit) - phi
    return pass_all, pass_alg, m_alg, pass_inert


def cmd_search(seed):
    from itertools import combinations
    t0 = time.time()
    rng = random.Random(seed)
    odd = [p for p in R.primes_upto(400) if p > 2]
    # validation of the exponent counting against the ring-based local tables
    checked = 0
    for k in (2, 3, 4, 5):
        for _ in range(12):
            ps = tuple(sorted(rng.sample([p for p in odd if p < 80], k)))
            if exact_counts(ps) != exact_counts_fast(ps):
                raise SystemExit("MISMATCH exact_counts / exact_counts_fast for %s" % (ps,))
            checked += 1
    print("search: exponent counting == ring-based local tables on %d random products of 2..5 primes below 80" % checked)

    def scan(pool, k, label):
        best_alg, best_inert, best_all = [], [], []
        count = 0
        for ps in combinations(pool, k):
            pass_all, pass_alg, m_alg, pass_inert = exact_counts_fast(ps)
            n = 1
            for p in ps:
                n *= p
            best_alg.append((Fraction(pass_alg, m_alg), ps))
            best_inert.append((Fraction(4 * pass_inert, n * n), ps))
            best_all.append((Fraction(4 * pass_all, n * n), ps))
            count += 1
            if count % 2000 == 0:
                for lst in (best_alg, best_inert, best_all):
                    lst.sort(reverse=True)
                    del lst[5:]
        for lst in (best_alg, best_inert, best_all):
            lst.sort(reverse=True)
            del lst[5:]
        lead = 2.0 ** -(3 * k - 2) + 2.0 ** -(4 * k - 3) if k % 2 == 1 else None
        print("search: %s: %d numbers" % (label, count))
        print("        largest acceptance probability of the algorithm, pass_alg / M_alg:")
        for val, ps in best_alg[:3]:
            print("           %.4e   n = %s" % (float(val), " * ".join(str(p) for p in ps)))
        if lead is not None:
            print("        largest all-inert part, 4 (passing pairs with all (D/p) = -1) / n^2; the bound of "
                  "Lemma 2.12 for it is 2^-(3k-2) + 2^-(4k-3) = %.4e for every such n, whatever the primes:" % lead)
            for val, ps in best_inert[:3]:
                print("           %.4e   n = %s   (%.3f of the bound)" % (float(val), " * ".join(str(p) for p in ps),
                                                                         float(val) / lead))
                if float(val) >= lead:
                    print("search: VIOLATION of the Lemma 2.12 bound")
        print("        largest 4 (passing pairs modulo n) / n^2:")
        for val, ps in best_all[:3]:
            print("           %.4e   n = %s" % (float(val), " * ".join(str(p) for p in ps)))
        sys.stdout.flush()

    odd = [p for p in R.primes_upto(600) if p > 2]
    scan([p for p in odd if p < 600], 2, "all products of 2 odd primes below 600")
    scan([p for p in odd if p < 300], 3, "all products of 3 odd primes below 300")
    scan([p for p in odd if p < 110], 5, "all products of 5 odd primes below 110")
    scan([p for p in odd if p < 60], 7, "all products of 7 odd primes below 60")
    print("search: seconds %.1f" % (time.time() - t0))


# ---------------------------------------------------------------------------------------------------------
# subcommand: lemmas (exact counts for small composites against the counting bounds of the source)

def cmd_lemmas(hi):
    t0 = time.time()
    out, _ = run_fast(["exhaust", "3", str(hi), "--allpairs", "--list"], "")
    counts = {}
    liars = {}
    for line in out.split("\n"):
        f = line.split()
        if not f:
            continue
        if f[0] == "L":
            liars.setdefault(int(f[1]), []).append((int(f[2]), int(f[3]), int(f[4])))
        else:
            counts[int(f[0])] = [int(x) for x in f[1:]]
    out2, _ = run_fast(["exhaust", "3", str(hi)], "")
    alg = {}
    for line in out2.split("\n"):
        f = line.split()
        if f:
            alg[int(f[0])] = [int(x) for x in f[1:]]     # gcd skip step3 step4 step5 pass
    checked = {"prime_all_pass": 0, "M_alg": 0, "L2.3": 0, "L2.7": 0, "L2.9": 0, "L2.11": 0, "L2.12": 0}
    worst = []
    viol = 0
    for n in range(3, hi + 1, 2):
        good, s3, s4, s5, npass = counts[n]
        f = factor_small(n)
        primes = sorted(f)
        k = len(primes)
        squarefree = all(e == 1 for e in f.values())
        if k == 1 and f[primes[0]] == 1:                  # n prime: every pair with the right symbols passes
            if npass != good or good != (n - 1) ** 2 // 4:
                print("lemmas: VIOLATION prime", n, counts[n])
                viol += 1
            checked["prime_all_pass"] += 1
            continue
        root = isqrt(n)
        if root * root == n:
            continue                                      # squares are removed by S2
        # the algorithm's own sample space: pairs 1 <= b, c < n that stop the search
        g, skip, a3, a4, a5, apass = alg[n]
        m_alg = g + a3 + a4 + a5 + apass
        if 4 * m_alg <= n * n:
            print("lemmas: VIOLATION M_alg <= n^2/4", n, m_alg)
            viol += 1
        checked["M_alg"] += 1
        phi = 1
        for p, e in f.items():
            phi *= (p - 1) * p ** (e - 1)
        if squarefree:
            if 4 * good != phi * phi:                     # Prop. 2.3 with equality
                print("lemmas: VIOLATION count of good pairs", n, good, phi)
                viol += 1
            checked["L2.3"] += 1
        worst.append((npass * 4 / (n * n), apass / m_alg, n, npass, apass, m_alg))
        L = liars.get(n, [])
        assert len(L) == npass
        if not squarefree:                                # Lemma 2.7: at most (p^(k+1) - p^k) (n/p^k)^2 pairs
            for p, e in f.items():
                if e >= 2 and npass > (p ** (e + 1) - p ** e) * (n // p ** e) ** 2:
                    print("lemmas: VIOLATION L2.7", n, p, npass)
                    viol += 1
            checked["L2.7"] += 1
            continue
        ex_all, ex_alg, ex_m, ex_inert = exact_counts(primes)
        if (ex_all, ex_alg, ex_m) != (npass, apass, m_alg):
            print("lemmas: VIOLATION exact_counts differs from enumeration", n, (ex_all, ex_alg, ex_m), (npass, apass, m_alg))
            viol += 1
        checked["local_tables"] = checked.get("local_tables", 0) + 1
        # classify passing pairs by the pattern of ((b^2+4c)/p)
        by_pattern = {}
        for b, c, j in L:
            pat = tuple(R.symbol(b * b + 4 * c, p) for p in primes)
            by_pattern.setdefault(pat, 0)
            by_pattern[pat] += 1
        r, s = 0, n * n - 1
        while s % 2 == 0:
            s //= 2
            r += 1
        for pat, cnt in by_pattern.items():
            split = [p for p, e in zip(primes, pat) if e == 1]
            inert = [p for p, e in zip(primes, pat) if e == -1]
            assert len(split) + len(inert) == k and len(inert) % 2 == 1
            if split:                                     # Lemmas 2.8 and 2.9, per pattern
                bound = 1
                for p in split:
                    bound *= (p - 1) // 2
                for p in inert:
                    bound *= p * (p - 1) // 2
                if cnt > bound:
                    print("lemmas: VIOLATION L2.9", n, pat, cnt, bound)
                    viol += 1
                checked["L2.9"] += 1
            else:                                         # all inert: Lemma 2.12 (and 2.11 for k = 3)
                G = 1
                for p in primes:
                    G *= gcd(p * p - 1, s)
                J = min(v2(p * p - 1) for p in primes) - 1
                bound = (G * ((2 ** k - 1) + (2 ** (J * k) - 1))) // ((2 ** k - 1) * 2 ** k)
                if cnt > bound:
                    print("lemmas: VIOLATION L2.12", n, cnt, bound)
                    viol += 1
                checked["L2.12"] += 1
                if k == 3:
                    kk = 1
                    for p in primes:
                        kk *= gcd(n - p, p * p - 1)
                    if cnt > kk // 8:
                        print("lemmas: VIOLATION L2.11", n, cnt, kk // 8)
                        viol += 1
                    checked["L2.11"] += 1
    print("lemmas: odd n in [3, %d]; checks performed %s; violations %d" % (hi, checked, viol))
    # how lossy are the two bounds that depend on B alone?  A = pass_alg / M_alg, p = smallest prime factor
    stats = {"not squarefree": [], "two primes": []}
    for ratio, aratio, n, npass, apass, m_alg in worst:
        f = factor_small(n)
        pmin = min(f)
        if any(e > 1 for e in f.values()):
            stats["not squarefree"].append((aratio * pmin * pmin, aratio * pmin, n))
        elif len(f) == 2:
            stats["two primes"].append((aratio * pmin * pmin, aratio * pmin, n))
    for name, rows in stats.items():
        rows.sort(reverse=True)
        print("lemmas: %s: %d numbers; largest A p^2 = %.4f (n = %d), largest A p = %.4f (n = %d)"
              % (name, len(rows), rows[0][0], rows[0][2], max(r[1] for r in rows), max(rows, key=lambda r: r[1])[2]))
    worst.sort(reverse=True)
    print("lemmas: largest ratios (passing pairs)/(n^2/4) among non-square composites "
          "(n, passing pairs mod n, passing pairs of the algorithm, M_alg, ratio, algorithm's ratio):")
    for ratio, aratio, n, npass, apass, m_alg in worst[:12]:
        print("   n=%d = %s  pass=%d  alg_pass=%d  M_alg=%d  ratio=%.5f  alg_ratio=%.5f"
              % (n, "*".join("%d^%d" % (p, e) if e > 1 else str(p) for p, e in sorted(factor_small(n).items())),
                 npass, apass, m_alg, ratio, aratio))
    print("lemmas: seconds %.1f" % (time.time() - t0))


# ---------------------------------------------------------------------------------------------------------
# subcommand: mc

def primes_above(start, count, cond=lambda p: True):
    out = []
    p = start | 1
    while len(out) < count:
        if is_probable_prime(p) and cond(p):
            out.append(p)
        p += 2
    return out


def lemma212_bound(primes):
    """The count bound of Lemma 2.12 for the all-inert pattern, divided by n^2/4."""
    n = 1
    for p in primes:
        n *= p
    k = len(primes)
    s = n * n - 1
    while s % 2 == 0:
        s //= 2
    G = 1
    for p in primes:
        G *= gcd(p * p - 1, s)
    J = min(v2(p * p - 1) for p in primes) - 1
    return float(Fraction(4 * G * ((2 ** k - 1) + (2 ** (J * k) - 1)), (2 ** k - 1) * 2 ** k * n * n))


def cmd_mc(scale, seed):
    t0 = time.time()
    rng = random.Random(seed)
    base = primes_above(50001, 400)                        # the 400 primes just above 50000
    mid = gen_primes(400, 40, 64, seed + 5)
    large = gen_primes(200, 100, 256, seed + 6)
    shapes = []                                            # (label, list of prime factors with multiplicity, trials)

    def add(label, factors, trials):
        shapes.append((label, sorted(factors), trials))

    T = int(1000000 * scale)
    # random products of two and three primes
    for i in range(6):
        add("2 primes just above 50000", rng.sample(base, 2), T)
    for i in range(6):
        add("3 primes just above 50000", rng.sample(base, 3), T)
    for i in range(3):
        add("2 primes of 40..64 bits", rng.sample(mid, 2), T // 2)
        add("3 primes of 40..64 bits", rng.sample(mid, 3), T // 2)
    for i in range(2):
        add("2 primes of 100..256 bits", rng.sample(large, 2), T // 10)
        add("3 primes of 100..256 bits", rng.sample(large, 3), T // 10)
    # shapes singled out by the proof
    # Lemma 2.7: p^2 | n, with (p-1) | (n-1)
    p = base[0]
    add("L2.7: p^3", [p, p, p], T)
    for p in base[:40]:
        q = 2 * p - 1
        if is_probable_prime(q):
            add("L2.7: p^2 q, q = 2p-1", [p, p, q], T)
            break
    # Lemmas 2.8/2.9, k = 2
    for p in base[:400]:
        if is_probable_prime(p + 2):
            add("L2.9: twin primes p (p+2)", [p, p + 2], T)
            break
    for p in base[:400]:
        if is_probable_prime(2 * p - 1):
            add("L2.9: p (2p-1)", [p, 2 * p - 1], T)
            break
    for p in base[:400]:
        if is_probable_prime(2 * p + 1):
            add("L2.9: p (2p+1), (p+1) | (q+1)", [p, 2 * p + 1], T)
            break
    for p in base[:400]:
        q = 2 * (p - 1) - 1
        if is_probable_prime(q):
            add("L2.9: p q, q = 2(p-1)-1, (p-1) | (q+1)", [p, q], 4 * T)
            break
    for p in base[:400]:
        q = (p * p + 1) // 2
        if is_probable_prime(q):
            add("L2.9: p q, q = (p^2+1)/2, (q-1) | (p^2-1)", [p, q], T)
            break
    for q in base[:400]:
        j = 2
        while not is_probable_prime(j * (q * q - 1) + 1):
            j += 2
        add("L2.9: p q, p = %d (q^2-1) + 1" % j, [q, j * (q * q - 1) + 1], T)
        break
    # Lemma 2.11, k = 3
    m = 50000 // 6 + 1
    found = 0
    while found < 2:
        if all(is_probable_prime(kk * m + 1) for kk in (6, 12, 18)):
            add("L2.11: (6m+1)(12m+1)(18m+1)", [6 * m + 1, 12 * m + 1, 18 * m + 1], T)
            found += 1
        m += 1
    best = None
    for _ in range(200000):                                # three primes with large prod gcd(n - p, p^2 - 1)
        tri = rng.sample(base, 3)
        n = tri[0] * tri[1] * tri[2]
        val = 1
        for p in tri:
            val *= gcd(n - p, p * p - 1)
        val = float(Fraction(val, n * n))
        if best is None or val > best[0]:
            best = (val, tri)
    add("L2.11: 3 primes, largest prod gcd(n-p,p^2-1)/n^2 of 200000 random triples (%.2e)" % best[0], best[1], T)
    # Lemma 2.12, k = 5: primes = +-3 mod 8, and large G
    pm3 = [p for p in base if p % 8 in (3, 5)]
    for i in range(4):
        add("L2.12: 5 primes = +-3 mod 8 just above 50000", rng.sample(pm3, 5), T)
    best = None
    wide = primes_above(50001, 3000, lambda p: p % 8 in (3, 5))
    for _ in range(300000):
        quint = rng.sample(wide, 5)
        val = lemma212_bound(quint)
        if best is None or val > best[0]:
            best = (val, quint)
    add("L2.12: 5 primes = +-3 mod 8, largest Lemma-2.12 count bound of 300000 random 5-sets", best[1], 2 * T)
    for i in range(2):
        add("L2.12: 7 primes = +-3 mod 8 just above 50000", rng.sample(pm3, 7), T // 2)
    text = ""
    for label, factors, trials in shapes:
        n = 1
        for p in factors:
            n *= p
        text += "%d %d %d\n" % (n, trials, rng.getrandbits(62) + 1)
    print("mc: %d composites, all prime factors > 50000; generation seconds %.1f" % (len(shapes), time.time() - t0))
    sys.stdout.flush()
    out, err = run_fast(["mc"], text)
    tot = [0] * 8
    print("mc: columns: pairs drawn | proper gcd | not qualifying | qualifying | fail S3 | fail S4 | fail S5 | ACCEPTED")
    for (label, factors, trials), line in zip(shapes, out.strip().split("\n")):
        f = line.split()
        vals = [int(x) for x in f[1:]]
        for i, v in enumerate(vals):
            tot[i] += v
        extra = ""
        if len(set(factors)) == len(factors) and len(factors) % 2 == 1 and len(factors) >= 3:
            extra = "  [Lemma 2.12 bound for this n, all-inert part: %.3e]" % lemma212_bound(factors)
        print("mc: %s\n      n = %s (%d bits)%s\n      %s" % (label, " * ".join(str(p) for p in factors),
                                                          int(f[0]).bit_length(), extra,
                                                          " | ".join(str(v) for v in vals)))
    print("mc: TOTAL  " + " | ".join(str(v) for v in tot))
    qual, acc = tot[3], tot[7]
    print("mc: qualifying pairs %d, accepted %d; 1/7710 of the qualifying pairs would be %.1f"
          % (qual, acc, qual / 7710.0))
    if err.strip():
        print("mc: accepted pairs reported by the binary:\n" + err.strip())
    print("mc: seconds %.1f" % (time.time() - t0))


def cmd_mccheck(trials, seed):
    """Validation of the Monte Carlo mode: for small composites with comparatively large acceptance
    probability, the exact probability (all pairs 1 <= b, c < n enumerated by the binary) against the rate
    sampled by the binary's mc mode (S1, S2 omitted: these n have small factors)."""
    t0 = time.time()
    rng = random.Random(seed)
    ns = [35, 65, 119, 143, 341, 377, 559, 671, 2465, 2911]
    exact = {}
    for n in ns:
        out, _ = run_fast(["exhaust", str(n), str(n)], "")
        g, skip, s3, s4, s5, npass = (int(v) for v in out.split()[1:])
        exact[n] = (npass, g + s3 + s4 + s5 + npass)
    text = "".join("%d %d %d\n" % (n, trials, rng.getrandbits(62) + 1) for n in ns)
    out, _ = run_fast(["mc", "--core"], text)
    print("mccheck: exact acceptance probability A = pass_alg / M_alg (all pairs enumerated) against the sampled rate")
    worst = 0.0
    for n, line in zip(ns, out.strip().split("\n")):
        f = [int(v) for v in line.split()[1:]]
        ended = f[1] + f[3]
        acc = f[7]
        npass, m_alg = exact[n]
        a = npass / m_alg
        expect = a * ended
        sd = max(expect * (1 - a), 1e-300) ** 0.5
        dev = (acc - expect) / sd
        worst = max(worst, abs(dev))
        print("mccheck: n = %5d = %-10s A = %4d / %8d = %.4e; sampled %d accepted of %d ending pairs = %.4e; "
              "expected %.1f; deviation %+.2f sd" % (n, "*".join(str(p) for p in sorted(factor_small(n))), npass, m_alg,
                                                     a, acc, ended, acc / ended, expect, dev))
    print("mccheck: largest deviation %.2f sd; seconds %.1f" % (worst, time.time() - t0))


# ---------------------------------------------------------------------------------------------------------
# subcommand: scaled (the worst-case shape of the source's proof with small primes; S1, S2 omitted)

def lemma212_count(primes):
    """Count bound of Lemma 2.12 for the pattern 'all symbols (D/p) = -1' (an integer; k odd)."""
    n = 1
    for p in primes:
        n *= p
    k = len(primes)
    s = n * n - 1
    while s % 2 == 0:
        s //= 2
    G = 1
    for p in primes:
        G *= gcd(p * p - 1, s)
    J = min(v2(p * p - 1) for p in primes) - 1
    return (G * ((2 ** k - 1) + (2 ** (J * k) - 1))) // ((2 ** k - 1) * 2 ** k)


def cmd_scaled(trials, seed):
    from itertools import combinations
    t0 = time.time()
    rng = random.Random(seed)
    odd = [p for p in R.primes_upto(200) if p > 2]
    pm3 = [p for p in odd if p % 8 in (3, 5)]
    sets = [("smallest five odd primes", (3, 5, 7, 11, 13)),
            ("smallest five primes = +-3 mod 8", (3, 5, 11, 13, 19))]

    def top(pool, k, count, label):
        ranked = sorted(((lemma212_bound(c), c) for c in combinations(pool, k)), reverse=True)[:count]
        for val, c in ranked:
            sets.append((label, c))

    top(pm3, 5, 5, "five primes = +-3 mod 8 below 200, largest Lemma 2.12 bound")
    top([p for p in odd if p < 100], 5, 3, "five odd primes below 100, largest Lemma 2.12 bound")
    top(odd, 3, 4, "three odd primes below 200, largest Lemma 2.12 bound")
    top(pm3[:16], 7, 2, "seven primes = +-3 mod 8 below 110, largest Lemma 2.12 bound")
    print("scaled: composites with small prime factors, steps S1 and S2 omitted (outside the hypotheses of the")
    print("scaled: theorem; shown to compare exact acceptance counts with the count bound of Lemma 2.12)")
    text = ""
    rows = []
    for label, primes in sets:
        n = 1
        for q in primes:
            n *= q
        pass_all, pass_alg, m_alg, pass_inert = exact_counts(primes)
        bound = lemma212_count(primes)
        if pass_inert > bound:
            print("scaled: VIOLATION of the Lemma 2.12 count bound", primes, pass_inert, bound)
        rows.append((label, primes, n, pass_all, pass_alg, m_alg, pass_inert, bound))
        text += "%d %d %d\n" % (n, trials, rng.getrandbits(62) + 1)
    out, err = run_fast(["mc", "--core"], text)
    for (label, primes, n, pass_all, pass_alg, m_alg, pass_inert, bound), line in zip(rows, out.strip().split("\n")):
        f = [int(v) for v in line.split()[1:]]
        ended = f[1] + f[3]                                # proper gcd + qualifying
        expect = pass_alg / m_alg * ended
        sd = max(expect, 1.0) ** 0.5
        print("scaled: %s\n        n = %s = %d" % (label, " * ".join(str(q) for q in primes), n))
        print("        exact: passing pairs mod n %d (of them all-inert %d, Lemma 2.12 count bound %d); "
              "4 pass / n^2 = %.3e" % (pass_all, pass_inert, bound, 4.0 * pass_all / (n * n)))
        print("        exact: algorithm: pass_alg %d, M_alg %d, acceptance probability %.4e  (1/7710 = %.4e)"
              % (pass_alg, m_alg, pass_alg / m_alg, 1 / 7710.0))
        print("        sampled with the fast program: %d pairs ending the search, %d accepted; expected %.1f "
              "+- %.1f; deviation %.2f sd" % (ended, f[7], expect, sd, (f[7] - expect) / sd))
    # all products of two distinct odd primes below 102: how far below the proven 2/B is the exact rate?
    small = [q for q in R.primes_upto(101) if q > 2]
    worst = []
    for i, p1 in enumerate(small):
        for p2 in small[i + 1:]:
            pass_all, pass_alg, m_alg, _ = exact_counts((p1, p2))
            worst.append((pass_alg / m_alg * p1 * p1, pass_alg / m_alg * p1, p1, p2, pass_alg, m_alg))
    worst.sort(reverse=True)
    print("scaled: %d products p q of two odd primes p < q < 102: exact acceptance probability A of the algorithm;"
          % len(worst))
    print("scaled: largest A p^2 (the proven bound of the source for this shape is A < 2/B, i.e. A p < 2):")
    for a2, a1, p1, p2, pa, ma in worst[:6]:
        print("        n = %d * %d: pass_alg %d, M_alg %d, A = %.3e, A p = %.4f, A p^2 = %.4f"
              % (p1, p2, pa, ma, pa / ma, a1, a2))
    print("scaled: seconds %.1f" % (time.time() - t0))


# ---------------------------------------------------------------------------------------------------------
# subcommand: vectors

def cmd_vectors(path, seed):
    t0 = time.time()
    rng = random.Random(seed)
    vec = []                                               # (kind, n, b, c)

    def add(kind, n, b, c):
        vec.append((kind, n, b, c))

    def prime_of_bits(t):
        return gen_primes(1, t, t, rng.getrandbits(30))[0]

    def with_bits(bits, make):
        """Call make() until the number it returns (first component) has exactly `bits` bits."""
        while True:
            out = make()
            if out[0].bit_length() == bits:
                return out

    sizes = [64, 65, 80, 96, 127, 128, 129, 160, 192, 256, 320, 384, 512, 640, 768, 1024, 1280, 1536, 2048]
    prime_pool = {}
    for bits in sizes:
        got = {}
        tries = 0
        while len(got) < 4:                               # one prime for each odd class mod 8
            for p in gen_primes(8, bits, bits, seed * 1000 + bits * 10 + tries):
                got.setdefault(p % 8, p)
            tries += 1
        prime_pool[bits] = [got[k] for k in (1, 3, 5, 7)]
    # primes: one qualifying pair each; every other prime also a non-qualifying pair
    for bits in sizes:
        for i, n in enumerate(prime_pool[bits]):
            b, c = qualifying_pair(n, rng)
            add("prime", n, b, c)
            if i % 2 == 0:
                while True:
                    b, c = rng.randrange(1, n), rng.randrange(1, n)
                    if R.pair_stage(n, b, c) == "symbols":
                        break
                add("prime, pair does not qualify", n, b, c)
    # special primes: 2^e - 1, k 2^e +- 1
    for e in (89, 107, 127, 521, 607, 1279):
        n = (1 << e) - 1
        for _ in range(2):
            b, c = qualifying_pair(n, rng)
            add("prime 2^%d-1" % e, n, b, c)
    for e in (62, 100, 200, 400, 800, 1600):
        for sign in (1, -1):
            k = 3
            while not is_probable_prime(k * (1 << e) + sign):
                k += 2
            n = k * (1 << e) + sign
            for _ in range(2):
                b, c = qualifying_pair(n, rng)
                add("prime %d*2^%d%+d" % (k, e, sign), n, b, c)
    # composites: products of 2, 3, 4 primes above 50000
    for bits in (66, 96, 128, 192, 256, 384, 512, 768, 1024, 1536, 2048):
        for k in (2, 3, 4):
            while True:
                fs = gen_primes(k, max(bits // k, 17), max(bits // k, 17), rng.getrandbits(30))
                n = 1
                for p in fs:
                    n *= p
                if len(set(fs)) == k and min(fs) > BOUND:
                    break
            b, c = qualifying_pair(n, rng)
            add("composite, %d prime factors" % k, n, b, c)
    for bits in (64, 256, 1024, 2048):                    # non-qualifying pair for a composite
        n, = with_bits(bits, lambda: (prime_of_bits(bits // 2) * prime_of_bits(bits // 2 + 1),))
        while True:
            b, c = rng.randrange(1, n), rng.randrange(1, n)
            if R.pair_stage(n, b, c) == "symbols":
                break
        add("composite, pair does not qualify", n, b, c)
    # pre-screens: a prime factor <= 50000, perfect squares
    tiny = [p for p in R.primes_upto(BOUND) if p > 2]
    for bits in (64, 128, 512, 1024, 2048):
        for sp in (3, rng.choice(tiny), 49999):
            n, = with_bits(bits, lambda: (sp * prime_of_bits(bits - sp.bit_length() + 1),))
            add("composite with prime factor %d" % sp, n, rng.randrange(1, n), rng.randrange(1, n))
    for bits in (64, 128, 512, 1024, 2048):
        pp, = with_bits(bits, lambda: (prime_of_bits(bits // 2) ** 2,))
        add("square of a prime", pp, rng.randrange(1, pp), rng.randrange(1, pp))
        fs = gen_primes(2, max(bits // 4, 17), max(bits // 4, 17), rng.getrandbits(30))
        n = (fs[0] * fs[1]) ** 2
        add("square of a product", n, rng.randrange(1, n), rng.randrange(1, n))
    # proper common divisors
    for bits in (64, 128, 512, 1024, 2048):
        n, p, q = with_bits(bits, lambda: (lambda u, v: (u * v, u, v))(prime_of_bits(bits // 2),
                                                                        prime_of_bits(bits // 2 + 1)))
        add("gcd(b, n) proper", n, p * rng.randrange(1, q), rng.randrange(1, n))
        add("gcd(c, n) proper", n, rng.randrange(1, n), q * rng.randrange(1, p))
        b = rng.randrange(1, n)
        add("gcd(b^2+4c, n) proper", n, b, crt2((-b * b * pow(4, -1, p)) % p, p, rng.randrange(1, q), q))
        b = rng.randrange(1, n)
        add("b^2+4c = 0 mod n (no proper divisor)", n, b, (-b * b * pow(4, -1, n)) % n)
    # prime powers that are not squares, p^2 q
    for bits in (72, 192, 768, 1536):
        p = gen_primes(1, bits // 3, bits // 3, rng.getrandbits(30))[0]
        q = gen_primes(1, bits // 3, bits // 3, rng.getrandbits(30))[0]
        for n, kind in ((p ** 3, "cube of a prime"), (p * p * q, "p^2 q")):
            b, c = qualifying_pair(n, rng)
            add(kind, n, b, c)
    # (6m+1)(12m+1)(18m+1)
    for mbits in (20, 40, 80, 120, 160, 240):
        n = product_6_12_18(rng, mbits)
        for _ in range(2):
            b, c = qualifying_pair(n, rng)
            add("(6m+1)(12m+1)(18m+1)", n, b, c)
    # family n = p q, q = j (p-1) - 1: composites that are accepted, or rejected only in step 4 or 5
    for pbits in (32, 33, 64, 128, 256, 512, 1016):
        for parity in (0, 1):
            for _ in range(40):
                p = gen_primes(1, pbits, pbits, rng.getrandbits(30))[0]
                if parity == 1 or p % 4 == 3:
                    break
            j, q = family_modulus(p, parity, rng)
            n = p * q
            v = v2(p - 1)
            add("family p q (j=%d): accepted composite, x^s = 1" % j, n, *family_case(p, q, "pass", rng, u=0))
            add("family p q (j=%d): accepted composite, x^s = -1" % j, n, *family_case(p, q, "pass", rng, u=1))
            if v >= 2:
                add("family p q (j=%d): accepted composite, x^(2^%d s) = -1" % (j, v - 1), n,
                    *family_case(p, q, "pass", rng, u=v))
            add("family p q (j=%d): rejected in step 4" % j, n, *family_case(p, q, "step4", rng))
            add("family p q (j=%d): rejected in step 5" % j, n, *family_case(p, q, "step5", rng))
    # a few primes p with p - 1 divisible by a high power of two inside the family (deeper index j)
    for e, pbits in ((12, 40), (20, 64), (30, 100)):
        k = rng.getrandbits(pbits - e) | 1 | (1 << (pbits - e - 1))
        while not is_probable_prime(k * (1 << e) + 1):
            k += 2
        p = k * (1 << e) + 1
        j, q = family_modulus(p, 1, rng)
        for u in (e // 2, e):
            add("family p q, 2^%d | p-1: accepted composite, x^(2^%d s) = -1" % (e, u - 1), p * q,
                *family_case(p, q, "pass", rng, u=u))
    cases = [(n, b, c) for _, n, b, c in vec]
    fast = fast_pairs(cases, check=True)
    summary = {}
    with open(path, "w") as fh:
        for idx, ((kind, n, b, c), line) in enumerate(zip(vec, fast)):
            res = R.rqft_pair(n, b, c)
            ref = R.format_result(res)
            if ref != line:
                raise SystemExit("MISMATCH n=%d b=%d c=%d\n ref : %s\n fast: %s" % (n, b, c, ref, line))
            rec = {"id": idx + 1, "kind": kind, "n_is_prime": kind.startswith("prime"),
                   "bits": n.bit_length(), "n_mod_8": n % 8,
                   "n": str(n), "b": str(b), "c": str(c),
                   "verdict": res["verdict"], "stage": res["stage"], "j": res["j"],
                   "w": None if res["w"] is None else [str(res["w"][0]), str(res["w"][1])],
                   "y": None if res["y"] is None else [str(res["y"][0]), str(res["y"][1])]}
            fh.write(json.dumps(rec) + "\n")
            key = res["verdict"] + "/" + res["stage"]
            summary[key] = summary.get(key, 0) + 1
            if kind.startswith("prime") and res["verdict"] == "composite":
                raise SystemExit("a prime was rejected: %d" % n)
            if "accepted composite" in kind and res["verdict"] != "probable_prime":
                raise SystemExit("construction failed (expected acceptance): %s" % kind)
            if "rejected in step 4" in kind and res["stage"] != "step4":
                raise SystemExit("construction failed (expected step4): %s %s" % (kind, res["stage"]))
            if "rejected in step 5" in kind and res["stage"] != "step5":
                raise SystemExit("construction failed (expected step5): %s %s" % (kind, res["stage"]))
    bits = [n.bit_length() for _, n, _, _ in vec]
    print("vectors: wrote %d vectors to %s; bits %d..%d; outcomes %s; each one computed by the reference and "
          "by the fast and literal evaluations of the binary, all equal; seconds %.1f"
          % (len(vec), path, min(bits), max(bits), dict(sorted(summary.items())), time.time() - t0))


def main(argv):
    if len(argv) < 2:
        print(__doc__)
        return 1
    cmd = argv[1]
    if cmd == "small":
        cmd_small(int(argv[2]))
    elif cmd == "primes":
        return 1 if cmd_primes(int(argv[2]), int(argv[3])) else 0
    elif cmd == "agree":
        cmd_agree(int(argv[2]), int(argv[3]))
    elif cmd == "bigagree":
        cmd_bigagree(int(argv[2]), int(argv[3]))
    elif cmd == "identities":
        cmd_identities(int(argv[2]), int(argv[3]), int(argv[4]))
    elif cmd == "lemmas":
        cmd_lemmas(int(argv[2]))
    elif cmd == "mc":
        cmd_mc(float(argv[2]), int(argv[3]))
    elif cmd == "scaled":
        cmd_scaled(int(argv[2]), int(argv[3]))
    elif cmd == "mccheck":
        cmd_mccheck(int(argv[2]), int(argv[3]))
    elif cmd == "search":
        cmd_search(int(argv[2]))
    elif cmd == "vectors":
        cmd_vectors(argv[2], int(argv[3]))
    else:
        print(__doc__)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
