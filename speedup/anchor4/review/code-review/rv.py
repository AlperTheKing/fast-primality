#!/usr/bin/env python3
"""Reviewer's helper library (independent of ref/): ground truth, plan re-computation,
parsing of the a4 -v output.  Plain Python 3, no third-party packages."""
import math
import random
import subprocess
import sys

sys.set_int_max_str_digits(0)

HERE = __file__.rsplit("/", 1)[0]
A4 = HERE + "/a4"
A4_ASAN = HERE + "/a4-asan"

_SMALL = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47]


def is_prime(n, rounds=24, rng=None):
    """Miller-Rabin.  Deterministic below 3.3e24 (first 13 primes as bases), otherwise
    `rounds` extra random bases (error < 4^-rounds)."""
    if n < 2:
        return False
    for p in _SMALL:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    bases = list(_SMALL[:13])
    if n >= 3317044064679887385961981:
        rng = rng or random.Random(n & 0xFFFFFFFF)
        bases += [rng.randrange(2, n - 1) for _ in range(rounds)]
    for a in bases:
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def jacobi(a, n):
    assert n > 0 and n & 1
    a %= n
    t = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                t = -t
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            t = -t
        a %= n
    return t if n == 1 else 0


def primes_upto(b):
    s = bytearray([1]) * (b + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, math.isqrt(b) + 1):
        if s[i]:
            s[i * i:: i] = bytearray(len(range(i * i, b + 1, i)))
    return [i for i in range(b + 1) if s[i]]


_PR = primes_upto(1 << 20)


def factor_small(n):
    """Trial factorisation (for n up to ~1e12)."""
    f = {}
    for p in _PR:
        if p * p > n:
            break
        while n % p == 0:
            f[p] = f.get(p, 0) + 1
            n //= p
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def val(m, q):
    v = 0
    while m % q == 0:
        m //= q
        v += 1
    return v


def anchor_bound(bits):
    b = bits * bits / 48.0
    b = max(b, 2048.0)
    b = min(b, 1048576.0)
    return int(b)


def hit_lists(n, bound, maxa=48):
    """Q-, Q+ as the program builds them: 2 first (on the + side only for n = 3 mod 4),
    then the odd primes <= bound in increasing order, at most 48 per side."""
    hm, hp = [2], ([2] if n % 4 == 3 else [])
    for p in _PR[1:]:
        if p > bound:
            break
        s = n % p
        if s == 1 and len(hm) < maxa:
            hm.append(p)
        elif s == p - 1 and len(hp) < maxa:
            hp.append(p)
    return hm, hp


def tested_level(q, v):
    Q, cap, k = q, (1 << 16 if q == 2 else 1 << 20), 1
    while k < v and Q * q <= cap:
        Q *= q
        k += 1
    return k


DF_ROW = [(2, 2, 1, 2, 3), (3, 1, 0, 4, 3), (3, 2, 0, 2, 3), (3, 3, 1, 2, 5),
          (4, 2, 1, 10, 9), (4, 3, 1, 2, 3), (4, 4, 1, 2, 15)]


def certified_exponent(bits, D, R, d, r):
    """PROOF.md Theorem, all roundings downwards (independent re-implementation)."""
    best = None
    for Om, om, two, num, den in DF_ROW:
        df = max(0, (num * (bits - 1)) // den - two)
        x = D ** (R * (om - 1)) * d ** (r * (Om - 1))
        e = R * df + x.bit_length() - 1
        best = e if best is None else min(best, e)
    x = D ** (4 * R) * d ** (4 * r)
    return min(best, x.bit_length() - 1)


def parse_line(line):
    """'probable-prime error<=2^-131 bits=.. a=.. ...' -> dict"""
    parts = line.strip().split(" ")
    out = {"verdict": parts[0], "raw": line.strip()}
    i = 1
    if len(parts) > 1 and parts[1].startswith("error<=2^-"):
        out["e"] = int(parts[1][len("error<=2^-"):])
        i = 2
    for j, tok in enumerate(parts[i:]):
        if tok.startswith("why="):
            out["why"] = " ".join(parts[i + j:])[4:]
            break
        if "=" in tok:
            k, v = tok.split("=", 1)
            out[k] = v
    return out


def parse_anchors(s):
    if s in ("-", ""):
        return []
    res = []
    for tok in s.split("."):
        q, k = tok.split("^")
        res.append((int(q), int(k)))
    return res


def run_a4(nums, opts=(), binary=None, timeout=600):
    """Feed the integers on stdin; returns the list of parsed lines (always with -v)."""
    binary = binary or A4
    inp = "\n".join(str(x) for x in nums) + "\n"
    p = subprocess.run([binary, "-v", *opts], input=inp, capture_output=True, text=True, timeout=timeout)
    if p.returncode != 0 or p.stderr.strip():
        raise RuntimeError("a4 failed rc=%d stderr=%s" % (p.returncode, p.stderr[:2000]))
    lines = p.stdout.strip().split("\n")
    if len(lines) != len(nums):
        raise RuntimeError("line count mismatch %d vs %d" % (len(lines), len(nums)))
    return [parse_line(l) for l in lines]


def check_plan(n, k, res, bound=None, mode=0):
    """Consistency of the printed plan with PROOF.md section 3/6 for a verdict
    'probable-prime' without fallback.  Returns a list of complaints."""
    bad = []
    bits = n.bit_length()
    if res["verdict"] != "probable-prime" or res.get("fallback") == "1":
        return bad
    bound = bound or anchor_bound(bits)
    hm, hp = hit_lists(n, bound)
    sa, ta = parse_anchors(res["sa"]), parse_anchors(res["ta"])
    R, r = int(res["ring"]), int(res["scalar"])
    e = res["e"]
    truncated = len(res["sa"]) >= 399 or len(res["ta"]) >= 399 or len(res["dm"]) >= 119 or len(res["D"]) >= 159 \
        or len(res["dp"]) >= 119
    if truncated:
        return bad
    dm = dp = 1
    for q, kap in sa:
        v = val(n - 1, q)
        if q not in hm:
            bad.append("scalar anchor %d not in Q-" % q)
        if not (1 <= kap <= max(v, 0)):
            bad.append("scalar kappa out of range %d^%d (v=%d)" % (q, kap, v))
        if kap != tested_level(q, v):
            bad.append("scalar kappa != tested level at %d" % q)
        dm *= q ** kap
    for q, kap in ta:
        v = val(n + 1, q)
        if q not in hp:
            bad.append("torus anchor %d not in Q+" % q)
        if not (1 <= kap <= max(v, 0)):
            bad.append("torus kappa out of range %d^%d (v=%d)" % (q, kap, v))
        if kap != tested_level(q, v):
            bad.append("torus kappa != tested level at %d" % q)
        dp *= q ** kap
    if str(dm) != res["dm"]:
        bad.append("dm mismatch")
    if str(dp) != res["dp"]:
        bad.append("dp mismatch")
    if (2, sa[0][1] if sa else 0) != (sa[0] if sa else None):
        bad.append("2 missing on the scalar side")
    torus_two = any(q == 2 for q, _ in ta)
    if torus_two and n % 4 != 3:
        bad.append("2 on the torus side although n = 1 mod 4")
    D = 1
    for q, kap in sa:
        if q == 2 and torus_two:
            continue
        D *= q ** kap
    for q, kap in ta:
        D *= q ** kap
    if str(D) != res["D"]:
        bad.append("D mismatch: mine %d printed %s" % (D, res["D"]))
    if R < 1:
        bad.append("no ring round")
    ce = certified_exponent(bits, D, R, dm, r)
    if ce != e:
        bad.append("exponent mismatch: mine %d printed %d" % (ce, e))
    if e < k:
        bad.append("exponent below target")
    return bad


def rand_prime(bits, rng):
    while True:
        x = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if is_prime(x):
            return x
