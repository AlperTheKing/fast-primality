#!/usr/bin/env python3
"""Part 1b: ladder_oriented() of a4v2.c itself (harness/ladder_harness, an unmodified copy
of a4v2.c with main renamed) against u^m computed in Python by square and multiply in R,
and the program's chain in R (conj(W)^2/Norm(W)) against the same value.

Also checks the status: UNUSABLE <=> d = 0 or h = 0 (or t, |c| above 4096);
NONUNIT <=> one of q', |p|, |4ct| shares a factor with n.

usage: part1_harness.py [SEED] [CASES]
"""
import os
import random
import subprocess
import sys
import time
from math import gcd

from common import is_prime
from part1_ladder import words, ladder, direct, chain_in_R, rand_modulus, rand_exponent

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.environ.get("HARNESS_BIN") or os.path.join(HERE, "harness", "ladder_harness")


def gen(seed, count):
    rng = random.Random(seed)
    cases = []
    primes = [a for a in range(3, 4097, 2) if is_prime(a)]
    sizes = [8, 9, 13, 16, 24, 31, 32, 33, 48, 62, 63, 64, 65, 66, 96, 127, 128, 129, 130, 191, 192, 193, 255, 256, 257,
             320, 383, 384, 385, 511, 512, 513, 640, 767, 768, 769, 1023, 1024, 1025, 1536, 2047, 2048, 2049, 3072, 4096]

    def pick_c():
        r = rng.random()
        if r < 0.25:
            return -1
        if r < 0.40:
            return 2
        if r < 0.75:
            return rng.choice(primes)
        if r < 0.80:
            return rng.choice((4093, 4091, 4079, 4096, 4095))
        return rng.randrange(2, 4097)

    def pick_t():
        r = rng.random()
        if r < 0.5:
            return rng.randrange(1, 61)
        if r < 0.6:
            return rng.choice((4096, 4095, 4094, 4093, 1, 2))
        return rng.randrange(1, 4097)

    # A: random sizes 8..256 and the list of sizes around limb boundaries
    for i in range(count):
        bits = rng.randrange(8, 257) if i % 2 == 0 else rng.choice(sizes)
        kind = ("prime", "rough", "odd", "semiprime")[i % 4]
        if bits > 600 and kind in ("prime", "semiprime"):
            kind = "rough"  # keep the generation cheap
        n = rand_modulus(bits, kind, rng)
        cases.append(("A:" + kind, n, pick_c(), pick_t(), rand_exponent(n, rng)))
    # B: moduli at the edges of the limb range (top limb all ones / top limb 1), where the
    #    quotient estimate of mod_mul_small and the carries of the word division are extreme
    for b in (64, 128, 192, 256, 512, 1024):
        for k in range(0, 60):
            for n in ((1 << b) - 1 - 2 * k, (1 << b) + 1 + 2 * k, (1 << (b - 1)) + 1 + 2 * k, (1 << b) - (1 << (b - 32)) - 1 - 2 * k):
                cases.append(("B:edge", n, pick_c(), pick_t(), rand_exponent(n, rng)))
    # C: tiny moduli
    for n in range(3, 400, 2):
        for _ in range(6):
            cases.append(("C:tiny", n, pick_c(), pick_t(), rng.choice((1, 2, 3, 5, 8, n - 1, n, n + 1, n * n - 1, rng.randrange(1, 1 << 40)))))
    # D: exponents of special shape on fixed moduli
    for n in (rand_modulus(256, "prime", rng), rand_modulus(1024, "rough", rng), rand_modulus(65, "prime", rng)):
        for m in [1, 2, 3, 4, 7, 8, (1 << 64) - 1, 1 << 64, (1 << 64) + 1, (1 << 200) - 1, 1 << 200, n - 1, n, n + 1, (n + 1) // 2, n * n - 1]:
            for c, t in ((-1, 2), (2, 1), (2, 3), (3, 1), (7, 2), (4093, 4095), (5, 2), (13, 3)):
                cases.append(("D:shape", n, c, t, m))
    return cases


def main():
    seed = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    count = int(sys.argv[2]) if len(sys.argv) > 2 else 8000
    t0 = time.time()
    cases = gen(seed, count)
    inp = "".join("%d %d %d %d\n" % (n, c, t, m) for _, n, c, t, m in cases)
    out = subprocess.run([BIN], input=inp, capture_output=True, text=True)
    if out.returncode or out.stderr.strip():
        # a sanitizer build reports here (UBSan: "runtime error", ASan: abort)
        print("harness failed or wrote to stderr:", out.returncode, out.stderr[:2000])
        return 2
    print("binary: %s (exit status 0, nothing on stderr)" % os.path.relpath(BIN, HERE))
    lines = out.stdout.splitlines()
    assert len(lines) == len(cases), (len(lines), len(cases))
    tally, mism = {}, []

    def add(k):
        tally[k] = tally.get(k, 0) + 1

    for (label, n, c, t, m), line in zip(cases, lines):
        tok = line.split()
        add("cases")
        add("cases[%s]" % label)
        st = ladder(n, c, t, m)
        # status
        if st[0] == "degenerate":
            exp = "UNUSABLE"
        elif st[0] == "nonunit":
            exp = "NONUNIT"
        else:
            exp = "OK"
        if tok[0] != exp:
            # the final ladder (one square and one product per bit) does not divide by p and
            # accepts h = 0: where it answers OK and the reviewer's model of the two-square
            # ladder did not, compare its value with the direct power in R
            if tok[0] == "OK":
                dr = direct(n, c, t, m)
                if dr is None:
                    add("extra OK, u not defined (d not a unit)")
                    mism.append(("extra OK without a unit norm", label, n, c, t, m))
                elif (int(tok[1]), int(tok[2])) == dr[0]:
                    add("extra OK (expected %s by the old model), value equal to the direct power" % exp)
                else:
                    mism.append(("extra OK, wrong value", label, n, c, t, m))
            else:
                mism.append(("status", label, n, c, t, m, tok[0], exp))
            continue
        add("status " + exp)
        rest = tok[1:]
        if exp == "OK":
            got = (int(tok[1]), int(tok[2]))
            rest = tok[3:]
            dr = direct(n, c, t, m)
            assert dr is not None
            add("ladder compared")
            add("ladder compared[%s]" % label)
            add("ladder compared, %d limbs" % ((n.bit_length() + 63) // 64) if n.bit_length() <= 256 else "ladder compared, more than 4 limbs")
            w = words(c, t)
            if w[2] < 0:
                add("ladder compared with p < 0")
            if c == -1:
                add("ladder compared with c = -1")
            if max(w[3], abs(w[2]), abs(w[4])) >= 1 << 20:
                add("ladder compared with a word above 2^20")
            if n.bit_length() > 64 and not is_prime(n):
                add("ladder compared, composite n > 2^64")
            if got != dr[0]:
                mism.append(("ladder value", label, n, c, t, m, got, dr[0]))
            if got != (st[1], st[2]):
                mism.append(("C ladder != Python ladder", label, n, c, t, m))
        elif exp == "NONUNIT":
            if n.bit_length() > 64:
                add("NONUNIT with n > 2^64")
                if is_prime(n):
                    mism.append(("NONUNIT for a prime above 2^64", label, n, c, t, m))
        # the chain in R
        ch = chain_in_R(n, c, t, m)
        if rest[0] == "CHAIN-NONUNIT":
            if ch is not None:
                mism.append(("chain status", label, n, c, t, m))
            add("chain: norm not a unit")
        else:
            got = (int(rest[1]), int(rest[2]))
            if ch is None or got != ch:
                mism.append(("chain value", label, n, c, t, m, got, ch))
            add("chain compared")
            dr = direct(n, c, t, m)
            if dr is not None and dr[0] != got:
                mism.append(("chain != u^m", label, n, c, t, m))
    for k in sorted(tally):
        print("%8d  %s" % (tally[k], k))
    print("mismatches: %d" % len(mism)); import collections; print("by kind:", dict(collections.Counter((x[0],) + tuple(x[-2:]) if x[0] == "status" else (x[0],) for x in mism)))
    for x in mism[:20]:
        print("  MISMATCH", x)
    print("seed %d, %.1f s" % (seed, time.time() - t0))
    return 1 if mism else 0


if __name__ == "__main__":
    sys.exit(main())
