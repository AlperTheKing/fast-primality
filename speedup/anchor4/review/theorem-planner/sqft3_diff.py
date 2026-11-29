#!/usr/bin/env python3
"""Reviewer's differential test: sqft3_os (a4.c) against the reference decide() (sqft3_fast.c).

With seeded coins the two drivers draw the same pseudo-random stream (same generator, same
rejection sampling on bit strings), so for every (n, t, seed) the verdict must agree and
the generator must be left in the same state (same number of draws: same rounds executed,
same samples).  Uses ./wb (command "sqd").

Inputs: products of two primes in (200, 6000) that pass the start-up test MR2 (own Python
transcription of the three cases of MR2 as printed in ePrint 2005/462, pages 5-6), products
of three primes above 200, primes from inputs.txt (at most 700 bits), random odd numbers.
"""
import os, random, subprocess, sys
sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__))
rnd = random.Random(31337)

def jacobi(a, n):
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

def mr2_passes(n):
    if n % 4 == 3:
        al = pow(2, (n - 3) // 4, n)
        return 2 * al * al % n in (1, n - 1)
    if n % 8 == 5:
        al = pow(2, (n - 1) // 4, n)
        return al * al % n == n - 1
    c = 3
    while jacobi(c, n) == 1:
        c += 1
    if jacobi(c, n) == 0:
        return False
    al = pow(c, (n - 1) // 8, n)
    return pow(al, 4, n) == n - 1

def own_mr(n):
    if n < 2 or n % 2 == 0:
        return n == 2
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a % n == 0:
            continue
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

def primes_between(lo, hi):
    s = bytearray([1]) * (hi + 1)
    s[0:2] = b"\0\0"
    for i in range(2, int(hi ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(lo, hi + 1) if s[i]]

P = primes_between(201, 6000)
comp = []
for i, p in enumerate(P):
    for q in P[i + 1:]:
        n = p * q
        if mr2_passes(n):
            comp.append(n)
sys.stderr.write("two-prime composites passing MR2: %d\n" % len(comp))
rnd.shuffle(comp)
comp = comp[:400]
three = []
while len(three) < 60:
    p, q, r = rnd.sample(P[:200], 3)
    three.append(p * q * r)
primes = []
for line in open(os.path.join(HERE, "inputs.txt")):
    tag, n = line.split()
    n = int(n)
    if tag in ("rp", "sm", "sp", "bare", "bm", "mer") and n.bit_length() <= 700:
        primes.append(n)
primes = primes[:150] + P[:40] + [1000003, 1000033, 2147483647]
randoms = [rnd.getrandbits(rnd.randint(10, 300)) | 1 | (1 << 9) for _ in range(300)]

cmds, meta = [], []
for n in comp:
    for t in (1, 2, 3):
        for seed in rnd.sample(range(1, 1 << 40), 120):
            cmds.append("sqd %d %d %d" % (n, t, seed)); meta.append(("comp2", n, t))
for n in three + randoms:
    for t in (1, 2):
        for seed in rnd.sample(range(1, 1 << 40), 10):
            cmds.append("sqd %d %d %d" % (n, t, seed)); meta.append(("other", n, t))
for n in primes:
    for t in (1, 2, 3, 8):
        for seed in rnd.sample(range(1, 1 << 40), 3):
            cmds.append("sqd %d %d %d" % (n, t, seed)); meta.append(("prime", n, t))
p = subprocess.run([os.path.join(HERE, "wb")], input="\n".join(cmds) + "\n", capture_output=True, text=True,
                   env=dict(os.environ, A4_WB="1"))
out = p.stdout.strip().split("\n")
assert len(out) == len(cmds), (len(out), len(cmds), p.stderr[:300])
bad = 0
reasons = {}
acc = {"comp2": 0, "other": 0, "prime": 0}
tot = {"comp2": 0, "other": 0, "prime": 0}
names = {0: "pass", 1: "conj", 2: "eighth", 3: "phi3", 4: "eps3", 5: "trial", 6: "square", 7: "cgcd", 8: "mr2", 9: "zgcd"}
for (kind, n, t), line in zip(meta, out):
    ok, st1, verdict, reason, st2, rounds = line.split()
    tot[kind] += 1
    if ok != verdict or st1 != st2:
        bad += 1
        if bad <= 10:
            print("DIFF", kind, n, t, line)
    if kind == "prime" and ok != "1":
        bad += 1
        print("PRIME REJECTED", n, t, line)
    acc[kind] += ok == "1"
    if kind != "prime" and ok == "1" and not own_mr(n):
        bad += 1
        print("COMPOSITE ACCEPTED", n, t, line)
    key = (kind, names[int(reason)], int(rounds))
    reasons[key] = reasons.get(key, 0) + 1
print("decisions compared:", tot, "accepted:", acc, "differences:", bad)
print("reference outcome (kind, reason, rounds executed):")
for k in sorted(reasons):
    print("   ", k, reasons[k])
