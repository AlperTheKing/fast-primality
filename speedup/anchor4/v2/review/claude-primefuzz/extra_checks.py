#!/usr/bin/env python3
"""Further prime-side checks of a4v2 (all inputs prime by pf_common.is_prime):

 K. target sweep: k = 1..300 and large targets up to 4096 on a mixed sample; the answer must be
    prime/probable-prime with printed exponent >= k
 A. experiment options -a (fixed base) and -t (fixed ring element) with admissible values
    computed here (Jacobi symbols): the answer must be probable-prime, exponent >= k
 Q. anchors at primes up to 2^20 (-B 1048576) and anchors of partial order at primes above 48
    (baby-step giant-step membership together with the lifted condition)

usage: extra_checks.py      env JOBS (default 4).  Writes logs/extra_checks.log.
"""
import collections
import os
import random
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor

import run_primes as RP
from gen_primes import prime_power_prime
from pf_common import PRIMES, a4_base, a4_params, is_prime, jacobi, scalar_gap, torus_gap, val

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, "a4v2")
JOBS = int(os.environ.get("JOBS", "4"))
rng = random.Random(4242)
out = []
bad = []


def say(s):
    print(s, flush=True)
    out.append(s)


def decide(flags, nums):
    p = subprocess.run([BIN, "-v"] + flags, input="".join("%d\n" % n for n in nums), capture_output=True, text=True)
    return p.returncode, p.stdout.split("\n")[:-1], p.stderr.strip()


def ok_line(line, k):
    if line.startswith("prime"):
        return True
    if not line.startswith("probable-prime"):
        return False
    m = RP.EXP_RE.search(line)
    return bool(m) and int(m.group(1)) >= k


def check(tag, flags, nums, k):
    rc, lines, err = decide(flags, nums)
    n_bad = 0
    if rc or len(lines) != len(nums):
        bad.append((tag, "PROCESS rc=%d lines=%d/%d %s" % (rc, len(lines), len(nums), err[:120]), " ".join(flags)))
        n_bad += 1
    for n, line in zip(nums, lines):
        if not ok_line(line, k):
            bad.append((tag, n, "%s -v %s" % (BIN, " ".join(flags)), line[:300]))
            n_bad += 1
    return len(lines), n_bad, lines


def main():
    t0 = time.time()
    rows = RP.load()
    small = [n for _, n in rows if n.bit_length() < 200]
    mid = [n for _, n in rows if 200 <= n.bit_length() <= 600]
    # ---------------- K: target sweep
    S1 = sorted(set(small[::14]))
    S1b = S1[::10]
    S2 = sorted(set(mid[::9]))
    jobs = []
    for k in range(1, 301):
        for s in ([], ["-J"], ["--no-sqft3"], ["--no-trial", "-B", "64"]):
            jobs.append(("K", ["-k", str(k)] + s, S1, k))
    for k in (1, 2, 3, 5, 8, 13, 21, 34, 55, 89, 127, 129, 255, 257, 300, 511, 512, 513, 1000, 1024, 2048, 4095, 4096):
        for s in ([], ["-J"], ["-P"]):
            jobs.append(("K", ["-k", str(k)] + s, S2, k))
            if k > 300:
                jobs.append(("K", ["-k", str(k)] + s, S1b, k))
    dec = nb = 0
    with ThreadPoolExecutor(max_workers=JOBS) as ex:
        for d, b, _ in ex.map(lambda j: check(*j), jobs):
            dec += d
            nb += b
    say("K. target sweep: %d primes below 200 bits x k=1..300 x 4 option sets, %d primes of 200..600 bits and %d small ones "
        "x 23 targets up to 4096 x 3 option sets: %d decisions, %d failures (%.1fs)" % (len(S1), len(S2), len(S1b), dec, nb, time.time() - t0))
    # ---------------- A: forced base and forced ring element
    t1 = time.time()
    sample = [n for n in sorted(set(small[::37])) if n > 100][:150]
    jobs = []
    for n in sample:
        adm = [a for a in range(2, 4096) if jacobi(a, n) == -1 and a < n]
        if not adm:
            continue
        comp = [a for a in adm if not is_prime(a)]
        picks = {adm[0], adm[min(1, len(adm) - 1)], adm[-1], rng.choice(adm)}
        if comp:
            picks.add(comp[0])
            picks.add(rng.choice(comp))
        for a in sorted(picks):
            for s in ([], ["-J"], ["-P", "-J"], ["--no-fallback"], ["-J", "--no-ladder", "--no-fallback"]):
                jobs.append(("A:-a", ["-k", "128", "-a", str(a)] + s, [n], 128))
            # a fixed ring element together with the fixed base
            c = -1 if n % 4 == 3 else 2 if n % 8 == 5 else a
            ts = [t for t in range(2 if c == -1 else 1, 4096) if jacobi(t * t - c, n) == -1]
            for t in sorted({ts[0], ts[len(ts) // 2], ts[-1], rng.choice(ts)}) if ts else []:
                for s in (["-J"], ["-P", "-J"], ["-J", "--no-ladder"], ["-J", "--no-fallback"]):
                    jobs.append(("A:-a -t", ["-k", "128", "-a", str(a), "-t", str(t)] + s, [n], 128))
        a0, c0, t0_ = a4_params(n)
        ts = [t for t in range(2 if c0 == -1 else 1, 4096) if jacobi(t * t - c0, n) == -1]
        for t in sorted({ts[len(ts) // 3], ts[-1], rng.choice(ts)}) if ts else []:
            for s in (["-J"], ["-P", "-J"], ["-J", "--no-ladder"]):
                jobs.append(("A:-t", ["-k", "256", "-t", str(t)] + s, [n], 256))
    dec = nb = 0
    kinds = collections.Counter()
    with ThreadPoolExecutor(max_workers=JOBS) as ex:
        for (tag, flags, nums, k), (d, b, lines) in zip(jobs, ex.map(lambda j: check(*j), jobs)):
            dec += d
            nb += b
            kinds[tag] += 1
    say("A. forced parameters on %d primes: %s single-input runs, %d decisions, %d failures (%.1fs)"
        % (len(sample), dict(kinds), dec, nb, time.time() - t1))
    # ---------------- Q: large anchor primes, lifted membership with baby-step giant-step
    t2 = time.time()
    big, lift = [], []
    for q in (2053, 4099, 65537, 524287, 1048573):
        for v in (1, 2):
            for sign in (1, -1):
                for mbits in (20, 60):
                    for _ in range(2):
                        n = prime_power_prime(rng, q, v, sign, mbits)
                        if n is not None:
                            big.append(n)
    for q, v in ((53, 2), (59, 2), (101, 2), (251, 2), (1021, 2), (53, 3), (101, 3)):
        for sign in (1, -1):
            got = 0
            for _ in range(6 * q):
                n = prime_power_prime(rng, q, v, sign, 30)
                if n is None:
                    continue
                res = scalar_gap(n, q) if sign == 1 else torus_gap(n, q)
                if res and 0 < res[1] < res[0]:
                    lift.append(n)
                    got += 1
                    if got == 3:
                        break
    for n in big + lift:
        assert is_prime(n)
    dec = nb = 0
    feats = collections.Counter()
    jobs = []
    for s in RP.SETS:
        for k in (128, 256):
            for b in ([], ["-B", "1048576"]):
                for x in ([], ["--no-fallback"], ["--seeded"]):
                    jobs.append(("Q", ["-k", str(k)] + s + b + x, big + lift, k))
    with ThreadPoolExecutor(max_workers=JOBS) as ex:
        for d, b, lines in ex.map(lambda j: check(*j), jobs):
            dec += d
            nb += b
            for line in lines:
                f = dict(RP.re.findall(r" (\w+)=(\S+)", line))
                for side in ("sa", "ta"):
                    for it in f.get(side, "-").split("+")[0].split("."):
                        if "^" in it:
                            q = int(it.split("^")[0])
                            if q > 2048:
                                feats["anchor at a prime above 2048 (%s)" % side] += 1
                            if q > 48 and "~" in it:
                                feats["partial anchor at a prime above 48 (%s)" % side] += 1
    say("Q. %d primes with a prime 2053..1048573 (or its square) in n-1 or n+1 and %d primes with an anchor of partial "
        "order at 53..1021: %d option runs, %d decisions, %d failures; %s (%.1fs)"
        % (len(big), len(lift), len(jobs), dec, nb, dict(feats), time.time() - t2))
    say("failures in all parts: %d" % len(bad))
    for b in bad[:60]:
        say("  " + repr(b))
    open(os.path.join(HERE, "logs", "extra_checks.log"), "w").write("\n".join(out) + "\n")


if __name__ == "__main__":
    main()
