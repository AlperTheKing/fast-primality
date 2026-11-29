#!/usr/bin/env python3
"""Primes of about 5800 bits for which every prime below 4096 (or below 4093) is a quadratic
residue: the cases a = 0 (Miller-Rabin branch of a4v2) and a = 4093 (largest admissible base).
Candidates are sieved here, filtered by ./fermat2 (GMP, base-2 Fermat, speed only) and labelled
by pf_common.is_prime (pure Python BPSW).  Writes inputs/primes_G.txt."""
import math, os, subprocess, sys, time
from pf_common import PRIMES, a4_base, is_prime, jacobi

HERE = os.path.dirname(os.path.abspath(__file__))
t0 = time.time()
P4093 = math.prod(p for p in PRIMES if p <= 4093)
P4091 = P4093 // 4093
filt = subprocess.Popen([os.path.join(HERE, "fermat2")], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)


def fermat(n):
    filt.stdin.write("%d\n" % n)
    filt.stdin.flush()
    return filt.stdout.readline().strip() == "1"


def find(base, step, want, pred=None, K=4000):
    alive = bytearray([1]) * (K + 1)
    alive[0] = 0
    for p in PRIMES:
        if p <= 4093:
            continue
        sm, bm = step % p, base % p
        if sm == 0:
            continue
        k0 = (-bm * pow(sm, -1, p)) % p
        alive[k0::p] = bytearray(len(range(k0, K + 1, p)))
    out, tested = [], 0
    for k in range(1, K + 1):
        if not alive[k]:
            continue
        n = base + k * step
        if pred is not None and not pred(n):
            continue
        tested += 1
        if fermat(n) and is_prime(n):
            out.append((k, n))
            print("  found k=%d after %d Fermat tests, %.1fs" % (k, tested, time.time() - t0), flush=True)
            if len(out) == want:
                break
    return out


rows = []
for k, n in find(1, 4 * P4093, 1):
    assert n % 8 == 1 and a4_base(n) == 0
    rows.append(("h:giant n=1+4*%d*4093#,no non-residue below 4096,a=0,n=1mod8" % k, n))
for k, n in find(-1, 4 * P4093, 1):
    assert n % 8 == 7 and a4_base(n) == 0
    rows.append(("h:giant n=4*%d*4093#-1,no non-residue below 4096,a=0,n=7mod8" % k, n))
for k, n in find(1, 4 * P4091, 1, pred=lambda n: jacobi(4093, n) == -1):
    assert n % 8 == 1 and a4_base(n) == 4093
    rows.append(("h:giant n=1+4*%d*4091#,a=4093,n=1mod8" % k, n))
for k, n in find(-1, 4 * P4091, 1, pred=lambda n: jacobi(4093, n) == -1):
    assert n % 8 == 7 and a4_base(n) == 4093
    rows.append(("h:giant n=4*%d*4091#-1,a=4093,n=7mod8" % k, n))
n = P4093 - 1
if is_prime(n):
    rows.append(("e:giant primorial 4093#-1", n))
else:
    print("4093#-1 not prime by the reference test: skipped")
filt.stdin.close()
os.makedirs(os.path.join(HERE, "inputs"), exist_ok=True)
with open(os.path.join(HERE, "inputs", "primes_G.txt"), "w") as f:
    for tag, n in rows:
        f.write("%s %d\n" % (tag.replace(" ", "_"), n))
print("wrote %d giants (%.1fs)" % (len(rows), time.time() - t0))
