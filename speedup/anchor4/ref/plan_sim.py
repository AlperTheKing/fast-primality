#!/usr/bin/env python3
"""Monte-Carlo estimate of the plan cost (in Miller-Rabin units) for random inputs.

Random odd L-bit integers without prime factors below the bound stand in for random
primes: only the small-prime structure of n-1 and n+1 matters for the plan.
Costs: fixed scalar chain 0.84, fixed torus chain 2.15, ring round 2.6, scalar round 1.0,
torus round 1.91.  k = 128 and L >= 1024, so only Omega >= 5 binds: 4 * bits >= 128.
"""
import math, random, sys
from anchor4_ref import primes_upto

def smooth(m, primes, cap_bits=20):
    out = []
    for q in primes:
        if m % q == 0:
            v = 0
            while m % q == 0:
                m //= q; v += 1
            k = 1
            while k < v and q ** (k + 1) <= (1 << (16 if q == 2 else cap_bits)):
                k += 1
            out.append((q, k))
    return out

def sim(L, B, trials, rnd, need=32.0):
    primes = primes_upto(B)
    res = []
    for _ in range(trials):
        while True:
            n = rnd.getrandbits(L) | (1 << (L - 1)) | 1
            if all(n % p for p in primes[:200]):
                break
        minus = smooth(n - 1, primes)
        plus = smooth(n + 1, primes)
        lm = 0.0
        for q, k in minus:
            if q == 2 or rnd.random() > 1.0 / q:
                lm += k * math.log2(q)
        lp_odd = 0.0; lp2 = 0.0
        for q, k in plus:
            if q == 2:
                lp2 = k
            elif rnd.random() > 1.0 / q:
                lp_odd += k * math.log2(q)
        # scalar-only plan
        r = 0
        while (lm - 1) + r * lm < need and r < 60:
            r += 1
        cs = 0.84 + 2.6 + r
        # joint plan: ring credit = odd parts on both sides + 2-part of the side divisible by 4, minus 1
        two_minus = next((k for q, k in minus if q == 2), 0)
        if n % 4 == 1:
            lring = (lm - two_minus) + lp_odd + (two_minus - 1)
            lplus = lp_odd + 1          # torus-only rounds: order d_plus incl. the factor 2
        else:
            lring = (lm - 1) + lp_odd + (lp2 - 1)
            lplus = lp_odd + lp2
        best = None
        for R in range(1, 12):
            for rs in range(0, 40):
                for rt in range(0, 12):
                    if R * lring + rs * lm + rt * max(lplus - 0.01, 0) >= need:
                        c = 0.84 + 2.15 + 2.6 * R + rs + 1.91 * rt
                        if best is None or c < best:
                            best = c
                        break
        res.append((cs, best if best is not None else 99, lm, lring))
    return res

if __name__ == "__main__":
    rnd = random.Random(7)
    for L in (512, 1024, 2048, 4096, 8192):
        B = int(min(max(L * L / 48, 2048), 1 << 20))
        r = sim(L, B, 1500 if L <= 2048 else 600, rnd, 32.0)
        cs = sorted(x[0] for x in r); cj = sorted(min(x[0], x[1]) for x in r)
        n = len(r)
        mean = lambda v: sum(v) / len(v)
        print(f"L={L} B={B}: scalar-only mean {mean(cs):.2f} median {cs[n//2]:.2f} p90 {cs[int(.9*n)]:.2f} max {cs[-1]:.1f} | "
              f"best-of mean {mean(cj):.2f} median {cj[n//2]:.2f} p90 {cj[int(.9*n)]:.2f} max {cj[-1]:.1f} | "
              f"mean log2 d- {mean([x[2] for x in r]):.1f}  joint used {sum(1 for x in r if x[1] < x[0])/n:.0%}")
