#!/usr/bin/env python3
"""Independent test vectors for the multi-stream kernel functions (oracle: Python integers only).

Record formats (one per line, hex without prefix, fields separated by spaces):
  L k N e S b_1..b_S o_1..o_S        pow_limb_multi: o_s = b_s^e mod N, b_s < 2^64
  W k N e S b_1..b_S o_1..o_S        pow_wide_multi: b_s < N
  U k N e P V V1                     lucas_v_q1: V_e, V_(e+1) of V_0 = 2, V_1 = P, V_(j+1) = P V_j - V_(j-1)  (plain residues)
  B k N f P e pow2 V V1              bpsw_core: pow2 = 2^f mod N and the pair for (P, e)
All exponents are >= 1. Moduli and operands are chosen to stress carry chains in 16-bit-digit and 64-bit-limb arithmetic.
"""
import random, sys

rng = random.Random(20261127)
B = 1 << 64

def moduli(k):
    bits = 64 * k
    out = []
    def add(name, n):
        n |= 1
        if n >> (bits - 64) == 0 or n >> bits: return
        if n < B + 1: return
        out.append((name, n))
    add("rand-top", rng.getrandbits(bits) | (1 << (bits - 1)))
    add("rand-top1", (1 << (bits - 64)) | rng.getrandbits(bits - 64))
    add("all-ones", (1 << bits) - 1)
    add("pow2+1", (1 << (bits - 1)) + 1)
    add("limb+1", (1 << (bits - 64)) + 1)
    add("limb+small", (1 << (bits - 64)) + 0x10001)
    half = 64 * (k // 2)
    add("ones-gap", (1 << bits) - (1 << half) - 1)
    alt = 0
    for i in range(4 * k):
        if i % 2 == 0: alt |= 0xFFFF << (16 * i)
    add("alt-ffff", alt | (0xFFFF << (bits - 16)))
    add("low-one", ((rng.getrandbits(bits - 64) | (1 << (bits - 65))) << 64) | 1)
    add("low-ones", ((rng.getrandbits(bits - 64) | (1 << (bits - 65))) << 64) | (B - 1))
    add("shift1", (1 << bits) // 3 + rng.getrandbits(bits - 3))
    add("top-minus", (1 << bits) - 189)
    add("top-minus-big", (1 << bits) - (1 << 64) - 1)
    add("sparse-top", (rng.getrandbits(63) | (1 << 62)) << (bits - 64) | 1)
    add("ffff-digits", int("ffff0001" * (2 * k), 16))
    add("rand-2", rng.getrandbits(bits) | (1 << (bits - 1)))
    return out

def exps(k, n, long_ok):
    bits = 64 * k
    short = [1, 2, 3, 0xFFFFFFFFFFFFFFFF, 1 << 64, (1 << 64) + 1, rng.getrandbits(64) | 1, (1 << 127) - 1, rng.getrandbits(100) | (1 << 99)]
    long = [n - 1, (n - 1) // 2, (n + 1) // 2, rng.getrandbits(bits - 1) | 1, (1 << (bits - 1)), (1 << bits) - 1]
    return short, (long if long_ok else long[:2])

def wide_bases(n, k):
    bits = 64 * k
    c = [n - 1, n - 2, 1, 2, B - 1, B, (1 << (bits - 64)) % n, rng.randrange(2, n), rng.randrange(2, n),
         int("ffff" * (4 * k), 16) % n, int("0001ffff" * (2 * k), 16) % n, (n >> 1), (n >> 1) + 1,
         rng.randrange(2, n), rng.randrange(2, n), 3]
    return [x % n for x in c]

def limb_bases():
    return [2, 3, B - 1, B - 2, 1, 0x8000000000000000, 0xFFFF0000FFFF0001, rng.getrandbits(64) | 1,
            rng.getrandbits(64), 5, 7, 0, 0x00000000FFFFFFFF, 0xFFFFFFFF00000000, rng.getrandbits(64), 65537]

def lucas(P, e, n):
    a, b = 2 % n, P % n
    for bit in bin(e)[2:]:
        if bit == '1': a, b = (a * b - P) % n, (b * b - 2) % n
        else: a, b = (a * a - 2) % n, (a * b - P) % n
    return a, b

def hx(x): return format(x, "x")

def main():
    ks = [int(x) for x in sys.argv[1].split(",")]
    for k in ks:
        long_budget = 6 if k >= 128 else (16 if k >= 48 else 10**9)
        used_long = 0
        for name, n in moduli(k):
            short, long = exps(k, n, True)
            lb, wb = limb_bases(), wide_bases(n, k)
            # which exponents: all short ones for small k; a rotating sample otherwise
            sel = short if k <= 16 else rng.sample(short, 3)
            if used_long < long_budget:
                take = long if k <= 16 else rng.sample(long, 2 if k < 128 else 1)
                sel = sel + take; used_long += len(take)
            for i, e in enumerate(sel):
                S = 1 + (i + k + len(name)) % 8
                bl = [lb[(i * 3 + j) % len(lb)] for j in range(S)]
                print("L", k, hx(n), hx(e), S, *map(hx, bl), *[hx(pow(b, e, n)) for b in bl])
                S2 = 1 + (i * 5 + k) % 8
                bw = [wb[(i * 7 + j * 3) % len(wb)] for j in range(S2)]
                print("W", k, hx(n), hx(e), S2, *map(hx, bw), *[hx(pow(b, e, n)) for b in bw])
                P = wb[(i * 11 + 5) % len(wb)]
                v, v1 = lucas(P, e, n)
                print("U", k, hx(n), hx(e), hx(P), hx(v), hx(v1))
                f = sel[(i + 1) % len(sel)]
                print("B", k, hx(n), hx(f), hx(P), hx(e), hx(pow(2, f, n)), hx(v), hx(v1))
        # all eight stream counts once, full-length exponent, random modulus
        n = rng.getrandbits(64 * k) | (1 << (64 * k - 1)) | 1
        e = (n - 1) // 2 if k < 128 else (rng.getrandbits(256) | 1)
        for S in range(1, 9):
            bl = [rng.getrandbits(64) | 1 for _ in range(S)]
            print("L", k, hx(n), hx(e), S, *map(hx, bl), *[hx(pow(b, e, n)) for b in bl])
            bw = [rng.randrange(2, n) for _ in range(S)]
            print("W", k, hx(n), hx(e), S, *map(hx, bw), *[hx(pow(b, e, n)) for b in bw])

main()
