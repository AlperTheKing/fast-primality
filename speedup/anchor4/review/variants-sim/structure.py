#!/usr/bin/env python3
"""Small-prime structure of n-1 and n+1 for the timing inputs, computed independently of a4.c.

For every input n (assumed prime) and every prime q <= 4*B (B = bound of the program,
bits^2/48 clamped to [2048, 2^20]) dividing n-1 or n+1 this records

  * the valuation v,
  * whether the anchor at q survives ("kept") for several fixed elements:
      scalar side:  base^((n-1)/q) != 1   for base = a (least prime non-residue),
                    base = Norm(t+X) = t^2-c for the first two admissible t,
                    base = second fixed base (V2),
      torus side:   u0^((n+1)/q) != 1     for u0 = conj(t+X)/(t+X), first two admissible t.

Torus powers are computed with Lucas sequences: for u of norm one with trace P = u + 1/u,
u^m = 1 (n prime) iff V_m(P) = 2.

Usage: structure.py BITS   -> writes structure_BITS.json next to this script
"""
import json, math, os, sys
sys.set_int_max_str_digits(0)

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "..", "data")


def primes_upto(bound):
    sieve = bytearray([1]) * (bound + 1)
    sieve[0:2] = b"\x00\x00"
    for i in range(2, math.isqrt(bound) + 1):
        if sieve[i]:
            sieve[i * i :: i] = bytearray(len(range(i * i, bound + 1, i)))
    return [i for i in range(bound + 1) if sieve[i]]


def jacobi(a, n):
    a %= n
    result = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                result = -result
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            result = -result
        a %= n
    return result if n == 1 else 0


def anchor_bound(bits):
    b = bits * bits / 48.0
    b = max(b, 2048.0)
    b = min(b, 1048576.0)
    return int(b)


def valuation(m, q):
    v = 0
    while m % q == 0:
        m //= q
        v += 1
    return v


def lucas_v(P, m, n):
    """V_m(P, 1) mod n, m >= 0 (V_0 = 2, V_1 = P)."""
    if m == 0:
        return 2 % n
    vl, vh = 2 % n, P % n          # V_0, V_1
    for bit in bin(m)[2:]:
        if bit == "1":
            vl = (vl * vh - P) % n
            vh = (vh * vh - 2) % n
        else:
            vh = (vl * vh - P) % n
            vl = (vl * vl - 2) % n
    return vl


def scalar_kept(n, base, hits):
    """{q: kept} for odd q; kept iff base^((n-1)/q) != 1.  One long power, then short ones."""
    F = 1
    for q, v in hits:
        F *= q ** v
    w = pow(base, (n - 1) // F, n)
    out = {}
    for q, v in hits:
        g = pow(w, F // q ** v, n)          # base^((n-1)/q^v)
        x = pow(g, q ** (v - 1), n)         # base^((n-1)/q)
        assert pow(x, q, n) == 1, "input is not prime?"
        if q == 2:
            out[q] = (x == n - 1)
        else:
            out[q] = (x != 1)
    return out


def torus_kept(n, c, t, hits):
    """{q: kept} for u0 = conj(z0)/z0, z0 = t + X.  trace(u0) = 2 (t^2 + c) / (t^2 - c)."""
    nz = (t * t - c) % n
    P = 2 * (t * t + c) * pow(nz, -1, n) % n
    F = 1
    for q, v in hits:
        F *= q ** v
    Vm = lucas_v(P, (n + 1) // F, n)
    out = {}
    for q, v in hits:
        g = lucas_v(Vm, F // q ** v, n)      # trace of u0^((n+1)/q^v)
        x = lucas_v(g, q ** (v - 1), n)      # trace of u0^((n+1)/q)
        assert lucas_v(x, q, n) == 2, "input is not prime?"
        if q == 2:
            out[q] = (x == n - 2)            # u = -1  <=>  trace = -2
        else:
            out[q] = (x != 2)
    return out


def main():
    bits = int(sys.argv[1])
    nums = [int(l) for l in open(os.path.join(DATA, f"random_{bits}.txt")) if l.strip()]
    B = anchor_bound(bits)
    BIG = 4 * B
    primes = primes_upto(max(BIG, 4096))
    small = [p for p in primes if p < 4096]
    out = []
    for idx, n in enumerate(nums):
        assert n.bit_length() == bits and n % 2 == 1
        hm = [(2, valuation(n - 1, 2))]
        hp = [(2, valuation(n + 1, 2))] if n % 4 == 3 else []
        for p in primes:
            if p == 2 or p > BIG:
                continue
            s = n % p
            assert s != 0
            if s == 1:
                hm.append((p, valuation(n - 1, p)))
            elif s == p - 1:
                hp.append((p, valuation(n + 1, p)))
        a = next(p for p in small if jacobi(p, n) == -1)
        c = -1 if n % 4 == 3 else (2 if n % 8 == 5 else a)
        ts = []
        for tt in range(1, 4096):
            if jacobi(tt * tt - c, n) == -1:
                ts.append(tt)
                if len(ts) == 2:
                    break
        rec = {"idx": idx, "bits": bits, "B": B, "n_mod_8": n % 8, "a": a, "c": c, "ts": ts,
               "hm": hm, "hp": hp}
        # scalar side (memoized per base: several of the bases below often coincide)
        memo = {}

        def scalar_kept_m(base):
            base %= n
            if base not in memo:
                memo[base] = scalar_kept(n, base, hm)
            return memo[base]

        rec["keep_a"] = scalar_kept_m(a)
        base2 = 2 if a != 2 else 3                     # second fixed base after base a
        rec["a2"] = base2
        rec["keep_a2"] = scalar_kept_m(base2)
        rec["keep_norm"] = []
        rec["keep_torus"] = []
        rec["norm_base2"] = []
        rec["keep_norm2"] = []
        for tt in ts:
            nz = (tt * tt - c) % n
            rec["keep_norm"].append(scalar_kept_m(nz))
            rec["keep_torus"].append(torus_kept(n, c, tt, hp) if hp else {})
            # second fixed base after the ring chain: least prime not dividing t^2 - c
            small_nz = tt * tt - c
            b2 = next(p for p in small if small_nz % p != 0)
            rec["norm_base2"].append(b2)
            rec["keep_norm2"].append(scalar_kept_m(b2))
        out.append(rec)
        print(f"\r{bits}: {idx + 1}/{len(nums)}", end="", file=sys.stderr, flush=True)
    print(file=sys.stderr)
    # json: dict keys become strings
    with open(os.path.join(HERE, f"structure_{bits}.json"), "w") as f:
        json.dump(out, f)


if __name__ == "__main__":
    main()
