#!/usr/bin/env python3
"""Task (b): constructed composites from 20 to 2048 bits.

Every output number is a product of at least two integers > 1 (composite by
construction); the factors are strong probable primes (Miller-Rabin, 16 bases; for
factors below 3.3e24 the first 13 prime bases, which is a proof).  Output lines:
    family  bits  n  # note (factor structure)
Deterministic for a given seed.

usage: gen_composites.py [seed] > constructed.txt
"""
import random, sys
from math import gcd, prod

sys.set_int_max_str_digits(0)
rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 20261128)

SMALL = [p for p in range(2, 20000) if all(p % q for q in range(2, int(p ** 0.5) + 1))]
BASES13 = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41]


def is_prime(n, extra=16):
    if n < 2:
        return False
    for p in SMALL[:60]:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    bases = BASES13 if n < 3317044064679887385961981 else BASES13 + [rng.randrange(2, n - 1) for _ in range(extra)]
    for a in bases:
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


def find_forms(forms, bits_m, mod=1, res=0, tries=40, J=1 << 21, need=1, pred=None):
    """find m (about bits_m bits, m = res mod `mod`) with a*m + b prime for every (a, b) in forms.
    CRT preselection for the primes below 50, a sieve with the primes below 20000, then MR."""
    out = []
    for _ in range(tries):
        step, r = mod, res % mod
        for s in SMALL[:15]:
            if step % s == 0:
                continue
            bad = {(-b * pow(a, -1, s)) % s for a, b in forms if a % s}
            if any(a % s == 0 and b % s == 0 for a, b in forms):
                return out
            good = [x for x in range(s) if x not in bad]
            if not good:
                return out
            if step.bit_length() + s.bit_length() + 6 < bits_m:
                x = rng.choice(good)
                # CRT: r' = r mod step, r' = x mod s
                r = r + step * ((x - r) * pow(step, -1, s) % s)
                step *= s
        lo = 1 << (bits_m - 1)
        span = max(1, ((1 << bits_m) - lo) // step)
        j0 = rng.randrange(span)
        base = lo + (-lo + r) % step + step * j0
        Jn = min(J, max(1, span - j0))
        sieve = bytearray(Jn)
        for s in SMALL:
            if step % s == 0:
                # the residue of every candidate mod s is fixed: check it once
                if any((a * base + b) % s == 0 and a * base + b != s for a, b in forms):
                    sieve = None
                    break
                continue
            inv = pow(step, -1, s)
            for a, b in forms:
                if a % s == 0:
                    continue
                # a (base + step j) + b = 0 mod s
                j = (-(a * base + b) * pow(a, -1, s) * inv) % s
                if j < Jn:
                    sieve[j::s] = b"\x01" * len(range(j, Jn, s))
        if sieve is None:
            continue
        for j in range(Jn):
            if sieve[j]:
                continue
            m = base + step * j
            if all(pow(2, a * m + b - 1, a * m + b) == 1 for a, b in forms) and all(is_prime(a * m + b) for a, b in forms):
                if pred is None or pred(m):
                    out.append(m)
                    if len(out) >= need:
                        return out
    return out


def rand_prime(bits, mod=1, res=1):
    """random prime of `bits` bits with p = res mod `mod`"""
    m = find_forms([(mod, res)], max(2, bits - mod.bit_length() + 1), tries=200, J=1 << 16) if mod > 1 else None
    if mod > 1:
        if m:
            return mod * m[0] + res
        raise RuntimeError("no prime")
    while True:
        p = rng.getrandbits(bits) | (1 << (bits - 1)) | 1
        if is_prime(p):
            return p


def smooth(bits, two=1, primes=(3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97,
                                 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181)):
    """a smooth number of about `bits` bits: 2^two times distinct odd primes (random subset)"""
    d = 1 << two
    ps = list(primes)
    rng.shuffle(ps)
    for p in ps:
        if (d * p).bit_length() > bits:
            continue
        d *= p
    return d


rows = []


def emit(family, n, note):
    rows.append((family, n.bit_length(), n, note))


SIZES = [20, 24, 32, 40, 48, 64, 96, 128, 192, 256, 384, 512, 768, 1024, 1536, 2048]

# ---- 1. products of m primes, all 1 mod a smooth d (anchors exist on the n-1 side)
for bits in SIZES:
    for m in (2, 3, 4, 5, 6):
        pb = bits // m
        if pb < 5:
            continue
        for rep in range(2):
            for attempt in range(20):
                d = smooth(max(2, min(pb - 3, pb * 2 // 3, 60)), two=rng.choice([1, 2, 3]))
                try:
                    ps = sorted({rand_prime(pb, d, 1) for _ in range(m)})
                except RuntimeError:
                    continue
                if len(ps) == m:
                    break
            else:
                continue
            emit(f"smooth1mod_d_{m}", prod(ps), f"{m} primes = 1 mod d={d}")

# ---- 2. n = p q, q - 1 = k (p - 1): (g+1)(2g+1) = p(2p-1), p(4p-3), other even and odd k
for bits in SIZES:
    pb = bits // 2
    for k in (2, 4, 6, 8, 3, 5, 12, 16, 30):
        ms = find_forms([(1, 0), (k, 1 - k)], pb - k.bit_length() // 2, need=2 if bits <= 256 else 1)
        for p in ms:
            emit(f"p_times_k(p-1)+1_k{k}", p * (k * (p - 1) + 1), f"p={p} k={k}")
    # the same with p - 1 = 2^s * smooth * prime, so that several anchors exist
    for k in (2, 4):
        if pb < 14:
            continue
        d = smooth(min(pb - 6, 40), two=rng.choice([1, 2, 4]))
        ms = find_forms([(d, 1), (k * d, 1)], pb - d.bit_length() + 1, need=2 if bits <= 256 else 1)
        for t in ms:
            p = d * t + 1
            emit(f"p_times_k(p-1)+1_smooth_k{k}", p * (k * (p - 1) + 1), f"p={p} k={k} d={d}")

# ---- 3. Chernick forms (6m+1)(12m+1)(18m+1) and extensions with 36m+1, 72m+1, 144m+1
CH = [6, 12, 18, 36, 72, 144]
for bits in SIZES:
    for kf in (3, 4, 5, 6):
        if bits > {3: 2048, 4: 2048, 5: 1024, 6: 768}[kf]:
            continue
        mb = (bits - sum(c.bit_length() for c in CH[:kf])) // kf + 1
        if mb < 2:
            continue
        mod = 1 if kf <= 4 else 1 << (kf - 4)
        ms = find_forms([(c, 1) for c in CH[:kf]], mb, mod=mod, res=0, tries=60, J=1 << 22)
        for m in ms[:1]:
            ps = [c * m + 1 for c in CH[:kf]]
            n = prod(ps)
            assert all((n - 1) % (p - 1) == 0 for p in ps), "not Carmichael"
            emit(f"chernick_{kf}", n, f"m={m}")

# ---- 4. three-prime Carmichael numbers (a t + 1)(b t + 1)(c t + 1) with a, b, c odd:
#         every v_2(p - 1) equals v_2(n - 1); with t = 2 mod 4 every factor is 3 mod 4
def abc_class(a, b, c):
    M = a * b * c
    # t = -(b + c)/(b c) mod a, and cyclically
    t = 0
    mod = 1
    for x, y, z in ((a, b, c), (b, c, a), (c, a, b)):
        if x == 1:
            continue
        r = (-(y + z) * pow(y * z, -1, x)) % x
        t = t + mod * ((r - t) * pow(mod, -1, x) % x)
        mod *= x
    return t % M, M


for bits in SIZES:
    for (a, b, c) in ((1, 3, 5), (1, 3, 7), (1, 5, 7), (3, 5, 7), (1, 5, 9), (1, 7, 13), (5, 7, 9)):
        t0, M = abc_class(a, b, c)
        tb = (bits - (a * b * c).bit_length()) // 3 + 1
        if tb < 4:
            continue
        for variant in ("3mod4", "smooth"):
            if variant == "3mod4":
                mod, res = 4 * M, None
                # t = t0 mod M and t = 2 mod 4
                res = t0 + M * ((2 - t0) * pow(M, -1, 4) % 4)
            else:
                d = smooth(max(3, min(tb - 4, 36)), two=rng.choice([1, 2, 3]), primes=[p for p in (11, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61) if (a * b * c * (a + b + c)) % p])
                mod = M * d
                res = t0 + M * ((0 - t0) * pow(M, -1, d) % d)
            if mod.bit_length() >= tb:
                continue
            ms = find_forms([(a, 1), (b, 1), (c, 1)], tb - mod.bit_length() + 1 if False else tb, mod=mod, res=res, tries=30)
            for t in ms[:1]:
                ps = [a * t + 1, b * t + 1, c * t + 1]
                n = prod(ps)
                assert all((n - 1) % (p - 1) == 0 for p in ps), "not Carmichael"
                emit(f"carmichael3_{variant}", n, f"(a,b,c)=({a},{b},{c}) t={t}")

# ---- 5. Lucas-Carmichael type (a t - 1)(b t - 1)(c t - 1): p + 1 | n + 1 (structure on the n+1 side)
def abc_class_plus(a, b, c):
    M = a * b * c
    t = 0
    mod = 1
    for x, y, z in ((a, b, c), (b, c, a), (c, a, b)):
        if x == 1:
            continue
        r = ((y + z) * pow(y * z, -1, x)) % x
        t = t + mod * ((r - t) * pow(mod, -1, x) % x)
        mod *= x
    return t % M, M


for bits in SIZES:
    for (a, b, c) in ((1, 3, 5), (1, 3, 7), (1, 5, 7), (3, 5, 7)):
        t0, M = abc_class_plus(a, b, c)
        tb = (bits - (a * b * c).bit_length()) // 3 + 1
        if tb < 5:
            continue
        mod = 4 * M
        res = t0 + M * ((0 - t0) * pow(M, -1, 4) % 4)      # t = 0 mod 4: every factor is 3 mod 4
        if mod.bit_length() >= tb:
            continue
        ms = find_forms([(a, -1), (b, -1), (c, -1)], tb, mod=mod, res=res, tries=30)
        for t in ms[:1]:
            ps = [a * t - 1, b * t - 1, c * t - 1]
            n = prod(ps)
            assert all((n + 1) % (p + 1) == 0 for p in ps), "not Lucas-Carmichael"
            emit("lucas_carmichael3", n, f"(a,b,c)=({a},{b},{c}) t={t}")

# ---- 6. both sides: n = p q with p = -1 mod d' and = 1 mod d, q = 1 mod d d'; twin products p(p+2);
#         q = p + 2 k d  (close primes sharing p-1 and p+1 structure)
for bits in SIZES:
    pb = bits // 2
    if pb >= 12:
        d = smooth(min(pb // 3, 30), two=rng.choice([1, 2]))
        dp = smooth(min(pb // 3, 30), two=0, primes=[p for p in (3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37) if d % p])
        if gcd(d, dp) == 1:
            M = d * dp
            # p = 1 mod d, p = -1 mod dp
            rp = 1 + d * ((-2) * pow(d, -1, dp) % dp)
            try:
                p = rand_prime(pb, M, rp % M)
                q = rand_prime(pb, M, 1)
                q2 = rand_prime(pb, M, rp % M)
                emit("both_sides_pq", p * q, f"p=1 mod {d}, p=-1 mod {dp}, q=1 mod {M}")
                emit("both_sides_pq", p * q2, f"p,q=1 mod {d} and -1 mod {dp}")
                q3 = rand_prime(pb, M, rp % M)
                emit("both_sides_pqr", p * q2 * q3, f"p,q,r=1 mod {d} and -1 mod {dp}")
            except RuntimeError:
                pass
    ms = find_forms([(1, 0), (1, 2)], pb, need=2 if bits <= 256 else 1)
    for p in ms:
        emit("twin_product", p * (p + 2), f"p={p}")

# ---- 7. prime powers and p^2 q
for bits in SIZES:
    for e in (2, 3, 5):
        pb = bits // e
        if pb < 4:
            continue
        for rep in range(2):
            p = rand_prime(pb)
            emit(f"prime_power_{e}", p ** e, f"p={p}")
    pb = bits // 3
    if pb >= 4:
        for rep in range(2):
            p, q = rand_prime(pb), rand_prime(bits - 2 * pb)
            emit("p2q", p * p * q, f"p={p} q={q}")
        # p^2 q with q = 1 mod p (shared structure)
        if pb >= 8:
            p = rand_prime(pb)
            try:
                q = rand_prime(bits - 2 * pb, 2 * p * (p - 1), 1)
                emit("p2q_q=1modp(p-1)", p * p * q, f"p={p} q={q}")
            except RuntimeError:
                pass

# ---- 8. n - 1 = 2^e * small and n + 1 = 2^e * small (composite values)
for bits in SIZES:
    for sign in (1, -1):
        found = 0
        for small in range(3, 4000, 2):
            e = bits - small.bit_length()
            if e < 3:
                break
            n = small * (1 << e) + sign
            if n.bit_length() == bits and not is_prime(n):
                emit("n-1=2^e*small" if sign == 1 else "n+1=2^e*small", n, f"{small}*2^{e}{'+' if sign == 1 else '-'}1")
                found += 1
                if found == 4:
                    break
    # products of two Proth-like primes: every factor 1 mod 2^e, e large
    pb = bits // 2
    e = max(2, pb - 8)
    ps = []
    for small in range(1, 20000, 2):
        p = small * (1 << e) + 1
        if is_prime(p):
            ps.append(p)
        if len(ps) == 3:
            break
    if len(ps) == 3:
        emit("proth_product", ps[0] * ps[1], f"factors = 1 mod 2^{e}")
        emit("proth_product", ps[0] * ps[1] * ps[2], f"factors = 1 mod 2^{e}")
        # one factor with a larger power of two (Euler condition can hold at both)
    ps2 = []
    for small in range(1, 40000, 2):
        p = small * (1 << (e + 1)) + 1
        if is_prime(p):
            ps2.append(p)
            break
    if ps and ps2:
        emit("proth_product_mixed", ps[0] * ps2[0], f"p=1+odd*2^{e}, q=1 mod 2^{e+1}")
    # Mersenne-like side: factors -1 mod 2^e
    ms = []
    for small in range(1, 20000, 2):
        p = small * (1 << e) - 1
        if is_prime(p):
            ms.append(p)
        if len(ms) == 3:
            break
    if len(ms) == 3:
        emit("minus_one_mod_2^e_product", ms[0] * ms[1] * ms[2], f"factors = -1 mod 2^{e}")
        emit("minus_one_mod_2^e_product", ms[0] * ms[1], f"factors = -1 mod 2^{e}")

for fam, bits, n, note in rows:
    print(fam, bits, n, "#", note)
