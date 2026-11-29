#!/usr/bin/env python3
"""
gen_inputs.py -- deterministic generator of the Step B inputs.

Writes  inputs_stepB.txt  with one line per input:   <tag> <class> <n>
  class P = prime (by own Miller-Rabin, 40 random bases after a base-2 pass)
  class C = composite (odd, no prime factor < 2^20, composite by own Miller-Rabin
            or by construction)
Tags:
  rand-<bits>-<P|C>-<1|3>   random inputs, n = 1 or 3 mod 4            (25 per cell, 600 total)
  s1-...   primes  n = k*M + 1, M with many small prime factors        (25)
  s2-...   primes  n = k*M - 1                                         (25)
  s3-...   primes  n = 1 mod M1 and n = -1 mod M2                      (20)
  s4-...   special primes (Mersenne, Proth, Riesel, >= 48 small primes in n-1 or n+1)  (15)
  s5-...   composites with smooth n-1 or n+1 (Chernick Carmichael, p(2p-1), twin products, ...) (15)
"""
import sys, random, math
import a4_indep as A

sys.set_int_max_str_digits(0)
rnd = random.Random(0xA4A4A4)
SMALL = A.primes_upto(1 << 20)
SMALL2000 = [p for p in SMALL if p < 2000]


def has_small_factor(n, plist=SMALL):
    for p in plist:
        if n % p == 0:
            return n != p
    return False


def is_prime(n):
    if n < 2:
        return False
    for p in SMALL2000:
        if n % p == 0:
            return n == p
    if pow(2, n - 1, n) != 1:
        return False
    return A.miller_rabin(n, 40, rnd)


def random_prime(bits, mod4):
    while True:
        n = rnd.getrandbits(bits) | (1 << (bits - 1)) | 1
        n = n - (n % 4) + mod4
        if n.bit_length() != bits:
            continue
        if is_prime(n):
            return n


def random_rough_composite(bits, mod4):
    while True:
        n = rnd.getrandbits(bits) | (1 << (bits - 1)) | 1
        n = n - (n % 4) + mod4
        if n.bit_length() != bits:
            continue
        if has_small_factor(n):
            continue
        if is_prime(n):
            continue
        return n


def smooth_modulus(nprimes, maxexp=3, start=0, skip2=False):
    """product of nprimes consecutive small primes with random exponents"""
    M = 1
    ps = SMALL[start:start + nprimes]
    for p in ps:
        if p == 2 and skip2:
            continue
        e = rnd.randrange(1, maxexp + 1)
        if p == 2:
            e = rnd.randrange(1, 12)
        M *= p ** e
    return M


def prime_in_progression(bits, M, r):
    """prime n = r mod M with exactly `bits` bits (M < 2^(bits-8))"""
    assert M.bit_length() < bits - 8, (M.bit_length(), bits)
    lo = (1 << (bits - 1)) // M + 1
    hi = ((1 << bits) - 1) // M - 1
    while True:
        k = rnd.randrange(lo, hi)
        n = k * M + r
        if n.bit_length() != bits or n % 2 == 0:
            continue
        if is_prime(n):
            return n


def crt(r1, m1, r2, m2):
    assert math.gcd(m1, m2) == 1
    t = (r2 - r1) * pow(m1, -1, m2) % m2
    return r1 + m1 * t, m1 * m2


def main():
    out = []

    # ---- 600 random inputs
    for bits in (64, 128, 256, 512, 1024, 2048):
        for cls in ("P", "C"):
            for mod4 in (1, 3):
                for i in range(25):
                    n = random_prime(bits, mod4) if cls == "P" else random_rough_composite(bits, mod4)
                    out.append(("rand-%d-%s-%d" % (bits, cls, mod4), cls, n))
        print("random %d bits done" % bits, file=sys.stderr)

    # ---- s1 / s2: primes with smooth n-1 or n+1
    shapes = [(128, 8), (128, 14), (256, 10), (256, 25), (256, 36), (512, 12), (512, 30), (512, 48),
              (512, 60), (512, 70), (1024, 15), (1024, 40), (1024, 55), (1024, 80), (1024, 110),
              (2048, 20), (2048, 50), (2048, 64), (2048, 100), (2048, 160),
              (192, 20), (384, 40), (768, 60), (1536, 90), (96, 9)]
    for sign, tag in ((1, "s1"), (-1, "s2")):
        for bits, npr in shapes:
            while True:
                M = smooth_modulus(npr, maxexp=2 if npr > 30 else 3)
                if M.bit_length() < bits - 10:
                    break
                npr -= 1
            n = prime_in_progression(bits, M, sign % M)
            out.append(("%s-%d-%d" % (tag, bits, npr), "P", n))
        print(tag, "done", file=sys.stderr)

    # ---- s3: both sides smooth: n = 1 mod M1, n = -1 mod M2
    for i, bits in enumerate([128, 128, 256, 256, 256, 512, 512, 512, 512, 1024, 1024, 1024, 1024,
                              2048, 2048, 2048, 384, 768, 1536, 192]):
        npr = max(6, min(90, bits // 14))
        idx = list(range(1, npr))
        rnd.shuffle(idx)
        half = len(idx) // 2
        M1, M2 = 1, 1
        for j in idx[:half]:
            M1 *= SMALL[j] ** rnd.randrange(1, 3)
        for j in idx[half:]:
            M2 *= SMALL[j] ** rnd.randrange(1, 3)
        two = 1 << rnd.randrange(2, 20)
        if i % 2 == 0:
            M1 *= two            # n = 1 mod 4
        else:
            M2 *= two            # n = 3 mod 4
        r, M = crt(1, M1, M2 - 1, M2)
        n = prime_in_progression(bits, M, r)
        out.append(("s3-%d-%s" % (bits, "1mod4" if i % 2 == 0 else "3mod4"), "P", n))
    print("s3 done", file=sys.stderr)

    # ---- s4: special primes
    for e in (127, 521, 607, 1279, 2203):
        out.append(("s4-mersenne-%d" % e, "P", (1 << e) - 1))
    for m in (100, 400, 1000):                       # Proth  k*2^m + 1
        k = 1
        while True:
            k += 2
            n = k * (1 << m) + 1
            if is_prime(n):
                break
        out.append(("s4-proth-%d" % m, "P", n))
    for m in (120, 500, 1500):                       # Riesel k*2^m - 1
        k = 1
        while True:
            k += 2
            n = k * (1 << m) - 1
            if is_prime(n):
                break
        out.append(("s4-riesel-%d" % m, "P", n))
    # n-1 (resp. n+1) divisible by the first 70 primes: more than 48 hits on one side
    M70 = 1
    for p in SMALL[:70]:
        M70 *= p
    out.append(("s4-70primes-minus-1024", "P", prime_in_progression(1024, M70, 1)))
    out.append(("s4-70primes-plus-1024", "P", prime_in_progression(1024, M70, M70 - 1)))
    # squares of primes on the smooth side with high powers: 3^40 * 5^20 * 7^10 | n-1
    Mhp = 3 ** 40 * 5 ** 20 * 7 ** 10 * 2 ** 30
    out.append(("s4-highpowers-minus-512", "P", prime_in_progression(512, Mhp, 1)))
    out.append(("s4-highpowers-plus-512", "P", prime_in_progression(512, Mhp, Mhp - 1)))
    print("s4 done", file=sys.stderr)

    # ---- s5: composites built to get as far as possible
    def chernick(bits):
        # (6k+1)(12k+1)(18k+1) Carmichael, k = smooth * random
        kb = (bits - 10) // 3
        while True:
            s = smooth_modulus(min(12, max(3, kb // 8)), maxexp=1)
            if s.bit_length() >= kb - 4:
                s = 6
            k = s * rnd.getrandbits(kb - s.bit_length())
            if k == 0:
                continue
            p, q, r = 6 * k + 1, 12 * k + 1, 18 * k + 1
            if is_prime(p) and is_prime(q) and is_prime(r):
                return p * q * r
    for bits in (96, 128, 192, 256, 384):
        out.append(("s5-chernick-%d" % bits, "C", chernick(bits)))

    def p_2p1(bits):
        # n = p(2p-1): p-1 | n-1, half of the bases are Fermat liars
        hb = bits // 2
        while True:
            s = smooth_modulus(min(10, max(3, hb // 10)), maxexp=1)
            p = s * rnd.getrandbits(max(2, hb - s.bit_length())) + 1
            if p > 1 << 21 and is_prime(p) and is_prime(2 * p - 1):
                return p * (2 * p - 1)
    for bits in (64, 128, 256, 512):
        out.append(("s5-p(2p-1)-%d" % bits, "C", p_2p1(bits)))

    def twin(bits):
        # n = p(p+2), n+1 = (p+1)^2
        hb = bits // 2
        while True:
            s = smooth_modulus(min(10, max(3, hb // 10)), maxexp=1)
            p = 6 * s * rnd.getrandbits(max(2, hb - s.bit_length() - 3)) - 1
            if p > 1 << 21 and is_prime(p) and is_prime(p + 2):
                return p * (p + 2)
    for bits in (64, 128, 256):
        out.append(("s5-twin-%d" % bits, "C", twin(bits)))

    def pq_frob(bits):
        # n = p*q with q = j(p+1)+1 : p+1 | n+1 and q-1 | (p+1)*j
        hb = bits // 2
        while True:
            s = smooth_modulus(min(8, max(3, hb // 12)), maxexp=1)
            p = 2 * s * rnd.getrandbits(max(2, hb - s.bit_length() - 2)) - 1
            if p < 1 << 21 or not is_prime(p):
                continue
            for j in range(2, 400, 2):
                q = j * (p + 1) + 1
                if is_prime(q):
                    return p * q
    for bits in (72, 128, 256):
        out.append(("s5-pq-frob-%d" % bits, "C", pq_frob(bits)))
    print("s5 done", file=sys.stderr)

    with open("inputs_stepB.txt", "w") as f:
        for tag, cls, n in out:
            f.write("%s %s %d\n" % (tag, cls, n))
    print("wrote %d inputs" % len(out), file=sys.stderr)


if __name__ == "__main__":
    main()
