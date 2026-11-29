#!/usr/bin/env python3
"""Reviewer's input generator for the exponent check (independent of ref/*.py).

usage: gen_inputs.py main|bare|extra  -> inputs_<phase>.txt, one line per input, "tag n".  Tags:
  rp   random prime (own Miller-Rabin), all classes mod 8
  rc   random odd integer without prime factor below 2000 (kept whatever it is)
  sm   prime n = k * (product of small prime powers) + 1   (smooth n-1: many scalar anchors)
  sp   prime n = k * (product of small prime powers) - 1   (smooth n+1: many torus anchors)
  p2m  prime n = k * 2^e + 1 with large e                  (2-part cap, big prime powers)
  p2p  prime n = k * 2^e - 1 with large e
  bare prime with n-1 = 2 * m, n+1 = 4 * m', m and m' free of primes below the anchor bound
       (anchors too small: fallback branch)
  bm   prime with n-1 = 2 * m, m free of small primes (fallback under -S)
  mer  Mersenne primes
"""
import random, sys

sys.set_int_max_str_digits(0)
rnd = random.Random(20261128)

def small_primes(lim):
    s = bytearray([1]) * (lim + 1)
    s[0:2] = b"\0\0"
    for i in range(2, int(lim ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(lim + 1) if s[i]]

SP = small_primes(100000)
SP2000 = [p for p in SP if p < 2000]

def mr(n, rounds=24):
    """Own Miller-Rabin: fixed bases 2..37 plus `rounds` random bases."""
    if n < 2:
        return False
    for p in SP[:60]:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    bases = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37] + [rnd.randrange(2, n - 1) for _ in range(rounds)]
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

def no_small(n, lim=2000):
    for p in SP:
        if p >= lim:
            break
        if n % p == 0:
            return False
    return True

def rand_prime(bits, cls8):
    while True:
        n = rnd.getrandbits(bits) | (1 << (bits - 1))
        n = (n & ~7) | cls8
        if n.bit_length() != bits or not no_small(n):
            continue
        if mr(n):
            return n

def rand_rough(bits, cls8):
    while True:
        n = rnd.getrandbits(bits) | (1 << (bits - 1))
        n = (n & ~7) | cls8
        if n.bit_length() == bits and no_small(n):
            return n

def smooth_side(bits, sign, nprimes, maxexp):
    """prime n = k*M + sign... with M a product of random small prime powers"""
    while True:
        M = 2 ** rnd.randint(1, 6)
        pool = rnd.sample(SP[1:400], nprimes)
        for q in pool:
            M *= q ** rnd.randint(1, maxexp)
            if M.bit_length() > bits - 8:
                break
        if M.bit_length() > bits - 4:
            continue
        for _ in range(4000):
            kb = bits - M.bit_length()
            k = rnd.getrandbits(kb + 1) | 1
            n = k * M + (1 if sign > 0 else -1)
            if n.bit_length() != bits or not no_small(n):
                continue
            if mr(n):
                return n

def pow2_side(bits, sign, e):
    while True:
        k = rnd.getrandbits(bits - e) | (1 << (bits - e - 1)) | 1
        n = (k << e) + (1 if sign > 0 else -1)
        if n.bit_length() != bits or not no_small(n):
            continue
        if mr(n):
            return n

def bare(bits, bound, both):
    """prime n, n = 3 mod 8, n mod q not in {0, 1} (and not q-1 when both) for odd q <= bound"""
    qs = [q for q in SP if 2 < q <= bound]
    while True:
        n = rnd.getrandbits(bits) | (1 << (bits - 1))
        n = (n & ~7) | 3
        res = [n % q for q in qs]
        for step in range(200000):
            ok = True
            for i, q in enumerate(qs):
                r = res[i]
                if r == 0 or r == 1 or (both and q != 3 and r == q - 1):
                    ok = False
                    break
            if ok and n.bit_length() == bits and mr(n):
                return n
            n += 8
            for i, q in enumerate(qs):
                res[i] = (res[i] + 8) % q

def anchor_bound(bits):
    b = bits * bits / 48.0
    return int(min(max(b, 2048), 1048576))

phase = sys.argv[1] if len(sys.argv) > 1 else "main"
f = open("inputs_%s.txt" % phase, "w")
count = 0

def emit(tag, n):
    global count
    f.write("%s %d\n" % (tag, n))
    f.flush()
    count += 1

if phase == "main":
    SIZES = [64, 80, 96, 128, 160, 192, 256, 320, 384, 512, 768, 1024, 1536, 2048]
    for bits in SIZES:
        reps = 3 if bits <= 1024 else 2
        for cls8 in (1, 3, 5, 7):
            for _ in range(reps):
                emit("rp", rand_prime(bits, cls8))
            for _ in range(2):
                emit("rc", rand_rough(bits, cls8))
        sys.stderr.write("random %d done\n" % bits)
    for bits in (64, 96, 128, 192, 256, 384, 512, 768, 1024, 1536, 2048):
        for _ in range(3):
            emit("sm", smooth_side(bits, +1, rnd.randint(3, 60), 3))
            emit("sp", smooth_side(bits, -1, rnd.randint(3, 60), 3))
        sys.stderr.write("smooth %d done\n" % bits)
    for bits, e in ((64, 20), (96, 40), (128, 70), (256, 17), (256, 100), (512, 64), (512, 300), (1024, 500), (2048, 66)):
        emit("p2m", pow2_side(bits, +1, e))
        emit("p2p", pow2_side(bits, -1, e))
    sys.stderr.write("pow2 done\n")
    for e in (61, 89, 107, 127, 521, 607, 1279):
        emit("mer", 2 ** e - 1)
elif phase == "bare":
    rnd.seed(777)
    for bits in (64, 96, 128, 160, 192, 256, 300):
        for _ in range(3):
            emit("bare", bare(bits, anchor_bound(bits), True))
        for _ in range(2):
            emit("bm", bare(bits, anchor_bound(bits), False))
        sys.stderr.write("bare %d done\n" % bits)
elif phase == "extra":
    rnd.seed(4711)
    for _ in range(110):
        bits = rnd.randint(64, 700)
        emit("rp", rand_prime(bits, rnd.choice((1, 3, 5, 7))))
    for _ in range(30):
        bits = rnd.randint(64, 2048)
        emit("rc", rand_rough(bits, rnd.choice((1, 3, 5, 7))))
    # every small odd prime up to 97 dividing n-1 (more than 48 hits is impossible below
    # the bound only for large n; these exercise long anchor lists)
    for bits in (700, 1100, 2048):
        M = 2
        for q in SP[1:70]:
            M *= q
        while True:
            k = rnd.getrandbits(bits - M.bit_length()) | 1
            n = k * M + 1
            if n.bit_length() == bits and mr(n):
                emit("many", n)
                break
        while True:
            k = rnd.getrandbits(bits - M.bit_length()) | 1
            n = k * M - 1
            if n.bit_length() == bits and mr(n):
                emit("many", n)
                break
    sys.stderr.write("extra done\n")
f.close()
print(count, "inputs")
