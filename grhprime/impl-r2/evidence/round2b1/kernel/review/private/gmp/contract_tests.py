#!/usr/bin/env python3
"""Calling-contract tests of the GMP 6.3.0 entry points used by neon-kernel (17+ limbs).

Oracle: Python integers.  The library is called through ctypes, so nothing here depends on
the kernel or on any GMP mpz code.  Every buffer is allocated with canary limbs on both
sides; a canary change is a contract violation (write outside the documented size).

Usage: contract_tests.py [scale]   (scale multiplies the number of random cases, default 1)
"""
import ctypes, random, sys, time

LIB = "/opt/homebrew/Cellar/gmp/6.3.0/lib/libgmp.dylib"
g = ctypes.CDLL(LIB)
B = 1 << 64
CAN = 0xC0FFEE0DDBA11AD5
PAD = 4
L = ctypes.c_uint64
SZ = ctypes.c_long
P = ctypes.c_void_p

scale = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0
rnd = random.Random(0x6D656469756D31)

def proto(name, res, *args):
    f = getattr(g, name)
    f.restype = res
    f.argtypes = list(args)
    return f

redc_1 = proto("__gmpn_redc_1", L, P, P, P, SZ, L)
redc_2 = proto("__gmpn_redc_2", L, P, P, P, SZ, P)
redc_n = proto("__gmpn_redc_n", None, P, P, P, SZ, P)
binvert = proto("__gmpn_binvert", None, P, P, SZ, P)
binvert_itch = proto("__gmpn_binvert_itch", SZ, SZ)
invert_limb = proto("__gmpn_invert_limb", L, L)
sqr = proto("__gmpn_sqr", None, P, P, SZ)
mul_1 = proto("__gmpn_mul_1", L, P, P, SZ, L)
submul_1 = proto("__gmpn_submul_1", L, P, P, SZ, L)
sub_n = proto("__gmpn_sub_n", L, P, P, P, SZ)
tdiv_qr = proto("__gmpn_tdiv_qr", None, P, P, SZ, P, SZ, P, SZ)
copyi = proto("__gmpn_copyi", None, P, P, SZ)
cmp_ = proto("__gmpn_cmp", ctypes.c_int, P, P, SZ)


class Buf:
    """n limbs with PAD canary limbs before and after."""

    def __init__(self, n, value=None, fill=None):
        self.n = n
        self.arr = (L * (n + 2 * PAD))()
        for i in range(PAD):
            self.arr[i] = CAN
            self.arr[PAD + n + i] = CAN
        if value is not None:
            self.set(value)
        elif fill is not None:
            for i in range(n):
                self.arr[PAD + i] = fill

    @property
    def p(self):
        return ctypes.addressof(self.arr) + 8 * PAD

    def at(self, off):
        return self.p + 8 * off

    def set(self, v, n=None, off=0):
        n = self.n - off if n is None else n
        assert 0 <= v < (1 << (64 * n))
        ctypes.memmove(self.p + 8 * off, v.to_bytes(8 * n, "little"), 8 * n)

    def get(self, n=None, off=0):
        n = self.n - off if n is None else n
        return int.from_bytes(ctypes.string_at(self.p + 8 * off, 8 * n), "little")

    def ok(self):
        return all(self.arr[i] == CAN and self.arr[PAD + self.n + i] == CAN for i in range(PAD))


fails = []
counts = {}

def check(cond, what, **ctx):
    if not cond:
        fails.append((what, {k: (hex(v) if isinstance(v, int) else v) for k, v in ctx.items()}))
        if len(fails) <= 20:
            print("FAIL", what, {k: (hex(v) if isinstance(v, int) else v) for k, v in ctx.items()}, flush=True)

def count(name, k=1):
    counts[name] = counts.get(name, 0) + k


def rand_limbs(n, kind=None):
    """Random n-limb value with edge-biased limb patterns."""
    if n == 0:
        return 0
    kind = rnd.randrange(8) if kind is None else kind
    if kind == 0:
        return (1 << (64 * n)) - 1
    if kind == 1:
        return 0
    if kind == 2:  # runs of 0 / all-ones limbs
        v = 0
        for i in range(n):
            v |= rnd.choice([0, B - 1, B - 1, rnd.getrandbits(64)]) << (64 * i)
        return v
    if kind == 3:  # sparse
        v = 0
        for _ in range(rnd.randrange(1, 4)):
            v |= 1 << rnd.randrange(64 * n)
        return v
    if kind == 4:  # near the top
        return (1 << (64 * n)) - 1 - rnd.getrandbits(rnd.randrange(1, 64 * n))
    return rnd.getrandbits(64 * n)


def rand_modulus(n):
    """Odd n-limb modulus: the shapes the kernel produces as working modulus M, plus
    arbitrary odd values with nonzero top limb (the functions themselves do not need M normalized)."""
    kind = rnd.randrange(10)
    if kind == 0:
        m = (1 << (64 * n)) - 1  # all ones, d1 == 0
    elif kind == 1:
        m = (1 << (64 * n - 1)) + 1  # smallest normalized
    elif kind == 2:  # top limb all ones, rest random
        m = ((B - 1) << (64 * (n - 1))) | rnd.getrandbits(64 * (n - 1))
    elif kind == 3:  # shift1 band: top limb in [0x5555..., 0x7fff...]
        top = rnd.randrange(0x5555555555555555, 1 << 63)
        m = (top << (64 * (n - 1))) | rnd.getrandbits(64 * (n - 1))
    elif kind == 4:  # shift1 upper edge with d1 == 0
        m = (1 << (64 * n - 1)) - 1
    elif kind == 5:  # any nonzero top limb (unnormalized)
        top = rnd.randrange(1, B)
        m = (top << (64 * (n - 1))) | rand_limbs(n - 1)
    elif kind == 6:  # normalized with patterned low limbs
        m = rand_limbs(n) | (1 << (64 * n - 1))
    else:
        m = rnd.getrandbits(64 * n) | (1 << (64 * n - 1))
    return m | 1


def rand_u(n, m):
    """2n-limb REDC input: canonical products, non-canonical squares, and the full range."""
    R = 1 << (64 * n)
    kind = rnd.randrange(10)
    if kind == 0:
        return R * R - 1
    if kind == 1:
        return (R - 1) ** 2  # largest non-canonical square
    if kind == 2:
        x = rnd.randrange(m)
        return x * x  # canonical square
    if kind == 3:
        x = rnd.randrange(R)
        return x * x  # non-canonical square, may exceed m*R
    if kind == 4:
        return rnd.randrange(m)  # the final conversion: x padded with zeros
    if kind == 5:
        return rnd.randrange(R)  # non-canonical x padded with zeros
    if kind == 6:
        return m * R + rnd.randrange(R * R - m * R) if m * R < R * R else 0
    if kind == 7:
        return rand_limbs(2 * n)
    if kind == 8:  # multiples of m (zero residue)
        return m * rnd.randrange(R)
    return rnd.getrandbits(128 * n)


# ---------------------------------------------------------------------------------------
def test_basics():
    v = ctypes.c_char_p.in_dll(g, "__gmp_version").value.decode()
    bits = ctypes.c_int.in_dll(g, "__gmp_bits_per_limb").value
    print("gmp_version", v, "bits_per_limb", bits, "sizeof(long)", ctypes.sizeof(ctypes.c_long))
    check(v == "6.3.0", "version", v=v)
    check(bits == 64, "bits_per_limb", bits=bits)
    check(ctypes.sizeof(ctypes.c_long) == 8, "mp_size_t is 64-bit long")


def test_invert_limb(n_random):
    edges = [1 << 63, (1 << 63) + 1, (1 << 63) + 2, B - 1, B - 2, B - 3, 0xAAAAAAAAAAAAAAAB,
             0xFFFFFFFF00000000, 0xFFFFFFFF00000001, 0x8000000100000000, 0x80000000FFFFFFFF,
             0xD555555555555555, 0xFFFFFFFE, ]
    edges = [d for d in edges if d >= 1 << 63]
    for i in range(64):
        edges.append((1 << 63) | (1 << i))
        edges.append((B - 1) ^ ((1 << i) >> 1) if i else B - 1)
    for d in edges + [rnd.getrandbits(64) | (1 << 63) for _ in range(n_random)]:
        got = invert_limb(d)
        want = (B * B - 1) // d - B
        check(got == want, "invert_limb", d=d, got=got, want=want)
        count("invert_limb")


def test_binvert(sizes, per_size):
    for n in sizes:
        itch = binvert_itch(n)
        for it in range(per_size):
            m = rand_modulus(n) if n >= 2 else (rnd.getrandbits(64) | 1)
            if it == 0:
                m = (1 << (64 * n)) - 1
            if it == 1:
                m = 1
            mb = Buf(n, m)
            rp = Buf(n, fill=0xDEADBEEFDEADBEEF)
            sc = Buf(itch, fill=0x5A5A5A5A5A5A5A5A)  # exactly itch limbs, canaries around it
            binvert(rp.p, mb.p, n, sc.p)
            inv = rp.get()
            check((inv * m) % (1 << (64 * n)) == 1, "binvert value", n=n, m=m)
            check(mb.get() == m, "binvert modified up", n=n)
            check(rp.ok() and mb.ok() and sc.ok(), "binvert canary (scratch = binvert_itch)", n=n, itch=itch)
            count("binvert")
        counts["binvert_itch(%d)" % n] = itch


def test_redc_1(sizes, per_size):
    for n in sizes:
        R = 1 << (64 * n)
        for _ in range(per_size):
            m = rand_modulus(n)
            u = rand_u(n, m)
            minv = (-pow(m, -1, B)) % B
            up = Buf(2 * n, u)
            mb = Buf(n, m)
            rp = Buf(n, fill=0xDEADBEEFDEADBEEF)
            cy = redc_1(rp.p, up.p, mb.p, n, minv)
            q = (u * ((-pow(m, -1, R)) % R)) % R
            v = (u + q * m) // R
            assert (u + q * m) % R == 0
            got = cy * R + rp.get()
            check(cy in (0, 1), "redc_1 cy range", n=n, cy=cy)
            check(got == v, "redc_1 value (cy*B^n + rp == (U+qM)/B^n)", n=n, m=m, u=u)
            # what the kernel does with it
            res = rp.get() - m + R if cy else rp.get()
            check(0 <= res < R and (res * R - u) % m == 0, "redc_1 + conditional sub: < B^n and congruent", n=n, m=m, u=u)
            if u < m * R:
                check(v < 2 * m, "redc_1 v < 2M for U < M*B^n", n=n)
            check(mb.get() == m, "redc_1 modified mp", n=n)
            check(rp.ok() and up.ok() and mb.ok(), "redc_1 canary", n=n)
            count("redc_1")
            count("redc_1 cy=1", int(cy))
            count("redc_1 U>=M*B^n", int(u >= m * R))
            count("redc_1 up destroyed", int(up.get() != u))


def test_redc_2(sizes, per_size):
    for n in sizes:
        R = 1 << (64 * n)
        for _ in range(per_size):
            m = rand_modulus(n)
            u = rand_u(n, m)
            mi = (-pow(m, -1, B * B)) % (B * B)
            mip = Buf(2, mi)
            up = Buf(2 * n, u)
            mb = Buf(n, m)
            rp = Buf(n, fill=0xDEADBEEFDEADBEEF)
            cy = redc_2(rp.p, up.p, mb.p, n, mip.p)
            q = (u * ((-pow(m, -1, R)) % R)) % R
            v = (u + q * m) // R
            got = cy * R + rp.get()
            check(cy in (0, 1), "redc_2 cy range", n=n, cy=cy)
            check(got == v, "redc_2 value (cy*B^n + rp == (U+qM)/B^n)", n=n, m=m, u=u)
            res = rp.get() - m + R if cy else rp.get()
            check(0 <= res < R and (res * R - u) % m == 0, "redc_2 + conditional sub: < B^n and congruent", n=n, m=m, u=u)
            check(mb.get() == m and mip.get() == mi, "redc_2 modified mp/mip", n=n)
            check(rp.ok() and up.ok() and mb.ok() and mip.ok(), "redc_2 canary", n=n)
            count("redc_2")
            count("redc_2 cy=1", int(cy))
            count("redc_2 U>=M*B^n", int(u >= m * R))
            count("redc_2 result>=M after sub", int(res >= m))
            count("redc_2 up destroyed", int(up.get() != u))


def test_redc_2_wrong_sign(sizes):
    """Negative control: the positive inverse must NOT work (shows the test can tell the sign)."""
    bad = 0
    tot = 0
    for n in sizes:
        R = 1 << (64 * n)
        for _ in range(20):
            m = rand_modulus(n)
            u = rnd.getrandbits(128 * n)
            mi = pow(m, -1, B * B)
            mip = Buf(2, mi)
            up = Buf(2 * n, u)
            mb = Buf(n, m)
            rp = Buf(n)
            cy = redc_2(rp.p, up.p, mb.p, n, mip.p)
            res = rp.get() - m + R if cy else rp.get()
            tot += 1
            bad += int((res * R - u) % m != 0)
    print("negative control redc_2 with +M^-1: wrong in %d of %d" % (bad, tot))
    check(bad > tot // 2, "negative control did not discriminate")


def test_redc_n(sizes, per_size):
    for n in sizes:
        R = 1 << (64 * n)
        for _ in range(per_size):
            m = rand_modulus(n)
            u = rand_u(n, m)
            ipv = pow(m, -1, R)
            ip = Buf(n, ipv)
            up = Buf(2 * n, u)
            mb = Buf(n, m)
            rp = Buf(n, fill=0xDEADBEEFDEADBEEF)
            redc_n(rp.p, up.p, mb.p, n, ip.p)
            res = rp.get()
            x = (u * ipv) % R
            exact = (u - x * m) // R  # in (-M, B^n)
            assert (u - x * m) % R == 0
            want = exact + m if exact < 0 else exact
            check(res == want, "redc_n value == (U - xM)/B^n (+M if negative)", n=n, m=m, u=u)
            check((res * R - u) % m == 0 and 0 <= res < R, "redc_n congruent and < B^n", n=n, m=m, u=u)
            if u < m * R:
                check(res < m, "redc_n canonical for U < M*B^n", n=n, m=m, u=u)
                check(res == (u * pow(R, -1, m)) % m, "redc_n == U*B^-n mod M", n=n)
                count("redc_n U<M*B^n")
            else:
                count("redc_n U>=M*B^n")
                count("redc_n U>=M*B^n result>=M", int(res >= m))
            check(up.get() == u, "redc_n modified up", n=n)
            check(mb.get() == m and ip.get() == ipv, "redc_n modified mp/ip", n=n)
            check(rp.ok() and up.ok() and mb.ok() and ip.ok(), "redc_n canary", n=n)
            count("redc_n")


def test_redc_n_with_binvert(sizes, per_size):
    """The exact pairing used by the kernel: ip from __gmpn_binvert, canonical squares in."""
    for n in sizes:
        R = 1 << (64 * n)
        itch = binvert_itch(n)
        for _ in range(per_size):
            m = rand_modulus(n)
            mb = Buf(n, m)
            ip = Buf(n)
            sc = Buf(itch)
            binvert(ip.p, mb.p, n, sc.p)
            for _ in range(3):
                x = rnd.randrange(m) if rnd.randrange(4) else rnd.choice([0, 1, m - 1, m >> 1])
                u = rnd.choice([x * x, x])
                up = Buf(2 * n, u)
                rp = Buf(n)
                redc_n(rp.p, up.p, mb.p, n, ip.p)
                check(rp.get() == (u * pow(R, -1, m)) % m, "binvert+redc_n canonical", n=n, m=m, u=u)
                count("binvert+redc_n")


def test_sqr(sizes, per_size):
    for n in sizes:
        for _ in range(per_size):
            x = rand_limbs(n)
            xb = Buf(n, x)
            rp = Buf(2 * n, fill=0xDEADBEEFDEADBEEF)
            sqr(rp.p, xb.p, n)
            check(rp.get() == x * x, "sqr value", n=n, x=x)
            check(rp.ok() and xb.ok() and xb.get() == x, "sqr canary/src", n=n)
            count("sqr")


def test_mul1_submul1_subn(sizes, per_size):
    for n in sizes:
        R = 1 << (64 * n)
        for _ in range(per_size):
            x = rand_limbs(n)
            b = rnd.choice([0, 1, 2, 3, 1 << 32, 1 << 63, B - 1, rnd.getrandbits(64)])
            xb = Buf(n, x)
            rp = Buf(n, fill=0xDEADBEEFDEADBEEF)
            cy = mul_1(rp.p, xb.p, n, b)
            check(cy * R + rp.get() == x * b, "mul_1 value", n=n, x=x, b=b)
            check(rp.ok() and xb.ok() and xb.get() == x, "mul_1 canary/src", n=n)
            count("mul_1")
            # submul_1: {rp,n} -= {s,n}*q, returns borrow limb
            a = rand_limbs(n)
            ab = Buf(n, a)
            bw = submul_1(ab.p, xb.p, n, b)
            check(ab.get() - bw * R == a - x * b, "submul_1 value", n=n, a=a, x=x, b=b)
            check(ab.ok() and xb.get() == x, "submul_1 canary/src", n=n)
            count("submul_1")
            # sub_n with rp == s1 (the only aliasing the kernel uses) and with offset rp = dst+1
            a = rand_limbs(n)
            ab = Buf(n + 1, a + (rnd.getrandbits(64) << (64 * n)))
            top = ab.get(1, n)
            bw = sub_n(ab.p, ab.p, xb.p, n)
            check(bw in (0, 1) and ab.get(n) - bw * R == a - x, "sub_n in place", n=n, a=a, x=x)
            check(ab.get(1, n) == top and ab.ok(), "sub_n wrote limb n", n=n)
            count("sub_n")
            # cmp
            y = rnd.choice([x, x ^ (1 << rnd.randrange(64 * n)), rand_limbs(n)])
            yb = Buf(n, y)
            c = cmp_(xb.p, yb.p, n)
            check((c > 0) - (c < 0) == (x > y) - (x < y), "cmp sign", n=n, x=x, y=y)
            count("cmp")
            # copyi
            cb = Buf(n, fill=0)
            copyi(cb.p, xb.p, n)
            check(cb.get() == x and cb.ok(), "copyi", n=n)
            count("copyi")


def test_tdiv_qr(sizes, per_size):
    for n in sizes:
        R = 1 << (64 * n)
        for it in range(per_size):
            # (a) B^n mod M as in Modulus::new: nn = n+1, dn = n, qp has 2 limbs
            m = rand_modulus(n)
            num = Buf(n + 1, R)
            mb = Buf(n, m)
            qp = Buf(2, fill=0xDEADBEEFDEADBEEF)
            rp = Buf(n, fill=0xDEADBEEFDEADBEEF)
            tdiv_qr(qp.p, rp.p, 0, num.p, n + 1, mb.p, n)
            check(rp.get() == R % m and qp.get() == R // m, "tdiv_qr B^n mod M", n=n, m=m)
            check(qp.ok() and rp.ok() and num.ok() and mb.ok() and num.get() == R, "tdiv_qr canary (a)", n=n)
            count("tdiv_qr B^n mod M")
            # (b) final reduction of the scaled path: nn = dn = n, qp has 1 limb,
            #     divisor N unnormalized (top limb >= 1), numerator < scale*N with nonzero top limb
            topn = rnd.choice([1, 2, 3, rnd.randrange(1, 1 << 63), 0x5555555555555554, (1 << 62) - 1])
            N = ((topn << (64 * (n - 1))) | rand_limbs(n - 1)) | 1
            d2 = N >> (64 * (n - 2))
            c = ((1 << 128) - 1) // (d2 + 1)
            s = c if c & 1 else c - 1
            if s < 3:
                s = 1
            M = s * N
            assert M < R
            x = rnd.choice([M - 1, rnd.randrange(M), rnd.randrange(M), N, N - 1, N + 1, (s - 1) * N])
            x %= M
            xb = Buf(n, x)
            nb = Buf(n, N)
            q1 = Buf(1, fill=0xDEADBEEFDEADBEEF)
            r1 = Buf(n, fill=0xDEADBEEFDEADBEEF)
            tdiv_qr(q1.p, r1.p, 0, xb.p, n, nb.p, n)
            check(r1.get() == x % N and q1.get() == x // N, "tdiv_qr x mod N (nn == dn)", n=n, N=N, x=x)
            check(q1.ok() and r1.ok() and xb.ok() and nb.ok() and xb.get() == x, "tdiv_qr canary (b)", n=n)
            count("tdiv_qr x mod N")


def main():
    t0 = time.time()
    test_basics()
    test_invert_limb(int(200000 * scale))
    print("invert_limb done", round(time.time() - t0, 1), flush=True)
    small_sizes = list(range(17, 61)) + [61, 64, 65, 96, 127, 128, 130]
    test_redc_1(small_sizes, int(300 * scale))
    test_redc_1([200, 256, 512, 600], int(30 * scale))
    print("redc_1 done", round(time.time() - t0, 1), flush=True)
    test_redc_2(small_sizes, int(600 * scale))
    test_redc_2([1, 2, 3, 4, 5, 8, 16], int(300 * scale))
    test_redc_2_wrong_sign([17, 18, 59])
    print("redc_2 done", round(time.time() - t0, 1), flush=True)
    big_sizes = [9, 10, 16, 17, 30, 59, 60, 61, 62, 63, 64, 65, 66, 67, 68, 72, 80, 95, 96, 97, 100, 127, 128, 129, 130]
    test_redc_n(big_sizes, int(400 * scale))
    test_redc_n([131, 160, 192, 255, 256, 257, 300, 384, 400, 500, 511, 512, 513, 600], int(60 * scale))
    test_redc_n([1024, 2048], int(6 * scale))
    print("redc_n done", round(time.time() - t0, 1), flush=True)
    test_binvert([1, 2, 3, 4, 17, 59] + list(range(60, 131)), int(40 * scale))
    test_binvert([131, 200, 255, 256, 257, 300, 400, 511, 512, 513, 600, 1024, 2048], int(10 * scale))
    test_redc_n_with_binvert(list(range(60, 131, 7)) + [64, 128, 130, 256, 512, 600, 2048], int(20 * scale))
    print("binvert done", round(time.time() - t0, 1), flush=True)
    all_sizes = [1, 2, 3, 16, 17, 18, 19, 20, 22, 24, 26, 28, 29, 30, 31, 32, 33, 48, 59, 60, 61, 64, 96, 128, 130, 256, 512, 600, 2048]
    test_sqr(all_sizes, int(200 * scale))
    test_mul1_submul1_subn(all_sizes, int(300 * scale))
    test_tdiv_qr([2, 3, 4, 16, 17, 18, 28, 29, 32, 33, 59, 60, 61, 64, 128, 130, 256, 512, 600, 2048], int(200 * scale))
    print("elapsed", round(time.time() - t0, 1))
    for k in sorted(counts):
        print("%-40s %d" % (k, counts[k]))
    print("FAILURES:", len(fails))
    sys.exit(1 if fails else 0)


main()
