"""Lists (c): large proved primes of prescribed shape.  usage: gen_large.py NAME [maxbits]
Each prime is proved when it is produced (plib) and its certificate is logged to
lists/certs_NAME.jsonl; verify_certs.py re-proves the whole file in a fresh process."""
import os
import random
import sys
import time

import plib
from plib import SMALL, jacobi, lucas_lehmer, proth, pocklington, lucas_np1
from genlib import Certs, find_prime, cprime, window, run_pp, prod

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "lists")
name = sys.argv[1]
MAXBITS = int(sys.argv[2]) if len(sys.argv) > 2 else 4096
rng = random.Random("a4-review-" + name)
certs = Certs(os.path.join(OUT, "certs_%s.jsonl" % name))
found = []
t0 = time.time()


def emit(n, tag):
    assert n is not None, tag
    found.append(n)
    print("%-10s %-28s %5d bits  mod24=%2d  %.0fs" % (name, tag, n.bit_length(), n % 24, time.time() - t0), flush=True)


def anchor_bound(bits):
    b = bits * bits / 48.0
    return int(min(max(b, 2048), 1048576))


def chainQ(bits):
    """certified prime Q with (2Q)^2 > 2^bits"""
    return cprime(bits // 2 + 3, rng, certs)


def kap_power(q):
    cap = (1 << 16) if q == 2 else (1 << 20)
    e = 1
    while q ** (e + 1) <= cap:
        e += 1
    return e


if name == "mersenne":
    for p in (89, 107, 127, 521, 607, 1279, 2203, 2281, 3217, 4253, 4423):
        assert lucas_lehmer(p)
        certs.add((1 << p) - 1, "lucas-lehmer", [], "p=%d" % p)
        emit((1 << p) - 1, "2^%d-1" % p)

elif name == "proth":
    # small k
    for m in (33, 40, 62, 63, 64, 65, 100, 127, 128, 200, 256, 384, 500, 512, 768, 1000, 1024, 1536, 2000, 2048, 3000, 4000):
        if m + 12 > MAXBITS:
            continue
        got = 0
        A, B = 1 << (m + 1), (1 << m) + 1  # k = 2 j + 1
        j0 = 0
        while got < 2:
            W = 3000
            cands = window(A, B, j0, W)
            j0 += W
            while cands and got < 2:
                p = run_pp(cands)
                if p is None:
                    break
                cands = cands[cands.index(p) + 1 :]
                if proth(p):
                    certs.add(p, "proth", [], "m=%d" % m)
                    emit(p, "k*2^%d+1 k=%d" % (m, (p - 1) >> m))
                    got += 1
    # k of about m bits: N-1 = k 2^m with 2^m just above sqrt(N)
    for m in (35, 66, 130, 258, 520, 1030, 2050):
        if 2 * m - 2 > MAXBITS:
            continue
        got = 0
        while got < 2:
            k0 = rng.getrandbits(m - 2) | (1 << (m - 3)) | 1
            A, B = 1 << (m + 1), k0 * (1 << m) + 1
            cands = window(A, B, 0, 6000)
            p = run_pp(cands)
            if p is not None and proth(p):
                certs.add(p, "proth", [], "m=%d" % m)
                emit(p, "bigk*2^%d+1" % m)
                got += 1

elif name == "pockrandom":
    sizes = [64, 65, 96, 127, 128, 129, 160, 192, 193, 224, 256, 257, 320, 384, 512, 513, 768, 1024, 1025, 1536, 2048, 3072, 4096]
    for bits in sizes:
        if bits > MAXBITS:
            continue
        cnt = 3 if bits <= 513 else 2 if bits <= 1536 else 1
        Q = chainQ(bits)
        for c in (1, 5, 7, 11, 13, 17, 19, 23):
            for i in range(cnt):
                n = find_prime({2: 1, Q: 1}, bits, rng, certs, cong=[(24, c)], tag="pockrandom")
                assert n % 24 == c
                emit(n, "2Qr+1 =%d mod 24" % c)

elif name == "safe":
    for bits in (66, 80, 96, 128, 160, 192, 256, 384, 512, 768, 1024, 1536, 2048):
        if bits > MAXBITS:
            continue
        Q = chainQ(bits - 1)
        for i in range(3 if bits <= 512 else 2 if bits <= 1024 else 1):
            q = find_prime({2: 1, Q: 1}, bits - 1, rng, certs, safe=True, tag="safe-q", W=40000 * (bits // 256 + 1))
            emit(2 * q + 1, "safe 2q+1")
    # safe primes whose n+1 = 12 * (no prime factor up to the anchor bound)
    for bits in (96, 128, 256, 512):
        if bits > MAXBITS:
            continue
        Q = chainQ(bits - 1)
        for i in range(2):
            q = find_prime({2: 1, Q: 1}, bits - 1, rng, certs, safe=True, rough=anchor_bound(bits), allowed={3}, tag="safe-q-rough",
                           W=400000 * max(1, bits // 128))
            n = 2 * q + 1
            assert all((n + 1) % p for p in SMALL if 3 < p <= anchor_bound(bits))
            emit(n, "safe, (n+1)/12 rough")

elif name == "poor":
    # N-1 and N+1 without odd prime factor up to the anchor bound of the size, except 3
    for bits in (128, 256, 512, 1024, 2048, 4096):
        if bits > MAXBITS:
            continue
        Q = chainQ(bits)
        bnd = anchor_bound(bits)
        for c in (1, 5, 7, 11, 13, 17, 19, 23):
            for i in range(2 if bits <= 1024 else 1):
                n = find_prime({2: 1, Q: 1}, bits, rng, certs, cong=[(24, c)], rough=bnd, allowed={3}, tag="poor")
                assert all((n - 1) % p and (n + 1) % p for p in SMALL if 3 < p <= bnd)
                emit(n, "poor =%d mod 24" % c)

elif name == "qpow":
    # N = 2 q^m k +- 1 with q^m beyond sqrt(N): Pocklington (+) or Lucas (-)
    plan = [(3, (100, 128, 256, 512, 1024, 2048, 4096)), (5, (256, 1024)), (7, (128, 512)), (47, (256, 1024)), (53, (128, 256, 1024, 4096)),
            (101, (256, 1024)), (103, (256, 1024)), (1021, (256, 1024, 2048)), (1031, (256, 1024)), (65537, (256, 1024)), (999983, (256, 1024))]
    for q, sizes in plan:
        for bits in sizes:
            if bits > MAXBITS:
                continue
            m = 1
            while (2 * q ** m - 1) ** 2 <= (1 << bits):
                m += 1
            if (2 * q ** m).bit_length() > bits - 2:
                continue
            for sign in (1, -1):
                for i in range(2 if bits <= 1024 else 1):
                    n = find_prime({2: 1, q: m}, bits, rng, certs, sign=sign, tag="qpow")
                    emit(n, "2*%d^%d*k%+d" % (q, m, sign))

elif name == "primorial":
    for bits in (128, 256, 512, 1024, 2048, 4096):
        if bits > MAXBITS:
            continue
        F = {}
        for p in SMALL:
            F[p] = 1
            if (prod(F) - 1) ** 2 > (1 << bits):
                break
        for sign in (1, -1):
            for i in range(2 if bits <= 1024 else 1):
                n = find_prime(F, bits, rng, certs, sign=sign, tag="primorial")
                emit(n, "%d#*k%+d (%d primes)" % (max(F), sign, len(F)))

elif name == "maxkap":
    # every prime at its tested level q^kappa (<= 2^20, 2^16 for q = 2), and one level above
    for bits in (512, 1024, 2048, 4096):
        if bits > MAXBITS:
            continue
        for extra in (0, 1, 3):
            F = {}
            for p in SMALL:
                F[p] = kap_power(p) + extra
                if (prod(q ** e for q, e in F.items()) - 1) ** 2 > (1 << bits):
                    break
            if prod(q ** e for q, e in F.items()).bit_length() > bits - 3:
                continue
            for sign in (1, -1):
                n = find_prime(F, bits, rng, certs, sign=sign, tag="maxkap")
                emit(n, "maxkap+%d *k%+d (%d primes to %d)" % (extra, sign, len(F), max(F)))

elif name == "bothsides":
    def pset(primes, kind):
        return {q: (kap_power(q) if kind == "kap" else kap_power(q) + 2 if kind == "kap+2" else 1) for q in primes}

    odd = SMALL[1:]
    for bits in (256, 512, 1024, 2048, 4096):
        if bits > MAXBITS:
            continue
        Q = chainQ(bits)
        room = bits - Q.bit_length() - 12  # bits available for the congruence modulus
        bnd = anchor_bound(bits)
        near = [p for p in SMALL if p <= bnd][-4:]
        sets = [
            ("S1", {3: 5, 5: 3, 53: 3}, {2: 8, 7: 4, 59: 3}),
            ("S2", {2: 20, 1021: 2, 103: 2}, {3: 13, 1019: 2, 101: 3}),
            ("S4", {999983: 1, near[-1]: 1, near[-3]: 1}, {999979: 1, near[-2]: 1, near[-4]: 1}),
            ("S5", {1021: 7}, {3: 45, 53: 12}),
            ("S6", {2: 70, 3: 2}, {5: 30, 7: 1}),
            ("S7", {3: 1, 5: 1, 7: 1, 11: 1, 13: 1, 61: 1, 67: 1, 71: 2, 73: 2}, {2: 3, 17: 1, 19: 1, 23: 1, 53: 1, 59: 2, 79: 3}),
            ("S3", pset(odd[0:104:2], "one"), pset(odd[1:104:2], "one")),
            ("S8", pset(odd[0:40:2], "kap"), pset(odd[1:40:2], "kap")),
            ("S9", pset(odd[14:60:2], "kap+2"), pset(odd[15:60:2], "kap+2")),
        ]
        for tag, minus, plus in sets:
            Am = prod(q ** e for q, e in minus.items())
            Bp = prod(q ** e for q, e in plus.items())
            if (Am * Bp).bit_length() > room:
                continue
            n = find_prime({2: 1, Q: 1}, bits, rng, certs, cong=[(Am, 1), (Bp, Bp - 1)], tag="bothsides-" + tag)
            assert (n - 1) % Am == 0 and (n + 1) % Bp == 0
            emit(n, "bothsides %s" % tag)

elif name == "lnr":
    # N = 1 mod 8 and every odd prime <= x a quadratic residue
    for bits in (128, 256, 512, 1024, 2048, 4096):
        if bits > MAXBITS:
            continue
        Q = chainQ(bits)
        room = bits - Q.bit_length() - 12
        for x in (29, 61, 97, 199, 499):
            M = prod(p for p in SMALL[1:] if p <= x)
            for variant, cong in (("=4", [(8, 1), (M, 4)]), ("=1", [(8 * M, 1)])):
                if (8 * M).bit_length() > room:
                    continue
                n = find_prime({2: 1, Q: 1}, bits, rng, certs, cong=cong, tag="lnr")
                lnr = next(p for p in SMALL if jacobi(p, n) != 1)
                assert lnr > x and jacobi(lnr, n) == -1
                emit(n, "lnr x=%d %s least non-residue %d" % (x, variant, lnr))

else:
    raise SystemExit("unknown list")

certs.close()
with open(os.path.join(OUT, "c_%s.txt" % name), "w") as f:
    f.write("\n".join(map(str, found)) + "\n")
print("%s: %d primes in %.0f s" % (name, len(found), time.time() - t0))
