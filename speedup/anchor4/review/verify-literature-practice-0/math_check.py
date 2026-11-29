#!/usr/bin/env python3
"""Independent check of the algebra behind the reported finding.

For n = 3 (mod 8): c = -1, least t >= 1 with ((t^2 - c)/n) = -1 is t = 1 because (2/n) = -1.
z0 = 1 + X in R = (Z/n)[X]/(X^2 + 1).  u0 = conj(z0)/z0.
Checks, for every odd n = 3 (mod 8) in a range and for random large ones (prime or not):
  (1) the least t is 1;
  (2) u0 = -X, u0^2 = -1, u0^4 = 1;
  (3) for every odd prime q | n+1 (q below a bound), u0^((n+1)/q^v) = 1  -> anchor dropped;
  (4) u0^((n+1)/4) is +-X, whose square is -1                           -> the anchor 2^2 is kept.
For comparison the same quantities for n = 7 (mod 8) (least t >= 2).
No third-party packages.
"""
import random
import sys

sys.set_int_max_str_digits(0)


def jacobi(a, n):
    a %= n
    r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            r = -r
        a %= n
    return r if n == 1 else 0


def rmul(a, b, n, c):
    return ((a[0] * b[0] + c * a[1] * b[1]) % n, (a[0] * b[1] + a[1] * b[0]) % n)


def rpow(a, e, n, c):
    r = (1, 0)
    while e:
        if e & 1:
            r = rmul(r, a, n, c)
        a = rmul(a, a, n, c)
        e >>= 1
    return r


def least_t(n, c, start=1):
    for t in range(start, 4096):
        if jacobi(t * t - c, n) == -1:
            return t
    return 0


def u0_of(n, c, t):
    # conj(z0)/z0 = conj(z0)^2 / Norm(z0)
    nz = (t * t - c) % n
    inv = pow(nz, -1, n)
    zc = (t % n, (n - 1) % n)
    s = rmul(zc, zc, n, c)
    return (s[0] * inv % n, s[1] * inv % n)


def small_primes(limit):
    s = bytearray([1]) * (limit + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(3, limit + 1) if s[i]]


PR = small_primes(4096)


def check(n):
    """returns (t, kept_odd, dropped_odd) for the torus side with the least t."""
    c = -1
    t = least_t(n, c)
    if t == 0:
        return None
    try:
        u0 = u0_of(n, c, t)
    except ValueError:
        return None
    kept, dropped = [], []
    for q in PR:
        if (n + 1) % q:
            continue
        v, m = 0, n + 1
        while m % q == 0:
            m //= q
            v += 1
        g = rpow(u0, (n + 1) // q ** v, n, c)
        x = rpow(g, q ** (v - 1), n, c)
        if x == (1, 0):
            dropped.append(q)
        else:
            kept.append(q)
    return t, u0, kept, dropped


def main():
    bad = 0
    # exhaustive small range, all odd n = 3 (mod 8), prime or composite, coprime to 2
    cnt3 = cnt_with_odd = 0
    for n in range(11, 200000, 8):
        r = check(n)
        if r is None:
            continue
        t, u0, kept, dropped = r
        cnt3 += 1
        if t != 1 or u0 != (0, n - 1) or rmul(u0, u0, n, -1) != (n - 1, 0):
            bad += 1
            print("UNEXPECTED n=%d t=%d u0=%s" % (n, t, u0))
        if kept:
            bad += 1
            print("ODD TORUS ANCHOR KEPT n=%d kept=%s" % (n, kept))
        if dropped:
            cnt_with_odd += 1
        g2 = rpow(u0, (n + 1) // 4, n, -1)
        if g2 not in ((0, 1), (0, n - 1)) or rmul(g2, g2, n, -1) != (n - 1, 0):
            bad += 1
            print("2-anchor unexpected n=%d" % n)
    print("n = 3 (mod 8), 11 <= n < 200000: %d moduli, %d with an odd prime q | n+1; "
          "t = 1 and u0 = -X in all; odd torus anchors kept: 0 expected, violations: %d" % (cnt3, cnt_with_odd, bad))

    # random large n = 3 (mod 8)
    rng = random.Random(1)
    tot = withodd = 0
    for bits in (256, 1024, 2048):
        for _ in range(300):
            n = rng.getrandbits(bits) | (1 << (bits - 1))
            n -= n % 8
            n += 3
            r = check(n)
            if r is None:
                continue
            t, u0, kept, dropped = r
            tot += 1
            withodd += bool(dropped)
            if t != 1 or u0 != (0, n - 1) or kept:
                bad += 1
                print("UNEXPECTED large n bits=%d t=%d kept=%s" % (bits, t, kept))
    print("random n = 3 (mod 8) of 256/1024/2048 bits: %d moduli (%d with odd q | n+1): violations %d" % (tot, withodd, bad))

    # comparison: n = 7 (mod 8) primes below 200000: how often is an odd torus anchor kept?
    def is_prime(x):
        if x < 2:
            return False
        i = 2
        while i * i <= x:
            if x % i == 0:
                return False
            i += 1
        return True

    for res, start in ((7, 1), (3, 1), (3, 2)):
        kept_n = drop_n = primes = 0
        ts = {}
        for n in range(res + 8, 200000, 8):
            if not is_prime(n):
                continue
            c = -1
            t = least_t(n, c, start)
            ts[t] = ts.get(t, 0) + 1
            u0 = u0_of(n, c, t)
            primes += 1
            for q in PR:
                if (n + 1) % q:
                    continue
                v, m = 0, n + 1
                while m % q == 0:
                    m //= q
                    v += 1
                g = rpow(u0, (n + 1) // q ** v, n, c)
                x = rpow(g, q ** (v - 1), n, c)
                if x == (1, 0):
                    drop_n += 1
                else:
                    kept_n += 1
        print("primes n = %d (mod 8) < 200000, t search from %d: %d primes, odd (q, n) pairs with q | n+1: kept %d, dropped %d; t histogram %s"
              % (res, start, primes, kept_n, drop_n, dict(sorted(ts.items()))))
    return bad


if __name__ == "__main__":
    sys.exit(1 if main() else 0)
