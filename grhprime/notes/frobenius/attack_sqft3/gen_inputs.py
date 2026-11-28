"""Input generators for the differential tests (my own; deterministic from a seed).

Round inputs (n, c, eps, eps3, z) for composites n = p q are built in the subgroup
H = { z : z^n = conj(z) } component by component (CRT), so that the accept paths and
the third-root paths of the round are exercised, not only step 2."""
import math
import random

import sympy

import mine


def rand_prime(rnd, bits):
    while True:
        x = rnd.getrandbits(bits) | (1 << (bits - 1)) | 1
        p = sympy.nextprime(x - 1)
        if p.bit_length() == bits:
            return int(p)


def crt2(a, p, b, q):
    # x = a mod p, x = b mod q
    return (a + p * (((b - a) * pow(p, -1, q)) % q)) % (p * q)


def local_H_element(rnd, n, p, c):
    """A random element of H_p (local part of H at the prime p) as a pair mod p,
    or None if H_p is trivial-ish.  Works for inert and split p (p odd, p not | c)."""
    leg = mine.jacobi(c % p, p)
    if leg == -1:
        M = p * p - 1
        g = math.gcd(n - p, M)
        while True:
            y = (rnd.randrange(p), rnd.randrange(p))
            if y != (0, 0):
                break
        return mine.rpow(y, M // g, c, p)
    elif leg == 1:
        s = int(sympy.sqrt_mod(c % p, p))
        g = math.gcd(n * n - 1, p - 1)
        a = pow(rnd.randrange(1, p), (p - 1) // g, p)
        b = pow(a, n, p)
        inv2 = pow(2, -1, p)
        e0 = (a + b) * inv2 % p
        e1 = (a - b) * inv2 * pow(s, -1, p) % p
        return (e0, e1)
    raise ValueError("p divides c")


def local_order8(rnd, n, p, c, tries=200):
    """An element y of H_p with y^4 = -1 (order 8), or None."""
    for _ in range(tries):
        h = local_H_element(rnd, n, p, c)
        # push to the 2-part and look for order 8
        leg = mine.jacobi(c % p, p)
        g = math.gcd(n - p, p * p - 1) if leg == -1 else math.gcd(n * n - 1, p - 1)
        if g % 8:
            return None
        y = mine.rpow(h, g // 8, c, p)
        if mine.rpow(y, 4, c, p) == (p - 1, 0):
            return y
    return None


def combine(zp, p, zq, q):
    return (crt2(zp[0], p, zq[0], q), crt2(zp[1], p, zq[1], q))


def structured_pair(rnd, bits_p, kind):
    """n = p q with q - 1 | p^2 - 1 style structure.  Returns (p, q)."""
    while True:
        p = rand_prime(rnd, bits_p)
        k = rnd.choice([1, 2, 3, 4, 6, 8, 12, 16, 24])
        sign = rnd.choice([1, -1])
        if kind == 'divides':
            # q - 1 = k (p + sign) with k | p - sign  -> q - 1 | p^2 - 1
            if (p - sign) % k:
                continue
            q = k * (p + sign) + 1
        else:
            q = k * (p + sign) + rnd.choice([1, -1])
        if q != p and q > 3 and sympy.isprime(q):
            return p, q


def composite_round_inputs(rnd, bits_p, count):
    """Yields round inputs for composites n = p q with z and anchors in H."""
    out = []
    guard = 0
    while len(out) < count and guard < 50 * count:
        guard += 1
        p, q = structured_pair(rnd, bits_p, rnd.choice(['divides', 'divides', 'near']))
        n = p * q
        if n % 3 == 0 or n % 2 == 0:
            continue
        # pick c: by n mod 8 when possible, otherwise a c with the needed pattern
        r8 = n % 8
        if r8 in (3, 7):
            c = -1
        elif r8 == 5:
            c = 2
        else:
            # a small c with (c/n) = -1 and a random pattern
            want_p = rnd.choice([-1, 1])
            c = None
            for cc in range(3, 2000):
                if math.gcd(cc, n) != 1:
                    continue
                if mine.jacobi(cc, p) == want_p and mine.jacobi(cc, q) == -want_p:
                    c = cc
                    break
            if c is None:
                continue
        if math.gcd(c % n, n) != 1 or mine.jacobi(c % n, n) != -1:
            continue
        ep = local_order8(rnd, n, p, c)
        eq = local_order8(rnd, n, q, c)
        if ep is None or eq is None:
            # no compatible anchor; use an arbitrary eps with eps^4 = -1 if one exists
            continue
        for _ in range(6):
            ap = rnd.choice([1, 3, 5, 7])
            aq = rnd.choice([1, 3, 5, 7])
            eps = combine(mine.rpow(ep, ap, c, p), p, mine.rpow(eq, aq, c, q), q)
            if rnd.random() < 0.15:
                # an anchor with eps^4 = -1 outside H in one component: conj of the q-part
                epsq = mine.conj(mine.rpow(eq, aq, c, q), q)
                eps = combine(mine.rpow(ep, ap, c, p), p, epsq, q)
            # state: 1, or learned from an accepted round, or an arbitrary root of Phi_3
            states = [(1, 0)]
            zs = []
            for _ in range(8):
                z = combine(local_H_element(rnd, n, p, c), p, local_H_element(rnd, n, q, c), q)
                if rnd.random() < 0.1:
                    z = (rnd.randrange(n), rnd.randrange(n))
                if mine.jacobi(mine.norm(z, c, n), n) != -1:
                    continue
                zs.append(z)
            for z in zs:
                o, i, new = mine.sqft3_round(n, c, eps, (1, 0), z)
                if o == 'pass' and i and i > 0:
                    states.append(new)
            for z in zs:
                st = rnd.choice(states)
                out.append(dict(n=n, c=c, eps=eps, eps3=st, z=z, src='H', p=p, q=q))
    return out


def prime_round_inputs(rnd, bits, count):
    out = []
    while len(out) < count:
        n = rand_prime(rnd, bits)
        if n <= 200:
            continue
        st = mine.mr2(n, 'least')
        c, eps = st['c'], st['eps']
        state = (1, 0)
        src = mine.SplitMix64(rnd.getrandbits(64))
        for _ in range(3):
            status, z, _ = mine.sample_z(n, c, src)
            out.append(dict(n=n, c=c, eps=eps, eps3=state, z=z, src='prime'))
            o, i, new = mine.sqft3_round(n, c, eps, state, z)
            if o == 'pass':
                state = new
    return out


def random_composite_round_inputs(rnd, bits, count):
    """Random odd composites with an arbitrary anchor eps (eps^4 = -1 is not required
    here: the round is a function of its inputs) and random z with symbol -1."""
    out = []
    while len(out) < count:
        n = rnd.getrandbits(bits) | (1 << (bits - 1)) | 1
        if n % 3 == 0 or sympy.isprime(n) or math.isqrt(n) ** 2 == n:
            continue
        r8 = n % 8
        c = -1 if r8 in (3, 7) else 2 if r8 == 5 else None
        if c is None:
            for cc in range(3, 500):
                j = mine.jacobi(cc, n)
                if j == -1:
                    c = cc
                    break
                if j == 0:
                    break
            if c is None:
                continue
        if mine.jacobi(c % n, n) != -1:
            continue
        eps = (rnd.randrange(n), rnd.randrange(n))
        z = (rnd.randrange(n), rnd.randrange(n))
        if mine.jacobi(mine.norm(z, c, n), n) != -1:
            continue
        out.append(dict(n=n, c=c, eps=eps, eps3=(1, 0), z=z, src='randcomp'))
    return out
