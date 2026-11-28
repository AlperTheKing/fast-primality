#!/usr/bin/env python3
"""Test drivers for sqft3_ref.py and sqft3_fast.c (results: sqft3_test_log.txt, spec 8).

usage: python3 sqft3_test.py [--bin PATH_TO_sqft3_fast] MODE [args]
  exhaust [NMAX EXTRA...]          exact formulas against full enumeration (C 'exhaust')
  roundsgen OUT COUNT SEED         round inputs (primes, structured composites) for agreement
  compare A B                      compare two output files line by line (RESULT ignored)
  families OUT SEED                screen families of composites by the exact formula
  campaign FAMILIES OUT SEED       Monte Carlo campaign with the C 'mc' mode
  randomtrials COUNT NPRIMES SEED  one complete decision per fresh random product
  vectors OUT SEED [SIZES]         test vectors (JSON lines)
  checkvectors FILE                recompute vectors with the C program and the fast model
"""
import sys
import subprocess
from fractions import Fraction
from math import gcd, isqrt
import random

import sqft3_ref as ref

BIN = './sqft3_fast'


def factor_small(n):
    fac, m, p = {}, n, 2
    while p * p <= m:
        while m % p == 0:
            fac[p] = fac.get(p, 0) + 1
            m //= p
        p += 1
    if m > 1:
        fac[m] = fac.get(m, 0) + 1
    return fac


def admissible_c(n, how_many=2):
    """c values the start-up can use: -1 (n = 3 mod 4), 2 (n = 5 mod 8), else the least
    few c >= 3 with (c/n) = -1"""
    if n % 4 == 3:
        return [-1]
    if n % 8 == 5:
        return [2]
    out, c = [], 3
    while len(out) < how_many and c < n:
        if ref.qr_symbol(c, n) == -1:
            out.append(c)
        c += 1
    return out


def run_exhaust(n, c):
    p = subprocess.run([BIN, 'exhaust', str(n), str(c)], capture_output=True, text=True, check=True)
    lines = p.stdout.splitlines()
    head = dict(kv.split('=') for kv in lines[0].split()[1:])
    classes, states = [], []
    for ln in lines[1:]:
        f = ln.split()
        if f and f[0] == 'class':
            d = dict(kv.split('=') for kv in f[2:])
            classes.append((f[1], int(d['sqft']), int(d['sqft3']), int(d['i0'])))
        elif f and f[0] == 'state':
            d = dict(kv.split('=') for kv in f[1:])
            states.append((d['class'], d['eps3'], int(d['second_round_pass'])))
    return int(head['units_m1']), classes, states


def mode_exhaust(args):
    ns = []
    for n in range(25, int(args[0]) if args else 1300, 2):
        if n % 3 == 0:
            continue
        fac = factor_small(n)
        if len(fac) == 1 and list(fac.values())[0] == 1:
            continue                     # prime
        if ref.is_square(n):
            continue                     # squares are rejected by the start-up
        ns.append(n)
    ns += [int(x) for x in args[1:]]
    checked = mismatches = 0
    nonzero = 0
    for n in ns:
        fac = factor_small(n)
        for c in admissible_c(n):
            if any(ref.qr_symbol(c, p) == 0 for p in fac):
                continue
            units, classes, states = run_exhaust(n, c)
            d = ref.exact_round(n, c, fac)
            U = 1
            for p, e in fac.items():
                U *= (p * p - 1) * p ** (2 * (e - 1)) if ref.qr_symbol(c, p) == -1 else (p - 1) ** 2 * p ** (2 * (e - 1))
            ok = (units * 2 == U)
            if d['classes'] == 0:
                ok = ok and all(cl[1] == 0 for cl in classes)
            else:
                nonzero += 1
                ok = ok and len(classes) == d['classes']
                for _, s1, s3, i0 in classes:
                    ok = ok and Fraction(s1, units) == d['sqft'] and Fraction(s3, units) == d['sqft3'] \
                        and Fraction(i0, units) == d['sqft'] / 3 ** d['B']
                for _, _, p2 in states:
                    ok = ok and Fraction(p2, units) == d['rate']
            checked += 1
            if not ok:
                mismatches += 1
                print('MISMATCH', n, c, fac, units, classes[:4], states[:4], d)
    print('exhaust: %d (n, c) pairs, %d with nonzero acceptance, %d mismatches' % (checked, nonzero, mismatches))
    print('RESULT exhaust: %s' % ('PASS' if mismatches == 0 else 'FAIL'))


# --------------------------------------------------------------------------------------
# structured composites: elements of H = {z : z^n = conj(z)} built from local components
# --------------------------------------------------------------------------------------

def is_prime(n):
    from sympy import isprime
    return isprime(n)


def random_prime(bits, rnd):
    while True:
        p = rnd.getrandbits(bits) | (1 << (bits - 1)) | 1
        if p > 200 and is_prime(p):
            return p


def sqrt_mod_prime(a, p):
    from sympy.ntheory.residue_ntheory import sqrt_mod
    return sqrt_mod(a % p, p)


def crt(residues, moduli):
    x, m = 0, 1
    for r, q in zip(residues, moduli):
        t = ((r - x) * pow(m, -1, q)) % q
        x, m = x + m * t, m * q
    return x % m


def local_h_element(n, p, c, rnd):
    """random element of the local part H_p (n squarefree, p prime)"""
    if ref.qr_symbol(c, p) == -1:
        g = gcd(n - p, p * p - 1)
        while True:
            y = (rnd.randrange(p), rnd.randrange(p))
            if y != (0, 0):
                break
        return ref.r_pow(y, (p * p - 1) // g, p, c)
    g = gcd(n * n - 1, p - 1)
    r = sqrt_mod_prime(c, p)
    a = pow(rnd.randrange(1, p), (p - 1) // g, p)
    b = pow(a, n, p)
    inv2 = (p + 1) // 2
    return ((a + b) * inv2 % p, (a - b) * inv2 * pow(r, -1, p) % p)


def h_element(n, primes, c, rnd):
    parts = [local_h_element(n, p, c, rnd) for p in primes]
    return (crt([z[0] for z in parts], primes), crt([z[1] for z in parts], primes))


def startup_c(n):
    """the c the start-up uses with the rule 'least' (None if a factor is met)"""
    if n % 4 == 3:
        return -1
    if n % 8 == 5:
        return 2
    c, why = ref.choose_c(n, 'least')
    return c


def round_inputs_for_composite(n, primes, rnd, count):
    """count round inputs for squarefree n with known prime factors"""
    c = startup_c(n)
    if c is None or any(ref.qr_symbol(c, p) == 0 for p in primes):
        return []
    one = ref.r_one(n)
    zs = [h_element(n, primes, c, rnd) for _ in range(max(4, count // 2))]
    zs = [z for z in zs if ref.qr_symbol(ref.r_norm(z, n, c), n) == -1] or zs[:0]
    e2 = (n * n - 1) // 8
    ws = [ref.r_pow(z, e2, n, c) for z in zs]
    anchors = [w for w in ws if ref.r_pow(w, 4, n, c) == (n - 1, 0)]
    mr = ref.mr2(n) if c is not None else {'ok': False}
    if mr['ok']:
        anchors.append(mr['eps'])
    if not anchors:
        anchors = [(1, 1)]                      # no element of order 8: eighth fails
    states = [one]
    for z in zs:
        for eps in anchors[:2]:
            code, out = ref.sqft3_round(n, c, eps, one, z)
            if code == 'pass' and out != one and out not in states:
                states.append(out)
    own = {z: w for z, w in zip(zs, ws) if ref.r_pow(w, 4, n, c) == (n - 1, 0)}
    lines = []
    for _ in range(count):
        if zs and rnd.random() < 0.8:
            z = rnd.choice(zs)
        else:
            while True:
                z = (rnd.randrange(n), rnd.randrange(n))
                if ref.qr_symbol(ref.r_norm(z, n, c), n) == -1:
                    break
        eps = own[z] if (z in own and rnd.random() < 0.5) else rnd.choice(anchors)
        st = rnd.choice(states)
        lines.append('%x %d %x %x %x %x %x %x' % (n, c, eps[0], eps[1], st[0], st[1], z[0], z[1]))
    return lines


def mode_roundsgen(args):
    out_path, total, seed = args[0], int(args[1]), int(args[2])
    rnd = random.Random(seed)
    lines = []
    # (a) primes: random z, MR2 anchor, states carried from earlier rounds
    while len(lines) < total * 0.35:
        bits = rnd.choice([24, 32, 48, 64, 64, 96, 128, 160, 192, 256, 320, 512, 768, 1024]
                          if rnd.random() < 0.97 else [1024])
        p = random_prime(bits, rnd)
        if p % 3 == 0:
            continue
        c = startup_c(p)
        mr = ref.mr2(p, c=c) if p % 8 == 1 else ref.mr2(p)
        st = ref.r_one(p)
        for _ in range(3 if bits <= 256 else 1):
            z, _w = ref.sample_z(p, c, ref.SplitMix64(rnd.getrandbits(64)))
            lines.append('%x %d %x %x %x %x %x %x' % (p, c, mr['eps'][0], mr['eps'][1], st[0], st[1], z[0], z[1]))
            code, out = ref.sqft3_round(p, c, mr['eps'], st, z)
            st = out
    # (b) structured composites
    while len(lines) < total:
        kind = rnd.random()
        if kind < 0.45:
            # q - 1 | p +- 1, so (q - 1) | p^2 - 1
            bq = rnd.choice([10, 12, 16, 20, 24, 32, 48, 64, 96, 128])
            q = random_prime(bq, rnd)
            extra = rnd.choice([1, 2, 4, 8, 16, 32, 64, 96, 128])
            for _ in range(200):
                k = rnd.getrandbits(extra) | 1
                p = k * (q - 1) + rnd.choice([1, -1])
                if p > 200 and p != q and is_prime(p):
                    break
            else:
                continue
            primes = [p, q]
        elif kind < 0.8:
            primes = sorted({random_prime(rnd.choice([9, 10, 12, 16, 24, 32, 64]), rnd) for _ in range(3)})
            if len(primes) < 3:
                continue
        else:
            primes = sorted({random_prime(rnd.choice([16, 32, 64, 128, 256]), rnd) for _ in range(2)})
            if len(primes) < 2:
                continue
        n = 1
        for p in primes:
            n *= p
        if n % 3 == 0 or n.bit_length() > 1100:
            continue
        lines += round_inputs_for_composite(n, primes, rnd, rnd.choice([4, 8, 16]))
    with open(out_path, 'w') as f:
        f.write('\n'.join(lines[:total]) + '\n')
    print('RESULT roundsgen: %d lines' % min(total, len(lines)))


# --------------------------------------------------------------------------------------
# families of composites without prime factors below 200, screened by the exact formula
# --------------------------------------------------------------------------------------

def divisors_from_factorization(fac):
    divs = [1]
    for p, e in fac.items():
        divs = [d * p ** k for d in divs for k in range(e + 1)]
    return divs


def c_values(n, fac):
    """the c a start-up can produce: forced for n = 3 mod 4 and n = 5 mod 8; for
    n = 1 mod 8 the least c and the least c of every other inert/split pattern among
    3 <= c <= max(64, bitlen(n)^2) (the range of the rule 'random')"""
    if n % 4 == 3:
        return [-1]
    if n % 8 == 5:
        return [2]
    cap = max(64, n.bit_length() ** 2)
    seen, out = set(), []
    for c in range(3, cap + 1):
        if ref.qr_symbol(c, n) != -1:
            continue
        pat = tuple(ref.qr_symbol(c, p) for p in sorted(fac))
        if 0 in pat or pat in seen:
            continue
        seen.add(pat)
        out.append(c)
    return out


def screen(n, fac, family, rows):
    prod = 1
    for p, e in fac.items():
        prod *= p ** e
    if prod != n:
        raise ValueError('factorization does not match n')
    if n % 2 == 0 or any(p < 200 for p in fac) or ref.is_square(n):
        return
    least = startup_c(n)
    for c in c_values(n, fac):
        d = ref.exact_round(n, c, fac)
        if d['classes'] == 0 and rows.get('_keepzero', 0) <= 0:
            continue
        mr = ref.mr2(n, c=c) if n % 8 == 1 else ref.mr2(n)
        rows.setdefault('list', []).append({
            'n': n, 'c': c, 'fac': fac, 'family': family, 'sqft': d['sqft'], 'sqft3': d['sqft3'],
            'rate': d['rate'], 'classes': d['classes'], 'mr2': mr['ok'], 'least': c == least})


def fam_two_prime_divisor(pmax, rows):
    """p prime, q = d + 1 prime with d | p^2 - 1 (the worst case of the proof)"""
    from sympy import primerange, factorint
    for p in primerange(211, pmax):
        f = factorint(p - 1)
        for q_, e in factorint(p + 1).items():
            f[q_] = f.get(q_, 0) + e
        for d in divisors_from_factorization(f):
            q = d + 1
            if q > 200 and q != p and is_prime(q):
                screen(p * q, {p: 1, q: 1}, 'q-1 | p^2-1', rows)


def fam_two_prime_multiple(pmax, kmax, rows):
    """q = k (p +- 1) +- 1"""
    from sympy import primerange
    for p in primerange(211, pmax):
        for k in range(1, kmax + 1):
            for q in (k * (p - 1) + 1, k * (p - 1) - 1, k * (p + 1) + 1, k * (p + 1) - 1):
                if q > 200 and q != p and is_prime(q):
                    screen(p * q, {p: 1, q: 1}, 'q = k(p+-1)+-1', rows)


def fam_three_prime_range(pmax, rows):
    from sympy import primerange
    ps = list(primerange(211, pmax))
    for i in range(len(ps)):
        for j in range(i + 1, len(ps)):
            for k in range(j + 1, len(ps)):
                screen(ps[i] * ps[j] * ps[k], {ps[i]: 1, ps[j]: 1, ps[k]: 1}, 'three primes', rows)


def fam_absolute(rows, kmax=4000, mmax=60000):
    """n with p - 1 | n - 1 for every p | n (absolute pseudoprimes), without factors < 200:
    the families (6k+1)(12k+1)(18k+1), x (36k+1), x (72k+1), and a pair search"""
    from sympy import primerange, factorint
    found = set()
    def add(ps):
        n = 1
        for p in ps:
            n *= p
        if all((n - 1) % (p - 1) == 0 for p in ps) and min(ps) > 200 and n not in found:
            found.add(n)
            screen(n, {p: 1 for p in ps}, 'p-1 | n-1 (all p)', rows)
    for k in range(34, kmax):
        base = [6 * k + 1, 12 * k + 1, 18 * k + 1]
        if all(is_prime(x) for x in base):
            add(base)
            if is_prime(36 * k + 1):
                add(base + [36 * k + 1])
                if k % 2 == 0 and is_prime(72 * k + 1):
                    add(base + [36 * k + 1, 72 * k + 1])
    for m in range(kmax, mmax, 1):
        b4 = [6 * m + 1, 12 * m + 1, 18 * m + 1, 36 * m + 1]
        if all(is_prime(x) for x in b4):
            add(b4)
            if m % 2 == 0 and is_prime(72 * m + 1):
                add(b4 + [72 * m + 1])
    ps = list(primerange(211, 2500))
    for i in range(len(ps)):
        for j in range(i + 1, len(ps)):
            p, q = ps[i], ps[j]
            for d in divisors_from_factorization(factorint(p * q - 1)):
                r = d + 1
                if r > q and is_prime(r):
                    add([p, q, r])


def fam_square_divides(pmax, rows):
    """three primes with p^2 - 1 | n^2 - 1 for every p | n: for p < q the third prime r
    satisfies r^2 - 1 | (pq)^2 - 1"""
    from sympy import primerange, factorint
    ps = list(primerange(211, pmax))
    for i in range(len(ps)):
        for j in range(i + 1, len(ps)):
            p, q = ps[i], ps[j]
            f = factorint(p * q - 1)
            for a, e in factorint(p * q + 1).items():
                f[a] = f.get(a, 0) + e
            for d in divisors_from_factorization(f):
                r2 = d + 1
                r = isqrt(r2)
                if r * r != r2 or r <= q or not is_prime(r):
                    continue
                n = p * q * r
                if all((n * n - 1) % (x * x - 1) == 0 for x in (p, q, r)):
                    screen(n, {p: 1, q: 1, r: 1}, 'p^2-1 | n^2-1 (all p)', rows)


def fam_random_products(count, nprimes, rnd, rows):
    from sympy import primerange
    pool = list(primerange(211, 1 << 20))
    for _ in range(count):
        ps = set()
        while len(ps) < nprimes:
            ps.add(rnd.choice(pool))
        n = 1
        for p in ps:
            n *= p
        screen(n, {p: 1 for p in ps}, 'random %d primes of 8-20 bits' % nprimes, rows)


def fam_five_inert(count, rnd, rows):
    """five primes = 3 (mod 4) (all inert for c = -1) with smooth p^2 - 1"""
    from sympy import primerange, factorint
    pool = []
    for p in primerange(211, 200000):
        if p % 4 != 3:
            continue
        if max(factorint(p * p - 1)) <= 40:
            pool.append(p)
    for _ in range(count):
        ps = sorted(rnd.sample(pool, 5))
        n = 1
        for p in ps:
            n *= p
        if n % 3:
            screen(n, {p: 1 for p in ps}, 'five primes 3 mod 4, smooth p^2-1', rows)
    return pool


def fam_prime_powers(rows):
    from sympy import primerange
    for p in primerange(211, 2000):
        screen(p ** 3, {p: 3}, 'p^3', rows)
        for q in [k * (p - 1) + 1 for k in (2, 4, 6)] + [k * (p + 1) - 1 for k in (2, 4, 6)]:
            if q > 200 and q != p and is_prime(q):
                screen(p * p * q, {p: 2, q: 1}, 'p^2 q', rows)


def mode_families(args):
    out_path, seed = args[0], int(args[1])
    rnd = random.Random(seed)
    rows = {}
    import time
    for name, fn in [('two_prime_divisor', lambda: fam_two_prime_divisor(6000, rows)),
                     ('two_prime_multiple', lambda: fam_two_prime_multiple(20000, 60, rows)),
                     ('absolute', lambda: fam_absolute(rows)),
                     ('square_divides', lambda: fam_square_divides(4000, rows)),
                     ('three_prime_range', lambda: fam_three_prime_range(900, rows)),
                     ('random2', lambda: fam_random_products(200000, 2, rnd, rows)),
                     ('random3', lambda: fam_random_products(200000, 3, rnd, rows)),
                     ('five_inert', lambda: fam_five_inert(100000, rnd, rows)),
                     ('prime_powers', lambda: fam_prime_powers(rows))]:
        t0 = time.time()
        before = len(rows.get('list', []))
        fn()
        print('%-20s %7d rows with nonzero acceptance  %.0f s' % (name, len(rows.get('list', [])) - before,
                                                                    time.time() - t0), flush=True)
    lst = rows.get('list', [])
    with open(out_path, 'w') as f:
        for r in lst:
            f.write('%d %d %s %s %s %s %d %d %d %s\n' % (
                r['n'], r['c'], '*'.join('%d^%d' % (p, e) if e > 1 else str(p) for p, e in sorted(r['fac'].items())),
                r['sqft'], r['sqft3'], r['rate'], r['classes'], int(r['mr2']), int(r['least']),
                r['family'].replace(' ', '_')))
    print('RESULT families: %d rows' % len(lst))


# --------------------------------------------------------------------------------------
# test vectors (spec 9)
# --------------------------------------------------------------------------------------

def hexpair(z):
    return None if z is None else [format(z[0], 'x'), format(z[1], 'x')]


def structured_composite(bits, r8, rnd, tries=4000):
    """n = p q with q - 1 | p +- 1, n = r8 (mod 8), about `bits` bits, such that some
    round can accept (exact_round(...)['classes'] > 0) for the start-up c"""
    for _ in range(tries):
        q = random_prime(max(10, bits // 2 - 4), rnd)
        for _ in range(4000):
            k = rnd.getrandbits(8) | 1 << 7
            p = k * (q - 1) + rnd.choice([1, -1])
            if (p * q) % 8 != r8 or (p * q) % 3 == 0 or (p * q).bit_length() != bits:
                continue
            if p > 200 and p != q and is_prime(p):
                break
        else:
            continue
        n = p * q
        c = startup_c(n)
        if c is None or any(ref.qr_symbol(c, x) == 0 for x in (p, q)):
            continue
        if ref.exact_round(n, c, {p: 1, q: 1})['classes'] > 0:
            return n, [p, q], c
    raise RuntimeError('no structured composite found')


def vector(vid, kind, n, factors, c, eps, eps3, z, z_source, anchor_source, mr):
    """all fields are literal values computed by the reference (spec 9)"""
    sigma, m, u, s, delta = ref.chain_parameters(n)
    det = {}
    code, out = ref.sqft3_round(n, c, eps, eps3, z, det)
    r = (n * n - 1) // 3 ** u
    return {
        'id': vid, 'kind': kind, 'bits': n.bit_length(), 'n': format(n, 'x'),
        'n_mod_8': n % 8, 'n_mod_24': n % 24,
        'factors': None if factors is None else [format(p, 'x') for p in factors],
        'startup': {'verdict': 'pass' if mr['ok'] else 'fail', 'reason': mr.get('reason', 'pass'),
                    'c': mr.get('c'), 'alpha': format(mr['alpha'], 'x') if mr['ok'] else None,
                    'eps': hexpair(mr['eps']) if mr['ok'] else None},
        'c': c, 'eps': hexpair(eps), 'anchor_source': anchor_source,
        'eps3_in': hexpair(eps3), 'z': hexpair(z), 'z_source': z_source,
        'norm_symbol': ref.qr_symbol(ref.r_norm(z, n, c), n),
        'sigma': sigma, 'u': u, 's': format(s, 'x'), 'delta': delta,
        'T0': hexpair(ref.r_pow(z, s // 8, n, c)),
        'T': hexpair(ref.r_pow(z, m // 8, n, c)),
        'z_pow_n': hexpair(ref.r_pow(z, n, n, c)),
        'w': hexpair(ref.r_pow(z, (n * n - 1) // 8, n, c)),
        'y': hexpair(ref.r_pow(z, r, n, c)),
        'i': det.get('i'),
        'round_sqft3': code, 'eps3_out': hexpair(out),
        'round_sqft': ref.sqft_round(n, c, eps, z),
    }


def mode_vectors(args):
    import json
    out_path, seed = args[0], int(args[1])
    sizes = [int(x) for x in args[2].split(',')] if len(args) > 2 else \
        [64, 96, 128, 192, 256, 384, 512, 768, 1024, 1536, 2048]
    rnd = random.Random(seed)
    vecs = []
    for bits in sizes:
        for r8 in (1, 3, 5, 7):
            # primes
            while True:
                p = random_prime(bits, rnd)
                if p % 8 == r8 and p % 3 != 0:
                    break
            mr = ref.mr2(p)
            c, eps, one = mr['c'], mr['eps'], ref.r_one(p)
            g = ref.SplitMix64(rnd.getrandbits(64))
            z, _ = ref.sample_z(p, c, g)
            vecs.append(vector(len(vecs), 'prime', p, None, c, eps, one, z, 'uniform', 'startup', mr))
            st = vecs[-1]['eps3_out']
            st = (int(st[0], 16), int(st[1], 16))
            z, _ = ref.sample_z(p, c, g)
            vecs.append(vector(len(vecs), 'prime', p, None, c, eps, st, z, 'uniform', 'startup', mr))
            # composites
            n, fac, c = structured_composite(bits, r8, rnd)
            mr = ref.mr2(n, c=c) if n % 8 == 1 else ref.mr2(n)
            one = ref.r_one(n)
            g = ref.SplitMix64(rnd.getrandbits(64))
            z, _ = ref.sample_z(n, c, g)
            anchor = mr['eps'] if mr['ok'] else None
            hs = []
            for _ in range(400):
                h = h_element(n, fac, c, rnd)
                if ref.qr_symbol(ref.r_norm(h, n, c), n) != -1:
                    continue
                w = ref.r_pow(h, (n * n - 1) // 8, n, c)
                if ref.r_pow(w, 4, n, c) == (n - 1, 0):
                    hs.append((h, w))
                if len(hs) >= 12:
                    break
            if not hs:
                raise RuntimeError('no element of order 8 found')
            own_h, own_w = hs[0]
            if anchor is None:
                anchor, src = own_w, 'constructed'
            else:
                src = 'startup'
            vecs.append(vector(len(vecs), 'composite', n, fac, c, anchor, one, z, 'uniform', src, mr))
            vecs.append(vector(len(vecs), 'composite', n, fac, c, own_w, one, own_h, 'constructed',
                               'constructed', mr))
            # a learned root of Phi_3 from another element of the same class, if any
            st = one
            same = [h for h, w in hs if w in ref.anchor_set(own_w, n, c)]
            for h in same:
                code, out = ref.sqft3_round(n, c, own_w, one, h)
                if code == 'pass' and out != one:
                    st = out
                    break
            h2 = same[-1] if same else own_h
            vecs.append(vector(len(vecs), 'composite', n, fac, c, own_w, st, h2, 'constructed',
                               'constructed', mr))
            other = [w for h, w in hs if w not in ref.anchor_set(own_w, n, c)]
            eps_bad = other[0] if other else own_w
            vecs.append(vector(len(vecs), 'composite', n, fac, c, eps_bad, one, own_h, 'constructed',
                               'constructed', mr))
            print('bits %4d class %d: n has %d bits, codes %s' % (
                bits, r8, n.bit_length(), [v['round_sqft3'] for v in vecs[-6:]]), flush=True)
    with open(out_path, 'w') as f:
        for v in vecs:
            f.write(json.dumps(v, separators=(',', ':')) + '\n')
    print('RESULT vectors: %d vectors' % len(vecs))


def mode_checkvectors(args):
    """recompute every vector with the C program (modes rounds and startup) and with the
    one-exponentiation model of the reference"""
    import json
    vecs = [json.loads(l) for l in open(args[0])]
    lines = []
    for v in vecs:
        lines.append('%s %d %s %s %s %s %s %s' % (v['n'], v['c'], v['eps'][0], v['eps'][1],
                                                 v['eps3_in'][0], v['eps3_in'][1], v['z'][0], v['z'][1]))
    out = subprocess.run([BIN, 'rounds'], input='\n'.join(lines) + '\n', capture_output=True,
                         text=True, check=True).stdout.splitlines()
    st = subprocess.run([BIN, 'startup'], input='\n'.join(v['n'] for v in vecs) + '\n',
                        capture_output=True, text=True, check=True).stdout.splitlines()
    bad = 0
    codes = {v: k for k, v in ref.CODES.items()}
    for v, o, s in zip(vecs, out, st):
        f = o.split()
        exp = [str(ref.CODES[v['round_sqft3']]), str(-1 if v['i'] is None else v['i'])]
        exp += v['eps3_out'] if v['eps3_out'] else ['-', '-']
        exp += v['T0'] + v['T'] + [str(ref.CODES[v['round_sqft']])]
        sv = v['startup']
        sexp = ['pass', str(sv['c']), sv['alpha']] + sv['eps'] if sv['verdict'] == 'pass' else None
        sgot = s.split()
        n = int(v['n'], 16)
        model = ref.sqft3_round_fast(n, v['c'], tuple(int(x, 16) for x in v['eps']),
                                     tuple(int(x, 16) for x in v['eps3_in']),
                                     tuple(int(x, 16) for x in v['z']))
        mok = model[0] == v['round_sqft3'] and hexpair(model[1]) == v['eps3_out'] and \
            hexpair(model[2]['T0']) == v['T0'] and hexpair(model[2]['T']) == v['T']
        sok = (sgot == sexp) if sexp else (sgot[0] == 'fail')
        if f != exp or not sok or not mok:
            bad += 1
            print('MISMATCH id', v['id'], f[:3], exp[:3], sgot[:3], sexp, mok)
    kinds = {}
    for v in vecs:
        key = (v['kind'], v['round_sqft3'])
        kinds[key] = kinds.get(key, 0) + 1
    print('vectors:', len(vecs), 'by (kind, round):', sorted(kinds.items()))
    print('bits:', min(v['bits'] for v in vecs), '..', max(v['bits'] for v in vecs),
          ' classes mod 8:', sorted({v['n_mod_8'] for v in vecs}))
    print('RESULT checkvectors: %s (%d mismatches)' % ('PASS' if bad == 0 else 'FAIL', bad))


# --------------------------------------------------------------------------------------
# Monte Carlo campaign (spec 8.3)
# --------------------------------------------------------------------------------------

BOUND_SQFT = Fraction(1, 4096)
BOUND_SQFT3 = Fraction(16, 331776)


def exact_interval(k, n, conf=0.95):
    """two-sided exact binomial interval for k successes in n trials"""
    from scipy.stats import beta
    a = 1 - conf
    lo = 0.0 if k == 0 else float(beta.ppf(a / 2, k, n - k + 1))
    hi = 1.0 if k == n else float(beta.ppf(1 - a / 2, k + 1, n - k))
    return lo, hi


def read_families(path):
    rows = []
    for line in open(path):
        f = line.split()
        fac = {}
        for part in f[2].split('*'):
            if '^' in part:
                p, e = part.split('^')
                fac[int(p)] = int(e)
            else:
                fac[int(part)] = 1
        rows.append({'n': int(f[0]), 'c': int(f[1]), 'fac': fac, 'sqft': Fraction(f[3]),
                     'sqft3': Fraction(f[4]), 'rate': Fraction(f[5]), 'classes': int(f[6]),
                     'mr2': int(f[7]), 'least': int(f[8]), 'family': f[9]})
    return rows


def run_mc(n, c, trials, seed):
    p = subprocess.run([BIN, 'mc', format(n, 'x'), str(c), str(trials), str(seed)],
                       capture_output=True, text=True, check=True)
    head = p.stdout.splitlines()[0]
    d = {}
    for kv in head.split()[1:]:
        if '=' in kv:
            k, v = kv.split('=', 1)
            d[k] = v
    classes = []
    for ln in p.stdout.splitlines()[1:]:
        f = ln.split()
        if f and f[0] == 'class':
            kv = dict(x.split('=') for x in f[2:5])
            classes.append((int(kv['sqft']), int(kv['sqft3']), '(MR2' in ln))
    return d, classes


def select_targets(rows, rnd):
    """the most dangerous rows by exact value, plus samples from every family"""
    by3 = sorted(rows, key=lambda r: r['sqft3'], reverse=True)
    by1 = sorted(rows, key=lambda r: r['sqft'], reverse=True)
    mr = sorted([r for r in rows if r['mr2']], key=lambda r: r['sqft3'], reverse=True)
    chosen, seen = [], set()

    def take(r, trials, why):
        key = (r['n'], r['c'])
        if key not in seen:
            seen.add(key)
            chosen.append((r, trials, why))
    for r in by3[:8]:
        take(r, 10 ** 7, 'top SQFT3')
    for r in by1[:8]:
        take(r, 10 ** 7, 'top SQFT')
    for r in mr[:6]:
        take(r, 10 ** 7, 'top with start-up passing')
    for r in by3[8:30]:
        take(r, 10 ** 6, 'next SQFT3')
    fams = sorted({r['family'] for r in rows})
    for fam in fams:
        fr = sorted([r for r in rows if r['family'] == fam], key=lambda r: r['sqft3'], reverse=True)
        for r in fr[:3]:
            take(r, 10 ** 6, 'family top')
        for r in rnd.sample(fr, min(3, len(fr))):
            take(r, 10 ** 6, 'family sample')
    return chosen


def sqft_domain_targets():
    """composites with prime factors in [23, 200): SQFT's own domain (no factor < 20),
    where its real worst case is closest to 2^-12"""
    out = []
    for n, c, fac in ((1189, 2, {29: 1, 41: 1}), (8149, 2, {29: 1, 281: 1}), (3277, 2, {29: 1, 113: 1}),
                      (2231, -1, {23: 1, 97: 1}), (5983, -1, {31: 1, 193: 1})):
        d = ref.exact_round(n, c, fac)
        mr = ref.mr2(n)
        out.append(({'n': n, 'c': c, 'fac': fac, 'family': 'SQFT_domain_(factors_23..199)',
                     'sqft': d['sqft'], 'sqft3': d['sqft3'], 'rate': d['rate'], 'classes': d['classes'],
                     'mr2': int(mr['ok']), 'least': 1}, 10 ** 7, 'SQFT domain'))
    return out


def mode_campaign(args):
    """rates are per trial that produced an element of U_-1 (trials minus the trials that
    stopped because the symbol of N(z) was 0): the paper's round draws z uniformly from
    U_-1, and stopping with 'composite' can only lower the acceptance"""
    fam_path, out_path, seed = args[0], args[1], int(args[2])
    scale = float(args[3]) if len(args) > 3 else 1.0
    rnd = random.Random(seed)
    rows = read_families(fam_path)
    targets = select_targets(rows, rnd) + sqft_domain_targets()
    out = open(out_path, 'w')
    hdr = ('n factors c family why trials zgcd_stops | exact_sqft exact_sqft3 classes | max_class_sqft '
           'max_class_sqft3 pooled_sqft pooled_sqft3 mr2_class_sqft3 | rate_max_sqft3 '
           'ci95_hi_max_sqft3 rate_max_sqft ci95_hi_max_sqft | verdict')
    out.write(hdr + '\n')
    worst = []
    for idx, (r, trials, why) in enumerate(targets):
        trials = max(1000, int(trials * scale))
        d, cls = run_mc(r['n'], r['c'], trials, seed * 1000 + idx)
        N = int(d['trials']) - int(d['zgcd'])
        k1 = max([x[0] for x in cls], default=0)
        k3 = max([x[1] for x in cls], default=0)
        pooled1 = sum(x[0] for x in cls)
        pooled3 = sum(x[1] for x in cls)
        mrk = [x[1] for x in cls if x[2]]
        lo3, hi3 = exact_interval(k3, N)
        lo1, hi1 = exact_interval(k1, N)
        # pooled: every compatible class has the same exact probability (spec 6.2)
        ncls = max(r['classes'], 1)
        e1, e3 = float(r['sqft']) * N, float(r['sqft3']) * N
        # significance against the bounds and consistency with the exact value; on SQFT's
        # own domain only the SQFT bound applies
        sqft_only = r['family'].startswith('SQFT_domain')
        below = hi1 < float(BOUND_SQFT) and (sqft_only or hi3 < float(BOUND_SQFT3))
        lo_p3, hi_p3 = exact_interval(pooled3, N * ncls)
        lo_p1, hi_p1 = exact_interval(pooled1, N * ncls)
        consistent = lo_p3 <= float(r['sqft3']) <= hi_p3 and lo_p1 <= float(r['sqft']) <= hi_p1
        verdict = ('below-bounds' if below else 'NOT-BELOW-BOUND') + (',exact-consistent' if consistent
                                                                       else ',EXACT-MISMATCH')
        fac = '*'.join('%d^%d' % (p, e) if e > 1 else str(p) for p, e in sorted(r['fac'].items()))
        line = ('%d %s %d %s %s %d %s | %.4e %.4e %d | %d %d %d/%d %d/%d %s | %.3e %.3e %.3e %.3e | %s' % (
            r['n'], fac, r['c'], r['family'], why.replace(' ', '_'), N, d['zgcd'], float(r['sqft']), float(r['sqft3']),
            r['classes'], k1, k3, pooled1, ncls, pooled3, ncls, (str(mrk[0]) if mrk else '-'),
            k3 / N, hi3, k1 / N, hi1, verdict))
        out.write(line + '\n')
        out.flush()
        print(line, flush=True)
        worst.append((k3 / N, k1 / N, r['n'], sqft_only, hi3, hi1))
    big = [w for w in worst if not w[3]]
    dom = [w for w in worst if w[3]]
    w3 = max(big)
    w1 = max(big, key=lambda w: w[1])
    out.write('no factor below 200: largest observed one-class SQFT3 rate %.3e (CI95 upper %.3e) at n=%d; '
              'largest SQFT rate %.3e (CI95 upper %.3e) at n=%d\n' % (w3[0], w3[4], w3[2], w1[1], w1[5], w1[2]))
    if dom:
        wd = max(dom, key=lambda w: w[1])
        out.write('SQFT domain (factors 23..199): largest observed one-class SQFT rate %.3e (CI95 upper %.3e) '
                  'at n=%d\n' % (wd[1], wd[5], wd[2]))
    out.close()
    print('RESULT campaign: %d targets' % len(targets))


def complete_test_probability(n, fac, test):
    """exact acceptance probability of the complete test with t = 1 and the rule 'least'
    (trial division, start-up, one round); spec 6"""
    if any(p < (200 if test == 'sqft3' else 20) for p in fac):
        return Fraction(0)
    c = startup_c(n)
    if c is None:
        return Fraction(0)
    st = ref.mr2(n, c=c) if n % 8 == 1 else ref.mr2(n)
    if not st['ok']:
        return Fraction(0)
    if n % 4 == 3 and 2 * st['alpha'] ** 2 % n != (1 if n % 8 == 7 else n - 1):
        return Fraction(0)            # wrong sign: eps^n = -conj(eps), nothing accepted (spec 3.2)
    d = ref.exact_round(n, c, fac)
    return d['sqft3'] if test == 'sqft3' else d['sqft']


def mode_randomtrials(args):
    """one complete decision (t = 1, rule 'least') per fresh random product of nprimes
    primes of 8 to 20 bits (all > 200); observed acceptances against the exact sum"""
    from sympy import primerange
    count, nprimes, seed = int(args[0]), int(args[1]), int(args[2])
    rnd = random.Random(seed)
    pool = list(primerange(211, 1 << 20))
    lines, exp3, exp1, max3, max1 = [], Fraction(0), Fraction(0), (Fraction(0), 0), (Fraction(0), 0)
    for k in range(count):
        ps = set()
        while len(ps) < nprimes:
            ps.add(rnd.choice(pool))
        n = 1
        for p in ps:
            n *= p
        fac = {p: 1 for p in ps}
        p3 = complete_test_probability(n, fac, 'sqft3')
        p1 = complete_test_probability(n, fac, 'sqft')
        exp3 += p3
        exp1 += p1
        max3 = max(max3, (p3, n))
        max1 = max(max1, (p1, n))
        lines.append('%x %d 1 sqft3 least' % (n, 3 * k + 1))
        lines.append('%x %d 1 sqft least' % (n, 3 * k + 2))
    proc = subprocess.Popen([BIN, 'decide'], stdin=subprocess.PIPE, stdout=subprocess.PIPE, text=True)
    out, _ = proc.communicate('\n'.join(lines) + '\n')
    acc3 = acc1 = 0
    reasons = {}
    for i, ln in enumerate(out.splitlines()):
        if ln.startswith('RESULT'):
            continue
        f = ln.split()
        test = 'sqft3' if i % 2 == 0 else 'sqft'
        reasons[(test, f[1])] = reasons.get((test, f[1]), 0) + 1
        if f[0] == 'prime':
            if test == 'sqft3':
                acc3 += 1
            else:
                acc1 += 1
    lo3, hi3 = exact_interval(acc3, count)
    lo1, hi1 = exact_interval(acc1, count)
    print('randomtrials: %d trials, %d primes of 8-20 bits each' % (count, nprimes))
    print('  SQFT3 t=1: accepted %d (expected %.4f from the exact values), rate CI95 [%.2e, %.2e]; '
          'largest exact value %.3e at n=%d' % (acc3, float(exp3), lo3, hi3, float(max3[0]), max3[1]))
    print('  SQFT  t=1: accepted %d (expected %.4f), rate CI95 [%.2e, %.2e]; largest exact value %.3e at n=%d'
          % (acc1, float(exp1), lo1, hi1, float(max1[0]), max1[1]))
    print('  reasons:', sorted(reasons.items()))
    print('RESULT randomtrials: done')


def mode_compare(args):
    a = [l for l in open(args[0]) if not l.startswith('RESULT')]
    b = [l for l in open(args[1]) if not l.startswith('RESULT')]
    diff = sum(1 for x, y in zip(a, b) if x != y) + abs(len(a) - len(b))
    for i, (x, y) in enumerate(zip(a, b)):
        if x != y:
            print('first difference at line', i + 1)
            print(' A:', x.strip()[:300])
            print(' B:', y.strip()[:300])
            break
    print('compare: %d and %d lines, %d differences' % (len(a), len(b), diff))
    print('RESULT compare: %s' % ('IDENTICAL' if diff == 0 else 'DIFFERENT'))


def main(argv):
    global BIN
    if '--bin' in argv:
        i = argv.index('--bin')
        BIN = argv[i + 1]
        argv = argv[:i] + argv[i + 2:]
    mode = argv[1]
    if mode == 'exhaust':
        mode_exhaust(argv[2:])
    elif mode == 'roundsgen':
        mode_roundsgen(argv[2:])
    elif mode == 'compare':
        mode_compare(argv[2:])
    elif mode == 'families':
        mode_families(argv[2:])
    elif mode == 'vectors':
        mode_vectors(argv[2:])
    elif mode == 'campaign':
        mode_campaign(argv[2:])
    elif mode == 'randomtrials':
        mode_randomtrials(argv[2:])
    elif mode == 'checkvectors':
        mode_checkvectors(argv[2:])
    else:
        raise SystemExit('unknown mode')


if __name__ == '__main__':
    main(sys.argv)
