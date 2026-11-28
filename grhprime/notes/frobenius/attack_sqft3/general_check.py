"""Exact counts beyond squarefree products of two or three primes:
  * non-squarefree n (prime powers, p^2 q, ...) by brute force over every z mod n,
    including the smallest cases in SQFT's own domain (factors >= 23);
  * four and five prime factors: brute force (n < 9000) and the dlog counter (larger n);
all compared with the formulas of spec section 6 (general exponents) and the bounds.
  python3 general_check.py OUT.jsonl"""
import json
import math
import subprocess
import sys
import time
from fractions import Fraction as F

import sympy

import mine
from exact_driver import FIELDS, BIN, mr2_given_c

B1, B3 = F(1, 4096), F(16, 331776)


def v(m, p):
    e = 0
    while m % p == 0:
        m //= p
        e += 1
    return e


def formula_general(n, c, fac):
    w = len(fac)
    e2 = v(n * n - 1, 2)
    gs, Us, C3 = [], [], 0
    for p, e in fac.items():
        if mine.jacobi(c % p, p) == -1:
            g, U = math.gcd(n - p, p * p - 1), (p * p - 1) * p ** (2 * (e - 1))
            if e % 2 == 1 and v(p * p - 1, 2) == e2:
                C3 ^= 1
        else:
            g, U = math.gcd(n * n - 1, p - 1), (p - 1) ** 2 * p ** (2 * (e - 1))
        gs.append(g)
        Us.append(U)
    Um1 = math.prod(Us) // 2
    if not (all(v(g, 2) == e2 for g in gs) and C3):
        return Um1, F(0), F(0)
    P8 = F(1, 8 ** (w - 1))
    for g, U in zip(gs, Us):
        P8 *= F(g, U)
    bs = [v(g, 3) for g in gs]
    B, b = sum(bs), min(bs)
    S = sum(3 ** (w * (k - 1)) for k in range(1, b + 1))
    return Um1, P8, P8 / 3 ** B * (1 + 2 ** w * S)


def cs_for(n, fac):
    """every c the start-up can use, one per inert/split pattern (n = 1 mod 8)."""
    r8 = n % 8
    if r8 in (3, 7):
        return [-1]
    if r8 == 5:
        return [2]
    ps = sorted(fac)
    seen, out = set(), []
    for c in range(3, 100000):
        if any(c % p == 0 for p in ps):
            continue
        if mine.jacobi(c, n) != -1:
            continue
        pat = tuple(mine.jacobi(c, p) for p in ps)
        if pat not in seen:
            seen.add(pat)
            out.append(c)
        if len(seen) >= 2 ** (len(ps) - 1):
            break
    return out


def run(mode, n, c, ps, eps):
    e0, e1 = eps if eps else (-1, -1)
    line = f"{mode} {n} {c} {len(ps)} {' '.join(map(str, ps))} {e0} {e1}\n"
    out = subprocess.run([BIN], input=line, capture_output=True, text=True)
    if out.returncode:
        raise RuntimeError(out.stderr)
    parts = out.stdout.split()
    return {k: (None if x == '-' else int(x)) for k, x in zip(FIELDS, parts)}


def main(outpath):
    cases = []
    # non-squarefree, small factors (validation of the formula for prime powers)
    for n in [125, 175, 245, 275, 343, 539, 605, 637, 875, 1331, 1375, 1573, 1715, 1925, 2197, 2645, 2695,
              3125, 3179, 3757, 4693, 5819, 6655, 6859, 8575]:
        cases.append(('nonsqfree-small', n))
    # non-squarefree in SQFT's domain (every factor >= 23), smallest cases
    for n in [23 ** 3, 23 ** 2 * 29, 23 * 29 ** 2, 23 ** 2 * 31, 29 ** 3]:
        cases.append(('nonsqfree-sqft-domain', n))
    # four prime factors, brute force range
    for n in [5005, 6545, 7315, 7735, 8645, 8855]:
        cases.append(('w4-small', n))
    # four and five prime factors >= 23 (dlog only)
    P = [int(p) for p in sympy.primerange(23, 140)]
    import itertools
    for combo in itertools.islice(itertools.combinations(P, 4), 0, 3000, 7):
        cases.append(('w4-dlog', math.prod(combo)))
    for combo in itertools.islice(itertools.combinations(P, 5), 0, 3000, 11):
        cases.append(('w5-dlog', math.prod(combo)))
    t0 = time.time()
    bad = 0
    worst = {}
    with open(outpath, 'w') as fh:
        for kind, n in cases:
            if n % 2 == 0 or n % 3 == 0:
                continue
            fac = {int(p): e for p, e in sympy.factorint(n).items()}
            if math.isqrt(n) ** 2 == n:
                continue
            ps = sorted(fac)
            sqfree = all(e == 1 for e in fac.values())
            for c in cs_for(n, fac):
                st = mr2_given_c(n, c)
                eps = st['eps'] if st['verdict'] == 'pass' else None
                Um1f, P8, P3 = formula_general(n, c, fac)
                rec = dict(kind=kind, n=n, fac={str(k): e for k, e in fac.items()}, c=c, mr2=st['verdict'],
                           formula_P8=str(P8), formula_sqft3=str(P3))
                res = {}
                if n < 30000:
                    res['brute'] = run('brute', n, c, ps, eps)
                if sqfree:
                    res['dlog'] = run('dlog', n, c, ps, eps)
                ok = True
                for meth, r in res.items():
                    rec[meth] = r
                    if r['Um1'] != Um1f:
                        ok = False
                    if r['ncompat'] and (F(r['sqftCmax'], r['Um1']) != P8 or F(r['sqft3Cmax'], r['Um1']) != P3):
                        ok = False
                    if not r['ncompat'] and P8 != 0:
                        ok = False
                    if r['incompatMax'] != 0 or r['sqftCmin'] != r['sqftCmax'] or r['sqft3Cmin'] != r['sqft3Cmax']:
                        ok = False
                if len(res) == 2 and res['brute'] != res['dlog']:
                    ok = False
                rec['ok'] = ok
                if not ok:
                    bad += 1
                    print("MISMATCH", rec, flush=True)
                r = next(iter(res.values()))
                p1, p3 = F(r['sqftMax'], r['Um1']), F(r['sqft3Max'], r['Um1'])
                rec['p_sqft'], rec['p_sqft3'] = float(p1), float(p3)
                key = kind
                if key not in worst or p1 > worst[key][0]:
                    worst[key] = (p1, p3, n, fac, c)
                fh.write(json.dumps(rec) + '\n')
                fh.flush()
    print(f"{len(cases)} n, {time.time() - t0:.0f}s, mismatches (brute/dlog/formula/classes): {bad}")
    for k, (p1, p3, n, fac, c) in worst.items():
        mf = min(fac)
        note = ''
        if mf >= 23:
            note += f' SQFT ratio to 2^-12 {float(p1 / B1):.4f}'
        print(f"  {k:24s} worst SQFT one round {float(p1):.4e} (SQFT3 {float(p3):.4e}) at n={n} {fac} c={c}{note}")


if __name__ == '__main__':
    main(sys.argv[1])
