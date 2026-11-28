"""Driver for exact_count.c.

  python3 exact_driver.py validate OUT.jsonl          brute force vs dlog on small n
  python3 exact_driver.py pairs LO HI OUT.jsonl       all n = p q, LO <= p < q <= HI
  python3 exact_driver.py triples LO HI OUT.jsonl     all n = p q r, LO <= p < q < r <= HI
  python3 exact_driver.py list OUT.jsonl < factor lists (one squarefree n per line)

For each n every c the start-up can use is covered: c = -1 (n = 3 mod 4), c = 2
(n = 5 mod 8); for n = 1 mod 8 every inert/split pattern with (c/n) = -1, each realized
by its least c >= 3 (the rule 'least' c is one of them).  For each (n, c) the record has
the exact counts for the MR2 anchor (when MR2 passes with this c), the maximum over all
anchors eps with eps^4 = -1, and the prediction of the formulas of spec section 6."""
import itertools
import json
import math
import os
import subprocess
import sys
import time
from fractions import Fraction as F

import sympy

import mine

HERE = os.path.dirname(os.path.abspath(__file__))
BIN = os.path.join(HERE, 'exact_count')


def v(m, p):
    e = 0
    while m % p == 0:
        m //= p
        e += 1
    return e


def formula(n, c, ps):
    """Spec section 6.2 for squarefree n (all exponents 1)."""
    w = len(ps)
    e2 = v(n * n - 1, 2)
    gs, Us, inert = [], [], []
    for p in ps:
        if mine.jacobi(c % p, p) == -1:
            gs.append(math.gcd(n - p, p * p - 1))
            Us.append(p * p - 1)
            inert.append(True)
        else:
            gs.append(math.gcd(n * n - 1, p - 1))
            Us.append((p - 1) ** 2)
            inert.append(False)
    C1 = all(v(g, 2) == e2 for g in gs)
    C3 = sum(1 for p, ine in zip(ps, inert) if ine and v(p * p - 1, 2) == e2) % 2 == 1
    if not (C1 and C3):
        return dict(P8=F(0), sqft3=F(0), A0=F(0), C1=C1, C3=C3)
    P8 = F(1, 8 ** (w - 1))
    for g, U in zip(gs, Us):
        P8 *= F(g, U)
    bs = [v(g, 3) for g in gs]
    B, b = sum(bs), min(bs)
    S = sum(3 ** (w * (k - 1)) for k in range(1, b + 1))
    A0 = P8 / 3 ** B
    return dict(P8=P8, sqft3=A0 * (1 + 2 ** w * S), A0=A0, C1=C1, C3=C3)


def patterns_c(n, ps, cmax=200000):
    """List of (c, how) covering every c the start-up can use."""
    r8 = n % 8
    if r8 in (3, 7):
        return [(-1, 'fixed')]
    if r8 == 5:
        return [(2, 'fixed')]
    least = mine.choose_c(n, 'least', None)
    out = {}
    for c in range(3, cmax):
        if any(c % p == 0 for p in ps):
            continue
        pat = tuple(mine.jacobi(c, p) for p in ps)
        if math.prod(pat) != -1:
            continue
        if pat not in out:
            out[pat] = c
        if len(out) == 2 ** (len(ps) - 1):
            break
    res = []
    for pat, c in sorted(out.items(), key=lambda kv: kv[1]):
        res.append((c, 'least' if (least[0] == 'ok' and least[1] == c) else 'pattern'))
    return res


def mr2_given_c(n, c):
    if n % 8 != 1:
        st = mine.mr2(n, 'least')
        return st
    alpha = pow(c, (n - 1) // 8, n)
    if pow(alpha, 4, n) != n - 1:
        return dict(verdict='fail', reason='mr2', c=c, alpha=alpha, eps=None)
    return dict(verdict='pass', reason='pass', c=c, alpha=alpha, eps=(alpha, 0))


def random_rule_reach(n, ps):
    """Patterns (with MR2 passing) that the rule 'random' can produce: every c in
    [3, C], C = max(64, L^2), with (c/n) = -1."""
    if n % 8 != 1:
        return None
    L = n.bit_length()
    C = max(64, L * L)
    reach = {}
    for c in range(3, C + 1):
        if math.gcd(c, n) != 1 or mine.jacobi(c, n) != -1:
            continue
        pat = tuple(mine.jacobi(c, p) for p in ps)
        ok = mr2_given_c(n, c)['verdict'] == 'pass'
        reach[pat] = reach.get(pat, False) or ok
    return reach


def jobs_for(ps):
    n = math.prod(ps)
    out = []
    reach = random_rule_reach(n, ps)
    for c, how in patterns_c(n, ps):
        st = mr2_given_c(n, c)
        eps = st['eps'] if st['verdict'] == 'pass' else None
        pat = tuple(mine.jacobi(c % p, p) for p in ps)
        out.append(dict(n=n, c=c, ps=ps, how=how, mr2=st['verdict'], eps=eps, pattern=pat,
                        random_rule_mr2_pass=(reach.get(pat) if reach is not None else None)))
    return out


FIELDS = ['n', 'c', 'Um1', 'Z0', 'nanch', 'ncompat', 'sqftMax', 'sqft3Max', 'sqftCmin', 'sqftCmax',
          'sqft3Cmin', 'sqft3Cmax', 'a0Cmax', 'incompatMax', 'mr2Sqft', 'mr2Sqft3']


def run_bin(mode, jobs):
    lines = []
    for j in jobs:
        e0, e1 = (j['eps'] if j['eps'] is not None else (-1, -1))
        lines.append(f"{mode} {j['n']} {j['c']} {len(j['ps'])} {' '.join(map(str, j['ps']))} {e0} {e1}")
    out = subprocess.run([BIN], input='\n'.join(lines) + '\n', capture_output=True, text=True)
    if out.returncode != 0:
        raise RuntimeError(out.stderr)
    res = []
    for line in out.stdout.strip().split('\n'):
        parts = line.split()
        d = {}
        for k, x in zip(FIELDS, parts):
            d[k] = None if x == '-' else int(x)
        res.append(d)
    if len(res) != len(jobs):
        raise RuntimeError("count mismatch")
    return res


def record(j, r):
    n, c, ps = j['n'], j['c'], j['ps']
    assert r['n'] == n and r['c'] == c
    fm = formula(n, c, ps)
    Um1 = r['Um1']
    rec = dict(n=n, c=c, ps=ps, how=j['how'], pattern=j['pattern'], mr2=j['mr2'],
               random_rule_mr2_pass=j['random_rule_mr2_pass'], **{k: r[k] for k in FIELDS[2:]})
    rec['p_sqft_max'] = r['sqftMax'] / Um1
    rec['p_sqft3_max'] = r['sqft3Max'] / Um1
    rec['formula_ok'] = (F(r['sqftCmax'], Um1) == fm['P8'] and F(r['sqft3Cmax'], Um1) == fm['sqft3']
                         and F(r['a0Cmax'], Um1) == fm['A0'])
    if r['ncompat'] == 0:
        rec['formula_ok'] = fm['P8'] == 0
    rec['classes_equal'] = (r['sqftCmin'] == r['sqftCmax'] and r['sqft3Cmin'] == r['sqft3Cmax'])
    rec['formula_P8'] = str(fm['P8'])
    rec['formula_sqft3'] = str(fm['sqft3'])
    return rec


def main():
    mode = sys.argv[1]
    if mode == 'validate':
        outpath = sys.argv[2]
        # every squarefree n < 2600 with 2 or 3 prime factors >= 5, gcd(n, 6) = 1
        cases = []
        for n in range(35, 2600, 2):
            if n % 3 == 0:
                continue
            f = sympy.factorint(n)
            if len(f) < 2 or any(e > 1 for e in f.values()):
                continue
            cases.append(sorted(f))
        jobs = [j for ps in cases for j in jobs_for(ps)]
        t0 = time.time()
        rd = run_bin('dlog', jobs)
        t1 = time.time()
        rb = run_bin('brute', jobs)
        t2 = time.time()
        bad = 0
        fbad = 0
        nacc = 0
        with open(outpath, 'w') as fh:
            for j, a, b in zip(jobs, rd, rb):
                same = a == b
                rec = record(j, a)
                rec['brute_equal'] = same
                if not same:
                    bad += 1
                    print("DLOG != BRUTE", j, a, b)
                if not rec['formula_ok']:
                    fbad += 1
                    print("FORMULA MISMATCH", rec)
                if a['sqftMax']:
                    nacc += 1
                fh.write(json.dumps(rec) + '\n')
        print(f"validate: {len(jobs)} (n, c) pairs from {len(cases)} n; dlog {t1 - t0:.1f}s brute {t2 - t1:.1f}s; "
              f"with accepting elements {nacc}; dlog/brute mismatches {bad}; formula mismatches {fbad}")
        return
    if mode in ('pairs', 'triples'):
        lo, hi, outpath = int(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
        P = list(sympy.primerange(lo, hi + 1))
        k = 2 if mode == 'pairs' else 3
        combos = itertools.combinations(P, k)
    else:
        outpath = sys.argv[2]
        combos = [sorted(map(int, line.split())) for line in sys.stdin if line.strip()]
    t0 = time.time()
    batch = []
    total = 0
    with open(outpath, 'w') as fh:
        def flush():
            nonlocal batch, total
            if not batch:
                return
            res = run_bin('dlog', batch)
            for j, r in zip(batch, res):
                fh.write(json.dumps(record(j, r)) + '\n')
            total += len(batch)
            batch = []
            fh.flush()
            print(f"{total} (n,c) done, {time.time() - t0:.0f}s", flush=True)
        for ps in combos:
            ps = list(ps)
            batch.extend(jobs_for(ps))
            if len(batch) >= 400:
                flush()
        flush()
    print(f"DONE {total} (n, c) in {time.time() - t0:.0f}s")


if __name__ == '__main__':
    main()
