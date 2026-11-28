"""Differential test: mine.py against ../sqft3_ref.py.

  python3 difftest.py decisions SEED COUNT   complete decisions, identical random streams
  python3 difftest.py rounds    SEED COUNT   round inputs (n, c, eps, eps3, z)

Complete decisions: both programs get their own Recorder around SplitMix64(seed); the
verdict, the reason, MR2's c and eps, every round's z, code and index i, and the full
list of randbelow calls (bound and value) must be identical.
Rounds: my literal round and my section-4 chain against the reference's literal round
and its fast round (with and without the third-root test)."""
import math
import os
import random
import sys
import time
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import sqft3_ref as R  # noqa: E402

import gen_inputs as G  # noqa: E402
import mine  # noqa: E402


def norm_verdict(v):
    if v[0] == 'probably prime':
        return ('prime', 'pass')
    return tuple(v)


def euler2_psp(limit):
    out = []
    for n in range(9, limit, 2):
        if n % 3 == 0 and n != 3:
            pass
        j = mine.jacobi(2, n)
        if pow(2, (n - 1) // 2, n) == j % n and not G.sympy.isprime(n):
            out.append(n)
    return out


def cgcd_composite(rnd, p):
    odd_primes = [l for l in range(3, p) if G.sympy.isprime(l)]
    while True:
        q8 = rnd.choice([1, 3, 5, 7])
        if (p * q8) % 8 != 1:
            continue
        residues, moduli = [q8], [8]
        for l in odd_primes:
            target = mine.jacobi(l, p)          # want (l/q) = (l/p)
            if q8 % 4 == 3 and l % 4 == 3:
                target = -target                # reciprocity: (l/q) = -(q/l)
            while True:
                r = rnd.randrange(1, l)
                if mine.jacobi(r, l) == target:
                    break
            residues.append(r)
            moduli.append(l)
        Rr, M = 0, 1
        for r, m in zip(residues, moduli):
            Rr = Rr + M * (((r - Rr) * pow(M, -1, m)) % m)
            M *= m
        k = rnd.randrange(1, 1 << 20)
        for _ in range(100000):
            q = Rr + k * M
            if G.sympy.isprime(q):
                n = p * q
                assert n % 8 == 1 and all(mine.jacobi(c, n) == 1 for c in range(3, p))
                return n
            k += 1


def decision_inputs(rnd, count):
    psp = euler2_psp(300000)
    items = []
    # deterministic block: all n in (20, 2500] for SQFT, odd n in (200, 2500] for SQFT3
    for n in range(21, 2501):
        for rule in ('least', 'random'):
            items.append((n, 'sqft', rnd.choice([1, 2, 3]), rule))
            if n > 200 and n % 2:
                items.append((n, 'sqft3', rnd.choice([1, 2, 3]), rule))
    psp23 = [m for m in psp if all(m % p for p in mine.SMALL20) and m % 8 in (3, 5, 7)]
    kinds = ['prime', 'prime', 'randodd', 'square', 'psp', 'psp', 'struct', 'cgcd', 'psp23']
    while len(items) < count:
        kind = rnd.choice(kinds)
        bits = rnd.choice([10, 12, 16, 20, 24, 32, 40, 48, 64, 64, 96, 128, 160, 192, 256])
        if kind == 'prime':
            n = G.rand_prime(rnd, bits)
        elif kind == 'randodd':
            n = rnd.getrandbits(bits) | (1 << (bits - 1)) | 1
        elif kind == 'square':
            p = G.rand_prime(rnd, max(5, bits // 2))
            n = p * p if rnd.random() < 0.7 else p * p * G.rand_prime(rnd, max(5, bits // 4)) ** 2
        elif kind == 'psp':
            n = rnd.choice(psp)
        elif kind == 'struct':
            p, q = G.structured_pair(rnd, max(6, bits // 2), rnd.choice(['divides', 'near']))
            n = p * q
        elif kind == 'cgcd':
            # n = p q = 1 mod 8 with (l/n) = +1 for every prime l < p, so that the rule
            # 'least' meets the factor p (symbol 0, reason cgcd); built by reciprocity + CRT
            p = rnd.choice([23, 29, 31, 37, 41, 43, 211, 223, 227])
            n = cgcd_composite(rnd, p)
        else:
            # base-2 Euler pseudoprime without factors below 23 (MR2 passes for n = 3 mod 4
            # and n = 5 mod 8), so that the sampler can meet a factor (zgcd)
            n = rnd.choice(psp23)
        if n <= 20:
            continue
        test = rnd.choice(['sqft', 'sqft3'])
        if test == 'sqft3' and (n <= 200 or n % 2 == 0):
            test = 'sqft'
        items.append((n, test, rnd.choice([1, 1, 2, 3]), rnd.choice(['least', 'random'])))
    return items[:max(count, 0)] if count < len(items) else items


def run_decisions(seed, count):
    rnd = random.Random(seed)
    items = decision_inputs(rnd, count)
    stats = Counter()
    mism = []
    t0 = time.time()
    for idx, (n, test, t, rule) in enumerate(items):
        s = rnd.getrandbits(64)
        rm = mine.Recorder(mine.SplitMix64(s))
        rr = mine.Recorder(mine.SplitMix64(s))
        tm, tr = [], []
        if test == 'sqft':
            vm = mine.sqft(n, t, rm, rule, trace=tm)
            vr = R.sqft(n, t, rr, rule, trace=tr)
        else:
            vm = mine.sqft3(n, t, rm, rule, trace=tm)
            vr = R.sqft3(n, t, rr, rule, trace=tr)
        vm = norm_verdict(vm)
        vr = tuple(vr)
        # traces
        m_mr2 = [x for x in tm if x[0] == 'mr2']
        r_mr2 = [x for x in tr if x[0] == 'mr2']
        m_c = m_mr2[0][3] if m_mr2 and m_mr2[0][1] == 'pass' else None
        r_c = r_mr2[0][1].get('c') if r_mr2 and r_mr2[0][1].get('ok') else None
        m_rounds = [(x[1], x[2], x[3] if len(x) > 3 else None) for x in tm if x[0] == 'z']
        r_rounds = [(x[1], x[2], x[3] if len(x) > 3 else None) for x in tr if x[0] == 'round']
        if test == 'sqft':
            m_rounds = [(a, b, None) for a, b, _ in m_rounds]
            r_rounds = [(a, b, None) for a, b, _ in r_rounds]
        ok = (vm == vr) and (rm.log == rr.log) and (m_c == r_c)
        # rounds: the reference may trace a zgcd stop differently; compare passed/failed rounds
        if [x for x in m_rounds if x[1] != 'zgcd'] != [x for x in r_rounds if x[1] != 'zgcd']:
            ok = False
        stats[(test, vm[0], vm[1])] += 1
        if not ok:
            mism.append(dict(n=n, test=test, t=t, rule=rule, seed=s, mine=vm, ref=vr,
                             m_c=m_c, r_c=r_c, m_rounds=m_rounds, r_rounds=r_rounds,
                             logs_equal=rm.log == rr.log, m_trace=tm, r_trace=tr))
        if idx % 5000 == 0:
            print(f"[{idx}/{len(items)}] {time.time() - t0:.0f}s mism={len(mism)}", flush=True)
    print("DECISIONS", len(items), "mismatches", len(mism))
    for k, v in sorted(stats.items()):
        print("  ", k, v)
    for x in mism[:30]:
        print("MISMATCH", x)
    return len(mism)


def run_rounds(seed, count):
    rnd = random.Random(seed)
    items = []
    t0 = time.time()
    bits_list = [24, 32, 48, 64, 96, 128, 192, 256]
    while len(items) < count:
        r = rnd.random()
        if r < 0.30:
            items += G.prime_round_inputs(rnd, rnd.choice(bits_list + [20, 30, 40]), 3)
        elif r < 0.90:
            items += G.composite_round_inputs(rnd, rnd.choice([12, 16, 20, 24, 32, 48, 64]), 24)
        else:
            items += G.random_composite_round_inputs(rnd, rnd.choice(bits_list), 6)
    items = items[:count]
    print(f"generated {len(items)} round inputs in {time.time() - t0:.0f}s", flush=True)
    stats = Counter()
    mism = []
    t0 = time.time()
    for idx, d in enumerate(items):
        n, c, eps, eps3, z = d['n'], d['c'], d['eps'], d['eps3'], d['z']
        # mine, literal
        o3, i, new = mine.sqft3_round(n, c, eps, eps3, z)
        o1 = mine.sqft_round(n, c, eps, z)
        # mine, chain (needs gcd(n, 6) = 1)
        co3, ci, cnew, co1, info = mine.sqft3_round_chain(n, c, eps, eps3, z)
        # reference, literal
        det = {}
        ro3, rnew = R.sqft3_round(n, c, eps, eps3, z, details=det)
        ri = det.get('i')
        ro1 = R.sqft_round(n, c, eps, z)
        # reference, fast
        fo3, fnew, finfo = R.sqft3_round_fast(n, c, eps, eps3, z, third=True)
        fo1, _fn, _fi = R.sqft3_round_fast(n, c, eps, eps3, z, third=False)
        res = dict(mine=(o3, i, new, o1), chain=(co3, ci, cnew, co1),
                   ref=(ro3, ri, rnew, ro1), reffast=(fo3, finfo.get('i'), fnew, fo1))
        vals = set(res.values())
        ok = len(vals) == 1
        # T0, T of the chain against the reference fast program's info
        if finfo.get('T0') is not None and finfo['T0'] != info['T0']:
            ok = False
        if finfo.get('T') is not None and finfo['T'] != info['T']:
            ok = False
        stats[(d['src'], o3, o1)] += 1
        if not ok:
            mism.append(dict(inp=d, res=res, T=(info['T0'], info['T'], finfo.get('T0'), finfo.get('T'))))
        if idx % 5000 == 0:
            print(f"[{idx}/{len(items)}] {time.time() - t0:.0f}s mism={len(mism)}", flush=True)
    print("ROUNDS", len(items), "mismatches", len(mism))
    for k, v in sorted(stats.items()):
        print("  ", k, v)
    for x in mism[:30]:
        print("MISMATCH", x)
    return len(mism)


if __name__ == '__main__':
    mode, seed, count = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
    if mode == 'decisions':
        run_decisions(seed, count)
    else:
        run_rounds(seed, count)
