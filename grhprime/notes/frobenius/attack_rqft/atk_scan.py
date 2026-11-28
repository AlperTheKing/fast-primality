#!/usr/bin/env python3
"""Exact acceptance probabilities of one RQFT iteration through the CRT (atk_nt.exact_counts).

  python3 atk_scan.py big2 SECONDS PSTART MMAX   two-prime n = p q, p, q > 50000, structured q
  python3 atk_scan.py small K X                  every n = product of K distinct odd primes <= X
                                                 (no trial division: limit lowered to B0 = p_min - 1)
For every n:
  a_alg = pass_alg / M_alg   exact acceptance probability of the algorithm of spec section 2.1
                             for one iteration, given that the pair search ends (draws in [1, n-1]^2)
  a_src = pass / M           the source's alpha (pairs counted mod n, M(n) of Proposition 2.4)
  q4    = 4 pass / n^2       the quantity the source's lemmas bound
Bounds compared (B0 = p_min - 1, the largest trial-division bound that n survives):
  k = 2: Lemma 2.9 case 1 in its sharp form pass <= (n phi / 4)(1/p + 1/q), and Cor. 2.10: 2/B0
  k = 3: Lemma 2.11: 4/B0^2 + 3(B0^2+1)/(2(B0^4 - 3 B0^2))
  k odd >= 5: Lemma 2.12: 2^-(3k-2) + 2^-(4k-3) + 4/B0^2
  k even >= 4: Cor. 2.10: 2/B0
"""
import itertools
import json
import math
import os
import sys
import time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import atk_nt as T
from sympy import isprime, nextprime, primerange


def lemma_bound(k, B0):
    if k % 2 == 0:
        return 2.0 / B0
    if k == 3:
        return 4.0 / B0 ** 2 + 3.0 * (B0 ** 2 + 1) / (2.0 * (B0 ** 4 - 3 * B0 ** 2))
    return 2.0 ** -(3 * k - 2) + 2.0 ** -(4 * k - 3) + 4.0 / B0 ** 2


def rates(ps):
    ps = sorted(ps)
    e = T.exact_counts(ps)
    n = e['n']
    phi = 1
    for p in ps:
        phi *= p - 1
    out = dict(n=n, ps=ps, k=len(ps), pass_=e['pass'], pass_alg=e['pass_alg'], M=e['M'], M_alg=e['M_alg'],
               a_alg=e['pass_alg'] / e['M_alg'], a_src=e['pass'] / e['M'], q4=4 * e['pass'] / n ** 2,
               rm1=e['level_rm1'], levels={str(k2): v for k2, v in e['levels'].items() if v})
    B0 = ps[0] - 1
    out['bound'] = lemma_bound(len(ps), B0) if B0 >= 2 else float('inf')
    viol = []
    if out['q4'] >= out['bound'] or out['a_alg'] >= out['bound']:
        viol.append('lemma bound')
    if len(ps) == 2 and 4 * e['pass'] > n * phi * (1 / ps[0] + 1 / ps[1]) * 1.0000001:
        viol.append('Lemma 2.9 case 1 (sharp)')
    if e['level_rm1'] != 0:
        viol.append('level r-1 reached')
    k = len(ps)
    out['pass_inert'] = e['pass_inert']
    split_part = e['pass'] - e['pass_inert']
    if B0 >= 2:
        if k % 2 == 0 and 2 * B0 * split_part >= n * phi:
            viol.append('Lemma 2.9 (k even): split part >= n phi/(2 B0)')
        if k % 2 == 1 and B0 * B0 * split_part >= n * phi:
            viol.append('Lemma 2.9 (k odd): split part >= n phi/B0^2')
    if k % 2 == 1:
        s = (n * n - 1) >> T.v2(n * n - 1)
        G = 1
        for p in ps:
            G *= math.gcd(p * p - 1, s)
        J = min(T.v2(p * p - 1) for p in ps) - 1
        b212 = (1 + (2 ** (J * k) - 1) // (2 ** k - 1)) * G      # times 2^-k
        if e['pass_inert'] * 2 ** k > b212:
            viol.append('Lemma 2.12 count (G form)')
        out['l212_ratio'] = e['pass_inert'] * 2 ** k / b212
        if k == 3:
            kk = 1
            for p in ps:
                kk *= math.gcd(n - p, p * p - 1)
            if 8 * e['pass_inert'] > kk:
                viol.append('Lemma 2.11 count k1 k2 k3 / 8')
            out['l211_ratio'] = 8 * e['pass_inert'] / kk
    if e['M_alg'] * 4 <= n * n:
        viol.append('M_alg <= n^2/4')
    out['viol'] = viol
    return out


def structures(p, mmax):
    out = []
    for m in range(1, mmax + 1):
        out += [('q=m(p-1)+1', m * (p - 1) + 1), ('q=m(p-1)-1', m * (p - 1) - 1),
                ('q=m(p+1)+1', m * (p + 1) + 1), ('q=m(p+1)-1', m * (p + 1) - 1)]
        for g in (1, 2, 4, 8, 24):
            if (p * p - 1) % g == 0:
                L = (p * p - 1) // g
                out += [('q=m(p^2-1)/%d+1' % g, m * L + 1), ('q=m(p^2-1)/%d-1' % g, m * L - 1)]
    out += [('q=p+2', p + 2), ('q=p+4', p + 4), ('q=p+6', p + 6), ('q=2p+1', 2 * p + 1), ('q=2p-1', 2 * p - 1),
            ('q=(p^2+1)/2', (p * p + 1) // 2), ('q=nextprime(p)', nextprime(p))]
    return out


def big2(seconds, pstart, mmax):
    t0 = time.time()
    best = {}
    top = []
    nn = 0
    viol = []
    p = nextprime(pstart)
    hist = {}
    while time.time() - t0 < seconds:
        seen = set()
        for kind, q in structures(p, mmax):
            if q <= p or q in seen or not isprime(q):
                continue
            seen.add(q)
            R = rates([p, q])
            nn += 1
            hb = -99 if R['a_alg'] == 0 else math.floor(math.log10(R['a_alg']))
            hist[hb] = hist.get(hb, 0) + 1
            if R['viol']:
                viol.append((kind, R))
                print('VIOLATION', kind, R, flush=True)
            b = best.get(kind)
            if b is None or R['a_alg'] > b['a_alg']:
                best[kind] = dict(R, count=(b['count'] if b else 0) + 1)
            else:
                b['count'] += 1
            top.append((R['a_alg'], kind, R['ps'], R['q4'], R['a_src']))
            top.sort(reverse=True)
            del top[20:]
        p = nextprime(p)
    print(json.dumps(dict(mode='big2', seconds=round(time.time() - t0), n_count=nn, p_from=pstart, p_to=p, mmax=mmax,
                          violations=len(viol)), sort_keys=True))
    for kind in sorted(best):
        b = best[kind]
        print('%-22s n_count %6d  max a_alg %.3e  (p=%d q=%d)  q4 %.3e  a_src %.3e  a_alg*p_min^2 %.4f' % (
            kind, b['count'], b['a_alg'], b['ps'][0], b['ps'][1], b['q4'], b['a_src'], b['a_alg'] * b['ps'][0] ** 2))
    print('histogram of floor(log10(a_alg)) (-99 = zero):', dict(sorted(hist.items())))
    print('top 20 by a_alg:')
    for a, kind, ps, q4, asrc in top:
        print('  %.4e %-22s %s q4 %.3e a_src %.3e' % (a, kind, ps, q4, asrc))


def small(k, X):
    t0 = time.time()
    primes = [p for p in primerange(3, X + 1)]
    best_by_pmin = {}
    nn = 0
    nviol = 0
    top = []
    for ps in itertools.combinations(primes, k):
        R = rates(list(ps))
        nn += 1
        if R['viol']:
            nviol += 1
            if nviol <= 20:
                print('VIOLATION', R['ps'], R['viol'], 'a_alg %.4g q4 %.4g bound %.4g' % (R['a_alg'], R['q4'], R['bound']), flush=True)
        pm = ps[0]
        b = best_by_pmin.get(pm)
        if b is None or R['a_alg'] > b['a_alg']:
            best_by_pmin[pm] = R
        top.append((R['a_alg'], R['ps'], R['q4'], R['bound']))
        top.sort(reverse=True)
        del top[15:]
    print(json.dumps(dict(mode='small', k=k, X=X, n_count=nn, violations=nviol, seconds=round(time.time() - t0))))
    print('largest a_alg for each smallest prime factor p (B0 = p - 1); a*p^2; ratio to the lemma bound with B0:')
    for pm in sorted(best_by_pmin):
        R = best_by_pmin[pm]
        print('  p_min %4d  max a_alg %.3e at %s  a*p^2 %.4f  q4 %.3e  bound(B0) %.3e  a/bound %.2e' % (
            pm, R['a_alg'], R['ps'], R['a_alg'] * pm ** 2, R['q4'], R['bound'], R['a_alg'] / R['bound']))
    print('top 15 by a_alg:')
    for a, ps, q4, bd in top:
        print('  %.4e %s q4 %.3e bound %.3e' % (a, ps, q4, bd))


def bigk(k, seconds, lo, hi, filt, seed):
    """Random k-sets of distinct primes in (lo, hi]; filt 'all' or 'pm3mod8' (every p = +-3 mod 8,
    so J = 2 as in the worst case of Lemma 2.12) or 'chernick' (k = 3, (6m+1)(12m+1)(18m+1))."""
    import random
    rng = random.Random(seed)
    t0 = time.time()
    primes = [p for p in primerange(lo + 1, hi + 1) if filt != 'pm3mod8' or p % 8 in (3, 5)]
    nn = 0
    nviol = 0
    top = []
    hist = {}
    worst212 = 0.0
    while time.time() - t0 < seconds:
        if filt == 'chernick':
            m = rng.randrange((lo - 1) // 6 + 1, (hi - 1) // 6 + 1)
            ps = [6 * m + 1, 12 * m + 1, 18 * m + 1]
            if not all(isprime(p) for p in ps):
                continue
        else:
            ps = rng.sample(primes, k)
        R = rates(ps)
        nn += 1
        if R['viol']:
            nviol += 1
            print('VIOLATION', R['ps'], R['viol'], flush=True)
        hb = -99 if R['a_alg'] == 0 else math.floor(math.log10(R['a_alg']))
        hist[hb] = hist.get(hb, 0) + 1
        worst212 = max(worst212, R.get('l212_ratio', 0.0))
        top.append((R['a_alg'], R['ps'], R['q4'], R['pass_inert']))
        top.sort(reverse=True)
        del top[10:]
    print(json.dumps(dict(mode='bigk', k=k, lo=lo, hi=hi, filt=filt, n_count=nn, violations=nviol,
                          seconds=round(time.time() - t0), max_lemma212_count_ratio=worst212)))
    print('histogram of floor(log10(a_alg)) (-99 = zero):', dict(sorted(hist.items())))
    for a, ps, q4, pin in top:
        print('  %.4e %s q4 %.3e all-inert passing pairs %d' % (a, ps, q4, pin))


if __name__ == '__main__':
    mode = sys.argv[1]
    if mode == 'big2':
        big2(float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]))
    elif mode == 'small':
        small(int(sys.argv[2]), int(sys.argv[3]))
    elif mode == 'bigk':
        bigk(int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5]), sys.argv[6], int(sys.argv[7]))
