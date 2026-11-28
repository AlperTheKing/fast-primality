"""Attack (a): look for a prime that SQFT or SQFT3 (as specified) rejects.

  python3 prime_attack.py all LIMIT SEED        every prime 23 <= n < LIMIT (SQFT) and
                                                211 <= n < LIMIT (SQFT3); t = 4 rounds,
                                                rules least and random, SQFT3 also with the
                                                section-4 chain evaluation
  python3 prime_attack.py exhaust LO HI         every z in U_-1 for every prime in [LO, HI]
                                                (exact_count.c brute mode, MR2's anchor,
                                                state 1), and for n = 1 mod 8, n <= 600,
                                                every c in [3, C] with (c/n) = -1
  python3 prime_attack.py special SEED          Fermat, Mersenne, k 2^m +- 1, k 3^m +- 1,
                                                primes with a large least non-residue,
                                                primes just above the limits
"""
import math
import subprocess
import sys
import time
from collections import Counter

import sympy

import mine

BIN = __file__.rsplit('/', 1)[0] + '/exact_count'


def decide_all(n, seed, t=4, chain_too=True):
    """Returns list of (label, verdict, reason) for every decision run on prime n."""
    res = []
    for rule in ('least', 'random'):
        if n > 20:
            v = mine.sqft(n, t, mine.SplitMix64(seed ^ 0x1111 ^ n), rule)
            res.append((f'sqft/{rule}', v))
        if n > 200:
            v = mine.sqft3(n, t, mine.SplitMix64(seed ^ 0x2222 ^ n), rule)
            res.append((f'sqft3/{rule}', v))
            if chain_too:
                v = mine.sqft3(n, t, mine.SplitMix64(seed ^ 0x3333 ^ n), rule, chain=True)
                res.append((f'sqft3chain/{rule}', v))
    return res


def mode_all(limit, seed):
    t0 = time.time()
    bad = []
    stats = Counter()
    for n in sympy.primerange(23, limit):
        n = int(n)
        for label, v in decide_all(n, seed):
            stats[(label, v[0])] += 1
            if v[0] != 'probably prime':
                bad.append((n, label, v))
    print(f"all primes 23 <= n < {limit}: {time.time() - t0:.0f}s")
    for k, x in sorted(stats.items()):
        print("  ", k, x)
    print("REJECTED PRIMES:", len(bad))
    for b in bad[:50]:
        print("  ", b)


def brute_prime_jobs(n, cs):
    out = []
    for c in cs:
        st = mine.mr2(n, 'least') if c is None else None
        if c is None:
            c = st['c']
            eps = st['eps']
        else:
            alpha = pow(c, (n - 1) // 8, n)
            assert pow(alpha, 4, n) == n - 1, (n, c)
            eps = (alpha, 0)
        out.append((n, c, eps))
    return out


def mode_exhaust(lo, hi):
    t0 = time.time()
    jobs = []
    for n in sympy.primerange(lo, hi + 1):
        n = int(n)
        jobs += brute_prime_jobs(n, [None])
        if n % 8 == 1 and n <= 600:
            L = n.bit_length()
            C = max(64, L * L)
            cs = [c for c in range(3, min(C, n - 1) + 1) if mine.jacobi(c, n) == -1]
            least = mine.mr2(n, 'least')['c']
            jobs += brute_prime_jobs(n, [c for c in cs if c != least])
    lines = [f"brute {n} {c} 1 {n} {eps[0]} {eps[1]}" for n, c, eps in jobs]
    out = subprocess.run([BIN], input='\n'.join(lines) + '\n', capture_output=True, text=True)
    if out.returncode:
        print(out.stderr)
        raise SystemExit(1)
    bad = 0
    total_z = 0
    for (n, c, eps), line in zip(jobs, out.stdout.strip().split('\n')):
        f = line.split()
        Um1, Z0, nanch, ncompat = int(f[2]), int(f[3]), int(f[4]), int(f[5])
        mr1, mr3 = int(f[14]), int(f[15])
        total_z += Um1
        ok = (Um1 == (n * n - 1) // 2 and Z0 == 0 and nanch == 4 and ncompat == 4 and mr1 == Um1 and mr3 == Um1)
        if not ok:
            bad += 1
            print("PRIME NOT FULLY ACCEPTED", n, c, line)
    print(f"exhaustive: {len(jobs)} (prime, c) pairs in [{lo}, {hi}], {total_z} elements z, "
          f"{time.time() - t0:.0f}s, failures {bad}")


def special_primes():
    sp = []
    sp += [('fermat', 257), ('fermat', 65537)]
    for e in [5, 7, 13, 17, 19, 31, 61, 89, 107, 127, 521, 607, 1279, 2203, 2281]:
        sp.append((f'mersenne 2^{e}-1', 2 ** e - 1))
    # n = k 2^m + 1 and k 2^m - 1 with large m (smallest odd k giving a prime)
    for m in [10, 16, 20, 32, 40, 63, 64, 65, 100, 128, 129, 200, 255, 256, 300, 400, 512]:
        for sign in (1, -1):
            k = 1
            while not sympy.isprime(k * 2 ** m + sign):
                k += 2
            sp.append((f'{k}*2^{m}{"+" if sign > 0 else "-"}1', k * 2 ** m + sign))
    # n = k 3^m +- 1 (u = v_3(n^2 - 1) >= m large), and k 2^a 3^b +- 1
    for m in [5, 10, 20, 40, 64, 100, 128, 200, 300]:
        for sign in (1, -1):
            k = 2
            while not sympy.isprime(k * 3 ** m + sign):
                k += 2
            sp.append((f'{k}*3^{m}{"+" if sign > 0 else "-"}1', k * 3 ** m + sign))
    for a, b in [(10, 10), (30, 20), (64, 40), (100, 60), (128, 100), (5, 150), (200, 5)]:
        for sign in (1, -1):
            k = 1
            while not sympy.isprime(k * 2 ** a * 3 ** b + sign):
                k += 1
                while k % 2 == 0 or k % 3 == 0:
                    k += 1
            sp.append((f'{k}*2^{a}*3^{b}{"+" if sign > 0 else "-"}1', k * 2 ** a * 3 ** b + sign))
    # primes with a large least quadratic non-residue (candidates from memory, UNVERIFIED;
    # each is checked here, only primes are kept)
    for x in [23, 71, 311, 479, 1559, 5711, 10559, 18191, 31391, 422231, 701399, 366791, 3818929,
              9257329, 22000801, 36415991, 48473881, 120293879, 131486759, 300694799, 2929911599,
              7979490791, 36181961201, 14000080319, 30059924519]:
        if sympy.isprime(x):
            sp.append((f'large-lnr {x}', x))
    # primes = 1 mod 8 whose least c >= 3 with (c/n) = -1 is large: search
    best = []
    for n in sympy.primerange(10 ** 6, 10 ** 6 + 2 * 10 ** 6):
        if n % 8 != 1:
            continue
        c = mine.choose_c(int(n), 'least', None)[1]
        if c >= 37:
            best.append((c, int(n)))
    for c, n in sorted(best)[-8:]:
        sp.append((f'least-c {c}', n))
    # just above the limits
    for n in [23, 29, 31, 37, 41, 43, 211, 223, 227, 229, 233, 239, 241, 251, 257, 263]:
        sp.append(('near-limit', n))
    return sp


def mode_special(seed):
    t0 = time.time()
    sp = special_primes()
    print(f"{len(sp)} special primes generated in {time.time() - t0:.0f}s", flush=True)
    bad = []
    for label, n in sp:
        assert sympy.isprime(n), label
        t1 = time.time()
        seeds = range(8) if n.bit_length() <= 700 else range(2)
        tt = 4 if n.bit_length() <= 700 else 2
        out = Counter()
        for s in seeds:
            for lab, v in decide_all(n, seed + 1000 * s, t=tt, chain_too=n.bit_length() <= 3000):
                out[(lab, v[0])] += 1
                if v[0] != 'probably prime':
                    bad.append((label, n if n < 10 ** 30 else f'{n.bit_length()} bits', lab, v))
        info = mine.mr2(n, 'least')
        sigma, m, u, s_, delta = mine.chain_params(n) if n % 3 else (None, None, None, None, None)
        print(f"{label:28s} bits={n.bit_length():5d} n%8={n % 8} c={info['c']} u={u} "
              f"v2(n^2-1)={mine.v3(1) if False else (lambda x: (x & -x).bit_length() - 1)(n * n - 1)} "
              f"decisions={sum(out.values())} all-accepted={all(k[1] == 'probably prime' for k in out)} "
              f"{time.time() - t1:.1f}s", flush=True)
    print("REJECTED:", len(bad))
    for b in bad[:50]:
        print("  ", b)


if __name__ == '__main__':
    m = sys.argv[1]
    if m == 'all':
        mode_all(int(sys.argv[2]), int(sys.argv[3]))
    elif m == 'exhaust':
        mode_exhaust(int(sys.argv[2]), int(sys.argv[3]))
    else:
        mode_special(int(sys.argv[2]))
