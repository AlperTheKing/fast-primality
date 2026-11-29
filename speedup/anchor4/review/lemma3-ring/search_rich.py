#!/usr/bin/env python3
"""
Find moduli with a rich anchor structure (odd anchors on one or both sides, several
levels of 2, omega up to 5, non-squarefree) for which the ring round accepts some z,
and run the exhaustive check of enum_lemma3.analyze in CRT mode on them.

The selection uses the arithmetic criteria of Lemma 1 only to choose inputs; the check
itself enumerates H, all anchors and all subgroups by brute force.
"""
import sys, math, itertools, time, random
from fractions import Fraction
from enum_lemma3 import analyze, factor, jacobi, legendre, is_square

PR = [p for p in range(3, 400) if all(p % d for d in range(2, int(p ** 0.5) + 1))]


def v2(x):
    return (x & -x).bit_length() - 1


def crt_c(fac, chi):
    """least c >= 2 realising the Legendre pattern (search over the CRT class)"""
    res, mod = 0, 1
    for (p, _), x in zip(fac, chi):
        r = 1 if x == 1 else next(a for a in range(2, p) if legendre(a, p) == -1)
        # combine
        t = ((r - res) * pow(mod, -1, p)) % p
        res += mod * t
        mod *= p
    if res < 2:
        res += mod
    return res


def describe(n, fac, chi):
    """arithmetic profile: returns None if the fixed chain cannot produce a scalar anchor at 2"""
    v = v2(n - 1)
    if any((p - 1) % 2 ** v for p, _ in fac):
        return None
    hl = [math.gcd(abs(n - p), p * p - 1) if x == -1 else math.gcd(n * n - 1, p - 1) for (p, _), x in zip(fac, chi)]
    nonzero = all(v2(h) == v2(n * n - 1) for h in hl)
    sc = [(q, e) for q, e in factor(n - 1) if q != 2 and all((p - 1) % q ** e == 0 for p, _ in fac)]
    to = [(q, e) for q, e in factor(n + 1) if all((p - x) % q ** e == 0 for (p, _), x in zip(fac, chi))
          and (q != 2 or n % 4 == 3)]
    return dict(H=math.prod(hl), nonzero=nonzero, sc=sc, to=to, v=v)


def candidates(primes_max, omega, exps_list):
    for ps in itertools.combinations([p for p in PR if p <= primes_max], omega):
        for exps in exps_list:
            fac = list(zip(ps, exps))
            n = math.prod(p ** e for p, e in fac)
            if is_square(n):
                continue
            for chi in itertools.product((1, -1), repeat=omega):
                if math.prod(x ** e for x, e in zip(chi, exps)) != -1:
                    continue
                d = describe(n, fac, chi)
                if d is None:
                    continue
                yield n, fac, chi, d


def main():
    t0 = time.time()
    maxsec = float(sys.argv[1]) if len(sys.argv) > 1 else 150
    plan = [
        # (label, primes_max, omega, exponent tuples, how many to run, |H| cap)
        ("om2", 200, 2, [(1, 1)], 60, 60000),
        ("om2-nsf", 40, 2, [(2, 1), (1, 2), (3, 1), (1, 3), (3, 2), (2, 3)], 40, 60000),
        ("om3", 80, 3, [(1, 1, 1)], 60, 100000),
        ("om3-nsf", 20, 3, [(2, 1, 1), (1, 2, 1), (1, 1, 2), (2, 2, 1), (2, 1, 2), (1, 2, 2), (3, 1, 1)], 30, 100000),
        ("om4", 50, 4, [(1, 1, 1, 1)], 40, 150000),
        ("om5", 30, 5, [(1, 1, 1, 1, 1)], 12, 200000),
        ("om1", 30, 1, [(3,), (5,)], 10, 100000),
    ]
    tot = dict(run=0, configs=0, viol=0, nonzero_configs=0)
    for label, pmax, om, exps_list, howmany, hcap in plan:
        pool = []
        for n, fac, chi, d in candidates(pmax, om, exps_list):
            if not d["nonzero"] or d["H"] > hcap or n > 3_000_000:
                continue
            score = len(d["sc"]) + len([1 for q, _ in d["to"] if q != 2]) + 0.3 * sum(e for _, e in d["sc"] + d["to"]) \
                + 0.2 * d["v"] + (0.5 if d["sc"] and any(q != 2 for q, _ in d["to"]) else 0)
            pool.append((score, n, fac, chi, d))
        pool.sort(key=lambda t: (-t[0], t[1]))
        # the richest ones, plus a spread of plainer ones
        chosen = pool[: howmany * 2 // 3]
        rest = pool[howmany * 2 // 3:]
        random.Random(12345).shuffle(rest)
        chosen += rest[: howmany - len(chosen)]
        print(f"## {label}: {len(pool)} candidates with nonzero acceptance, running {len(chosen)}", flush=True)
        for score, n, fac, chi, d in chosen:
            if time.time() - t0 > maxsec:
                break
            c = crt_c(fac, chi)
            assert jacobi(c, n) == -1 and [legendre(c, p) for p, _ in fac] == list(chi)
            r = analyze(n, c, crt=True, cap=1500, hcap=hcap)
            if r.get("skipped") or not r["eligible"]:
                print(f"  unexpected skip n={n} {r.get('Hloc')}")
                continue
            tot["run"] += 1
            tot["configs"] += r["configs"]
            tot["viol"] += len(r["viol"])
            tot["nonzero_configs"] += r["attained"]
            print(f"{label} n={n} c={c} fac={fac} chi={list(chi)} |H|={r['H']} F={float(r['F']):.3e} scal={r['scal']} "
                  f"tor={r['tor']} configs={r['configs']}/{r['total_configs']} nonzero={r['attained']} "
                  f"worst={float(r['worst_ratio']):.4f} viol={len(r['viol'])}", flush=True)
            for v in r["viol"][:10]:
                print("  VIOLATION", v, flush=True)
    print("TOTAL", tot, f"time {time.time()-t0:.1f}s")


if __name__ == "__main__":
    main()
