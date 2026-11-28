#!/usr/bin/env python3
"""Build the test-vector corpus.

Usage: python3 tools/build_corpus.py [--only GROUP[,GROUP...]] [--jobs 4]

Heavy arithmetic is done by tools/gen (C/GMP, see gen.c).  Each generator
run is cached in raw/<job>.txt, so the script can be re-run and resumes.
All seeds are fixed (derived from the job name, recorded in each record).
"""
import argparse, hashlib, json, math, os, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from fractions import Fraction

sys.set_int_max_str_digits(0)

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
RAW = os.path.join(ROOT, "raw")
DEC = os.path.join(ROOT, "dec")
GEN = os.path.join(HERE, "gen")
SIZES = [1024, 2048, 4096, 8192, 16384]


def seed_of(name):
    return int.from_bytes(hashlib.sha256(name.encode()).digest()[:4], "big")


def isqrt_ceil(x):
    r = math.isqrt(x)
    return r if r * r == x else r + 1


def iroot(x, k):  # floor(x^(1/k))
    lo, hi = 0, 1 << (x.bit_length() // k + 1)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if mid ** k <= x:
            lo = mid
        else:
            hi = mid - 1
    return lo


# ---------------------------------------------------------------- jobs
class Job:
    def __init__(self, name, A, mod, r, mlo, mhi, us):
        self.name, self.A, self.mod, self.r, self.mlo, self.mhi, self.us = name, A, mod, r, mlo, mhi, us
        self.seed = seed_of(name)

    def argv(self):
        return [GEN, str(self.seed), str(self.A), str(self.mod), str(self.r),
                format(self.mlo, "x"), format(self.mhi, "x")] + [str(u) for u in self.us]

    def cmd(self):
        return "tools/gen " + " ".join(self.argv()[1:])


def m_range_for_prime(L, H, A):
    """m with A*m+1 in [L, H]."""
    return -(-(L - 1) // A), (H - 1) // A


def m_range_for_product(b, A, us, fN):
    """m range such that fN(primes) has exactly b bits; primes = A*u*m+1, monotone in m."""
    lo_t, hi_t = 1 << (b - 1), (1 << b) - 1
    def N(m):
        return fN([A * u * m + 1 for u in us])
    # smallest m with N(m) >= lo_t
    lo, hi = 1, 1 << (b + 2)
    while lo < hi:
        mid = (lo + hi) // 2
        if N(mid) >= lo_t: hi = mid
        else: lo = mid + 1
    mlo = lo
    lo, hi = mlo, 1 << (b + 2)
    while lo < hi:
        mid = (lo + hi + 1) // 2
        if N(mid) <= hi_t: lo = mid
        else: hi = mid - 1
    return mlo, lo


def prod(xs):
    r = 1
    for x in xs: r *= x
    return r


def build_jobs():
    jobs = {}  # group -> list of (Job, meta)
    # 1. certified primes
    g = []
    for b in SIZES:
        L, H = 1 << (b - 1), (1 << b) - 1
        classes = [("v3", 8, 2, 1, 1), ("m5", 4, 2, 1, 5), ("m3", 2, 4, 1, 3), ("m7", 2, 4, 3, 7)]
        for tag, A, mod, r, m8 in classes:
            for i in range(3):
                mlo, mhi = m_range_for_prime(L, H, A)
                g.append((Job(f"prime_{b}_{tag}_{i}", A, mod, r, mlo, mhi, [1]), {"bits": b, "class": tag}))
        if b == 2048:
            for s in (4, 6, 10):
                A = 1 << s
                mlo, mhi = m_range_for_prime(L, H, A)
                g.append((Job(f"prime_{b}_v{s}_0", A, 2, 1, mlo, mhi, [1]), {"bits": b, "class": f"v{s}"}))
    jobs["primes"] = g
    # 3a. balanced semiprimes: two primes in [isqrt(2^(b-1))+1, 2^(b/2)-1]
    g = []
    for b in SIZES:
        L, H = math.isqrt(1 << (b - 1)) + 1, (1 << (b // 2)) - 1
        mlo, mhi = m_range_for_prime(L, H, 2)
        for i in range(2):
            for f in "pq":
                g.append((Job(f"semi_{b}_{i}_{f}", 2, 1, 0, mlo, mhi, [1]), {"bits": b, "idx": i}))
    jobs["semiprimes"] = g
    # 3b. p(2p-1), p(4p-3)
    g = []
    for b in (1024, 2048, 4096):
        for fam, u2 in (("p2p1", 2), ("p4p3", 4)):
            for i, (A, mod, r) in enumerate(((2, 2, 1), (8, 2, 1))):  # p = 3 mod 4 ; p = 9 mod 16
                mlo, mhi = m_range_for_product(b, A, [1, u2], prod)
                g.append((Job(f"{fam}_{b}_{i}", A, mod, r, mlo, mhi, [1, u2]), {"bits": b, "family": fam}))
    jobs["families"] = g
    # 3c. q - 1 = k (p - 1), p = 3 mod 4
    g = []
    for b in (1024, 2048):
        for k in (3, 5, 7):
            mlo, mhi = m_range_for_product(b, 2, [1, k], prod)
            g.append((Job(f"kfam_{b}_k{k}", 2, 2, 1, mlo, mhi, [1, k]), {"bits": b, "k": k}))
    jobs["kfamily"] = g
    # 3d. Carmichael: Chernick (6m+1)(12m+1)(18m+1); and (M+1)(3M+1)(5M+1), M = 2m, m = 21 mod 30
    g = []
    for b in (1024, 2048):
        for i in range(2):
            mlo, mhi = m_range_for_product(b, 6, [1, 2, 3], prod)
            g.append((Job(f"chernick_{b}_{i}", 6, 1, 0, mlo, mhi, [1, 2, 3]), {"bits": b, "family": "chernick"}))
    for b in (1024, 2048, 4096):
        mlo, mhi = m_range_for_product(b, 2, [1, 3, 5], prod)
        g.append((Job(f"carm3m4_{b}_0", 2, 30, 21, mlo, mhi, [1, 3, 5]), {"bits": b, "family": "carm3mod4"}))
    jobs["carmichael"] = g
    jobs["carmichael_big"] = []
    for b in (6144,):
        mlo, mhi = m_range_for_product(b, 2, [1, 3, 5], prod)
        jobs["carmichael_big"].append((Job(f"carm3m4_{b}_0", 2, 30, 21, mlo, mhi, [1, 3, 5]), {"bits": b, "family": "carm3mod4"}))
    # 3e. prime powers
    g = []
    for b in (1024, 2048):
        for e in (2, 3):
            L, H = iroot((1 << (b - 1)) - 1, e) + 1, iroot((1 << b) - 1, e)
            mlo, mhi = m_range_for_prime(L, H, 2)
            for i in range(2):
                g.append((Job(f"pow{e}_{b}_{i}", 2, 1, 0, mlo, mhi, [1]), {"bits": b, "e": e}))
    jobs["prime_powers"] = g
    return jobs


def run_job(job):
    out = os.path.join(RAW, job.name + ".txt")
    if os.path.exists(out):
        return
    t0 = time.time()
    res = subprocess.run(job.argv(), capture_output=True, text=True, check=True)
    tmp = out + ".tmp"
    with open(tmp, "w") as f:
        f.write(f"# cmd {job.cmd()}\n# wall_seconds {time.time() - t0:.1f}\n")
        f.write(res.stdout)
    os.replace(tmp, out)
    print(f"done {job.name} {time.time() - t0:.1f}s", flush=True)


def parse_raw(name):
    steps, leaf, tops, stats, wall = [], None, [], "", None
    for line in open(os.path.join(RAW, name + ".txt")):
        w = line.split()
        if line.startswith("# wall_seconds"): wall = float(w[2])
        elif w[0] == "STEP": steps.append((int(w[1], 16), int(w[2], 16), int(w[3])))
        elif w[0] == "LEAF": leaf = int(w[1], 16)
        elif w[0] == "TOP": tops.append((int(w[1], 16), int(w[2])))
        elif w[0] == "STATS": stats = line.strip()
    # certificate for Q (= steps[0].n, or leaf)
    cert = {"type": "trial_division", "n": format(leaf, "x")}
    for n, q, a in reversed(steps):
        assert cert["n"] == format(q, "x")
        cert = {"type": "pocklington", "n": format(n, "x"), "factors": [{"e": 1, "a": a, "cert": cert}]}
    Qcert = cert
    certs = [{"type": "pocklington", "n": format(n, "x"), "factors": [{"e": 1, "a": a, "cert": Qcert}]} for n, a in tops]
    return [n for n, a in tops], certs, stats, wall


# ---------------------------------------------------------------- liar counts (Monier's formula)
def v2(x):
    return (x & -x).bit_length() - 1


def strong_liars(N, fac):
    """Number of a in [1, N-1] for which N is a strong probable prime; fac = [(p, e)]."""
    s = v2(N - 1); d = (N - 1) >> s
    w = len(fac)
    k = min(v2(p - 1) for p, e in fac)
    g = 1
    for p, e in fac:
        g *= math.gcd(d, (p - 1) >> v2(p - 1))
    return g * (1 + ((1 << (w * k)) - 1) // ((1 << w) - 1))


def liar_fields(N, fac):
    c = strong_liars(N, fac)
    return {"strong_liar_count": str(c), "strong_liar_density": float(Fraction(c, N - 1)),
            "strong_liar_density_definition": "count of bases a in [1, N-1] passing the strong probable-prime test, divided by N-1 (Monier's formula from the factorization)"}


# ---------------------------------------------------------------- records
def record(rid, N, kind, **extra):
    h = format(N, "x")
    r = {"id": rid, "bits": N.bit_length(), "mod8": N % 8, "kind": kind, "hex": h}
    r.update(extra)
    r["sha256_hex"] = hashlib.sha256(h.encode()).hexdigest()
    with open(os.path.join(DEC, rid + ".txt"), "w") as f:
        f.write(str(N) + "\n")
    return r


def write_jsonl(name, recs):
    with open(os.path.join(ROOT, name + ".jsonl"), "w") as f:
        for r in recs:
            f.write(json.dumps(r, separators=(",", ":")) + "\n")
    print(f"wrote {name}.jsonl: {len(recs)} records")


def td_cert(p):
    """trial division below 2^40; above, a Pocklington certificate from the full factorization of p-1
    (sympy.factorint is used only to find the factors; the verifier re-checks everything)."""
    if p < (1 << 40):
        return {"type": "trial_division", "n": format(p, "x")}
    from sympy import factorint
    fs = factorint(p - 1)
    out = []
    for q, e in sorted(fs.items()):
        a = next(a for a in range(2, 1000) if math.gcd(pow(a, (p - 1) // q, p) - 1, p) == 1 and pow(a, p - 1, p) == 1)
        out.append({"e": e, "a": a, "cert": td_cert(q)})
    return {"type": "pocklington", "n": format(p, "x"), "factors": out}


def is_prime_td(n):
    if n < 2: return False
    if n % 2 == 0: return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0: return False
        d += 2
    return True


def factor_small(n):
    f, d = [], 2
    while d * d <= n:
        e = 0
        while n % d == 0: n //= d; e += 1
        if e: f.append((d, e))
        d += 1 if d == 2 else 2
    if n > 1: f.append((n, 1))
    return f


def sprp(n, a):
    d = n - 1; s = 0
    while d % 2 == 0: d //= 2; s += 1
    x = pow(a, d, n)
    if x == 1 or x == n - 1: return True
    for _ in range(s - 1):
        x = x * x % n
        if x == n - 1: return True
    return False


PRIMES_LT_310 = [p for p in range(2, 310) if is_prime_td(p)]


def assemble(jobs, available):
    def have(job): return os.path.exists(os.path.join(RAW, job.name + ".txt"))
    def gen_info(job, stats, wall):
        return {"seed": job.seed, "gen_cmd": job.cmd(), "gen_stats": stats, "gen_wall_seconds": wall}

    # primes
    recs = []
    for job, meta in jobs["primes"]:
        if not have(job): continue
        (n,), (c,), st, wall = parse_raw(job.name)
        cls = meta["class"]
        recs.append(record(job.name, n, "prime", v2_nm1=v2(n - 1), certificate=c, **gen_info(job, st, wall)))
    # the special Proth prime
    M = prod(p for p in range(3, 1005) if is_prime_td(p))
    P = 653 * M * (1 << 1536) + 1
    recs.append(record("proth_653M_2e1536", P, "prime",
                       v2_nm1=v2(P - 1),
                       definition="P = 653 * M * 2^1536 + 1, M = product of the odd primes 3..997 (all odd primes <= 1004)",
                       certificate={"type": "proth", "n": format(P, "x"), "k": format(653 * M, "x"), "m": 1536, "a": 1019},
                       note="an earlier program wrongly rejected this prime"))
    write_jsonl("primes", recs)

    def fac_entry(p, e, cert):
        return {"p": format(p, "x"), "e": e, "certificate": cert}

    # semiprimes
    recs = []
    for b in SIZES:
        for i in range(2):
            names = [f"semi_{b}_{i}_{f}" for f in "pq"]
            if not all(os.path.exists(os.path.join(RAW, x + ".txt")) for x in names): continue
            (p,), (cp,), _, _ = parse_raw(names[0])
            (q,), (cq,), _, _ = parse_raw(names[1])
            assert p != q and (p * q).bit_length() == b
            jb = [j for j, m in jobs["semiprimes"] if j.name in names]
            recs.append(record(f"semi_{b}_{i}", p * q, "semiprime_balanced",
                               factors=[fac_entry(p, 1, cp), fac_entry(q, 1, cq)],
                               seeds=[j.seed for j in jb], gen_cmd=[j.cmd() for j in jb],
                               **liar_fields(p * q, [(p, 1), (q, 1)])))
    write_jsonl("semiprimes", recs)

    def multi(group, kind, fN, extra_fn=None):
        recs = []
        for job, meta in jobs[group]:
            if not have(job): continue
            ns, cs, st, wall = parse_raw(job.name)
            N = fN(ns)
            assert N.bit_length() == meta["bits"], (job.name, N.bit_length())
            ex = extra_fn(job, meta, ns) if extra_fn else {}
            fac = [(n, 1) for n in ns]
            recs.append(record(job.name, N, kind, factors=[fac_entry(n, 1, c) for n, c in zip(ns, cs)],
                               **ex, **liar_fields(N, fac), **gen_info(job, st, wall)))
        return recs

    write_jsonl("families", multi("families", "composite_family", prod,
                                  lambda j, m, ns: {"family": m["family"],
                                                    "relation": "N = p(2p-1)" if m["family"] == "p2p1" else "N = p(4p-3)"}))
    write_jsonl("kfamily", multi("kfamily", "composite_kfamily", prod,
                                 lambda j, m, ns: {"k": m["k"], "relation": f"N = p*q, q-1 = {m['k']}(p-1)"}))

    # Carmichael numbers
    recs = multi("carmichael", "carmichael", prod,
                 lambda j, m, ns: {"family": m["family"], "carmichael": True,
                                   "relation": "(6m+1)(12m+1)(18m+1)" if m["family"] == "chernick"
                                   else "(M+1)(3M+1)(5M+1), M = 2m, m = 21 mod 30 (all factors 3 mod 4)",
                                   "all_factors_3mod4": all(n % 4 == 3 for n in ns)})
    recs += multi("carmichael_big", "carmichael", prod,
                  lambda j, m, ns: {"family": m["family"], "carmichael": True,
                                    "relation": "(M+1)(3M+1)(5M+1), M = 2m, m = 21 mod 30 (all factors 3 mod 4)",
                                    "all_factors_3mod4": all(n % 4 == 3 for n in ns)})
    # smallest Carmichael numbers with all prime factors 3 mod 4
    small = small_carm3mod4(10 ** 7, 6)
    for N, fac in small:
        recs.append(record(f"carm3m4_small_{N}", N, "carmichael", family="carm3mod4_smallest", carmichael=True,
                           all_factors_3mod4=True, factors=[fac_entry(p, e, td_cert(p)) for p, e in fac],
                           note="among the smallest Carmichael numbers all of whose prime factors are 3 mod 4 (exhaustive search below 10^7)",
                           **liar_fields(N, fac)))
    # Arnault's number
    arn = arnault_record()
    if arn: recs.append(arn)
    write_jsonl("carmichael", recs)

    # prime powers
    recs = []
    for job, meta in jobs["prime_powers"]:
        if not have(job): continue
        (p,), (c,), st, wall = parse_raw(job.name)
        e = meta["e"]
        N = p ** e
        assert N.bit_length() == meta["bits"]
        recs.append(record(job.name, N, "prime_power", factors=[fac_entry(p, e, c)],
                           **liar_fields(N, [(p, e)]), **gen_info(job, st, wall)))
    write_jsonl("prime_powers", recs)

    # psi_k
    recs = []
    for k, N in PSI.items():
        from sympy import factorint
        fac = sorted(factorint(N).items())
        bases = PRIMES_LT_310[:k]
        assert all(sprp(N, a) for a in bases) and (len(fac) > 1 or fac[0][1] > 1)
        nxt = PRIMES_LT_310[k]
        recs.append(record(f"psi_{k}", N, "strong_pseudoprime",
                           k=k, strong_pseudoprime_to_bases=bases,
                           passes_next_base=sprp(N, nxt), next_base=nxt,
                           factors=[fac_entry(p, e, td_cert(p)) for p, e in fac],
                           minimality=PSI_MIN.get(k, "cited: " + PSI_SRC),
                           **liar_fields(N, fac)))
    write_jsonl("psi", recs)


PSI_SRC = ("OEIS A014233; Jaeschke, Math. Comp. 61 (1993); Zhang and Tang, Math. Comp. 72 (2003); "
           "Sorenson and Webster, Math. Comp. 86 (2017)")
PSI = {1: 2047, 2: 1373653, 3: 25326001, 4: 3215031751, 5: 2152302898747, 6: 3474749660383,
       7: 341550071728321, 8: 341550071728321, 9: 3825123056546413051, 10: 3825123056546413051,
       11: 3825123056546413051, 12: 318665857834031151167461, 13: 3317044064679887385961981}
PSI_MIN = {}
_minfile = os.path.join(ROOT, "raw", "psi_search.txt")
if os.path.exists(_minfile):
    for line in open(_minfile):
        w = line.split()
        if w and w[0] == "FIRST":
            PSI_MIN[int(w[1])] = f"verified minimal by exhaustive search of all odd n < {w[3]} (tools/psi_search.c): first composite passing the first {w[1]} prime bases is {w[2]}"
        if w and w[0] == "NONE":
            PSI_MIN[int(w[1])] = (f"partial: exhaustive search (tools/psi_search.c) found no composite below {w[3]} passing the first {w[1]} prime bases; "
                                  "the range up to psi itself was not completed, so minimality is cited: " + PSI_SRC)


def small_carm3mod4(limit, count):
    """Carmichael numbers < limit all of whose prime factors are 3 mod 4 (smallest-prime-factor sieve)."""
    import numpy as np
    spf = np.zeros(limit, dtype=np.int32)
    for p in range(2, math.isqrt(limit) + 1):
        if spf[p] == 0:
            blk = spf[p * p::p]
            blk[blk == 0] = p
    out = []
    for N in range(9, limit, 2):
        n, f, ok = N, [], True
        while n > 1:
            p = int(spf[n]) or n
            if p % 4 != 3 or (f and f[-1] == p):
                ok = False; break
            f.append(p); n //= p
        if ok and len(f) >= 2 and all((N - 1) % (p - 1) == 0 for p in f):
            out.append((N, [(p, 1) for p in f]))
            if len(out) >= count: break
    return out


ARNAULT_P1 = 29674495668685510550154174642905332730771991799853043350995075531276838753171770199594238596428121188033664754218345562493168782883
ARNAULT_SRC = ("F. Arnault, Constructing Carmichael numbers which are strong pseudoprimes to several bases, "
               "J. Symbolic Comput. 20 (1995) 151-161; p1 digits taken from factordb.com id 1100000000708879917 "
               "(the 131-digit factor of entry 1100000000708885054)")


def arnault_record():
    path = os.path.join(ROOT, "raw", "arnault_certs.json")
    if not os.path.exists(path):
        print("arnault: certificates not available, skipped"); return None
    certs = json.load(open(path))
    p1 = ARNAULT_P1
    ps = [p1, 313 * (p1 - 1) + 1, 353 * (p1 - 1) + 1]
    N = prod(ps)
    bases = [p for p in PRIMES_LT_310 if p < 307]
    if not all(sprp(N, a) for a in bases):
        print("arnault: strong test failed, skipped"); return None
    return record("arnault_397", N, "carmichael", family="arnault", carmichael=True,
                  relation="N = p1 * (313(p1-1)+1) * (353(p1-1)+1)",
                  strong_pseudoprime_to_bases=bases, passes_base_307=sprp(N, 307),
                  factors=[{"p": format(p, "x"), "e": 1, "certificate": certs[format(p, "x")]} for p in ps],
                  source=ARNAULT_SRC, decimal_digits=len(str(N)),
                  **liar_fields(N, [(p, 1) for p in ps]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--only", default="")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--assemble-only", action="store_true")
    a = ap.parse_args()
    os.makedirs(RAW, exist_ok=True); os.makedirs(DEC, exist_ok=True)
    jobs = build_jobs()
    if not a.assemble_only:
        groups = a.only.split(",") if a.only else list(jobs)
        todo = [j for g in groups for j, m in jobs[g]]
        # cheapest first
        todo.sort(key=lambda j: j.mhi.bit_length() * len(j.us) ** 2)
        with ThreadPoolExecutor(max_workers=min(4, a.jobs)) as ex:
            list(ex.map(run_job, todo))
    assemble(jobs, None)


if __name__ == "__main__":
    main()
