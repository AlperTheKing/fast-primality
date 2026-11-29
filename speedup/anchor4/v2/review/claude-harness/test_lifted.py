#!/usr/bin/env python3
"""Parts 1 and 2: lifted_scalar / lifted_torus of a4v2.c against the lifted condition of
PROOF-v2.md, Section 5.

An anchor of partial order is a root g of exact order q^j modulo every prime of n, used
with v = j + gap (in the program v is the valuation of n-1 or n+1 at q).  For a query y:
    reject if y^(q^v) != 1; else l >= 0 least with y^(q^(j+l)) = 1;
    accept iff y^(q^l) is a power of g and, when l >= 1, a generator of <g>.
(With the primitive flag of the C function the generator condition is also asked at l = 0.)
The reference evaluates exactly this with Python integers; <g> is enumerated.

small:  one-word moduli with all prescribed q-adic valuations b_i of p_i - 1 (scalar) or
        p_i - chi_i (torus: inert and split primes mixed, (c/n) = -1, c = -1 / 2 / odd by
        the residue class of n as in the program).  Queries: EVERY element of the product
        of the q-Sylow subgroups; for the smaller moduli every residue (scalar) and every
        element of norm one (torus); for tiny moduli every element of the ring.
large:  moduli of two and three words from primes of 33 to 45 bits with prescribed
        valuations.  Queries by construction (accepted elements at every height,
        elements off the diagonal at one prime, mixed heights, order above q^v, signs at
        one prime, other orders, random elements of the Sylow product, non-units, ...).

usage: test_lifted.py [quick|full|san] [jobs]
"""
import itertools, random, sys, time
from concurrent.futures import ProcessPoolExecutor
from common import *


def small_primes(side, q, b, c, x, pmax, pmin=3):
    """primes p <= pmax with q^b exactly dividing p - x and, on the torus side, (c/p) = x"""
    out = []
    M = q ** b
    p = M + x if M + x > 2 else M + x + M
    while p <= pmax:
        if p >= pmin and (p - x) % (M * q) != 0 and p % 2 == 1 and is_prime(p) and (side == 0 or (c % p != 0 and chi(c, p) == x)):
            out.append(p)
        p += M
    return out


def find_small_modulus(side, q, bs, c, chis, rng, nmax):
    """distinct small primes with the prescribed valuations (and types); n in the class of c"""
    lists = []
    for b, x in zip(bs, chis):
        cand = small_primes(side, q, b, c, x, max(4000, 40 * q ** b))
        if not cand:
            return None
        lists.append(cand[:12])
    combos = [t for t in itertools.product(*lists) if len(set(t)) == len(t)]
    rng.shuffle(combos)
    combos.sort(key=lambda t: len(str(max(t))))  # mild preference for small primes
    best = None
    for t in combos:
        n = 1
        for p in t:
            n *= p
        if n > nmax:
            continue
        if side == 1 and not class_ok(c, n):
            continue
        if best is None or n < best[0]:
            best = (n, list(t))
    return best[1] if best else None


def setup(side, q, c, primes, rng):
    n = 1
    for p in primes:
        n *= p
    G = Side(side, n, c)
    loc = [Side(side, p, c) for p in primes]
    crt = CRT(primes)
    lift = (lambda parts: crt(parts)) if side == 0 else (lambda parts: crt.elt(parts))
    gens, bs = [], []
    for p in primes:
        g, b = sylow_gen(side, p, c, q, rng)
        gens.append(g)
        bs.append(b)
    return n, G, loc, lift, gens, bs


def make_root(q, j, loc, lift, gens, bs, rng, units=None):
    if units is None:
        units = []
        for _ in gens:
            u = rng.randrange(1, q ** j)
            while u % q == 0:
                u = rng.randrange(1, q ** j + q)
            units.append(u)
    gloc = [L.pow(g, q ** (b - j) * u) for L, g, b, u in zip(loc, gens, bs, units)]
    return lift(gloc), gloc, units


def reference(G, q, j, gap, g, cache):
    """(function y -> core) for the anchor g; powers by q are cached per modulus"""
    gp = {}
    cur = G.one
    for x in range(q ** j):
        gp.setdefault(cur, x)
        cur = G.mul(cur, g)
    assert cur == G.one and len(gp) == q ** j
    one = G.one
    pw = G.pow

    def powq(y):
        r = cache.get(y)
        if r is None:
            r = cache[y] = pw(y, q)
        return r

    return lambda y: lifted_core(powq, lambda t: t == one, gp.get, j, gap, y)


def small_job(task):
    side, q, bs_want, c, chis, seed, binary = task
    rng = random.Random(seed)
    primes = find_small_modulus(side, q, bs_want, c, chis, rng, 4 * 10 ** 6)
    if primes is None:
        return dict(skipped=(side, q, bs_want, c, chis))
    n, G, loc, lift, gens, bs = setup(side, q, c, primes, rng)
    assert bs == list(bs_want)
    w = len(primes)
    # every element of the product of the q-Sylow subgroups
    local = []
    for L, gq, b in zip(loc, gens, bs):
        row, cur = [], L.one
        for _ in range(q ** b):
            row.append(cur)
            cur = L.mul(cur, gq)
        assert cur == L.one
        local.append(row)
    sylow = [lift(list(t)) for t in itertools.product(*local)]
    assert len(set(sylow)) == len(sylow)
    universes = [("sylow", sylow)]
    if side == 0 and n <= 40000:
        universes.append(("all-residues", None))
    if side == 1 and n <= 12000:
        tor = [torus_all(p, c) for p in primes]
        allt = [lift(list(t)) for t in itertools.product(*tor)]
        universes.append(("all-norm-one", allt))
    if side == 1 and n <= 160:
        universes.append(("all-ring", None))
    cache = {}
    text = ["N %d %d 64" % (n, c)]
    plan = []
    jmax = min(bs)
    for j in range(1, jmax + 1):
        roots = []
        for gi in range(3):
            g, gloc, units = make_root(q, j, loc, lift, gens, bs, rng, units=[1] * w if gi == 0 else None)
            if g not in [r[0] for r in roots]:
                roots.append((g, gi))
        for g, gi in roots:
            for gap in range(0, max(bs) - j + 2):
                ref = reference(G, q, j, gap, g, cache)
                for uname, elems in universes:
                    if uname != "sylow" and (gi != 0 or gap == 0):
                        continue
                    text.append("A %d %d %d %d %d 1 %s" % (side, q, j, j, gap, G.fmt2(g)))
                    prims = (0, 1) if uname == "sylow" else (0,)
                    if elems is not None:
                        cmd = "LT" if side else "LS"
                        for prim in prims:
                            text.extend("%s %d %s" % (cmd, prim, G.fmt(y)) for y in elems)
                    elif side == 0:
                        text.append("SR 1 0 0 %d" % n)
                    else:
                        text.append("TR 1 0 0 %d" % n)
                    text.append("C")
                    plan.append((j, gap, g, uname, elems, prims, ref))
    out = run_harness(binary, "\n".join(text) + "\n")
    pos = 1
    stats = dict(anchors=0, queries=0, accepted=0, rejected=0, canary=0)
    by_universe = {}
    hist = {}
    bad = []
    for j, gap, g, uname, elems, prims, ref in plan:
        assert out[pos].startswith("A "), out[pos]
        pos += 1
        stats["anchors"] += 1
        if elems is not None:
            got = [int(out[pos + i]) for i in range(len(prims) * len(elems))]
            pos += len(got)
            qs = [(y, prim) for prim in prims for y in elems]
        else:
            line = out[pos]
            pos += 1
            got = [int(ch) for ch in line]
            if side == 0:
                qs = [(y, 0) for y in range(n)]
            else:
                qs = [((x0, x1), 0) for x0 in range(n) for x1 in range(n)]
            assert len(got) == len(qs)
        acc = 0
        for (y, prim), gv in zip(qs, got):
            core = ref(y)
            exp = lifted_verdict(core, q, prim)
            acc += exp
            if prim == 0 and uname == "sylow":
                key = "y^(q^v)!=1" if core is None else "l=%d %s" % (core[0], "in" if exp else "out")
                hist[key] = hist.get(key, 0) + 1
            if gv != exp:
                bad.append(dict(side=side, n=n, c=c, primes=primes, bs=bs, q=q, j=j, gap=gap, g=g, y=y, prim=prim, universe=uname,
                                expected=exp, got=gv, core=core))
        # Lemma C as a check of the reference itself: the count on the Sylow product
        if uname == "sylow" and gap >= 1:
            b = min(min(bs), j + gap)
            A = q ** j + (q ** j - q ** (j - 1)) * sum(q ** (w * l) for l in range(1, b - j + 1))
            got0 = sum(lifted_verdict(ref(y), q, 0) for y in elems)
            assert got0 == A, ("Lemma C count", n, q, bs, j, gap, got0, A)
        stats["queries"] += len(qs)
        stats["accepted"] += acc
        stats["rejected"] += len(qs) - acc
        d = by_universe.setdefault(uname, [0, 0])
        d[0] += len(qs)
        d[1] += len(qs) - acc
        chk = out[pos].split()
        pos += 1
        if int(chk[1]):
            stats["canary"] += 1
            bad.append(dict(side=side, n=n, q=q, j=j, gap=gap, canary=int(chk[1])))
    assert pos == len(out)
    return dict(kind="small", side=side, q=q, bs=bs, n=n, c=c, primes=primes, stats=stats, by_universe=by_universe, hist=hist, bad=bad,
                chis=chis)


def find_large_modulus(side, q, bs, bits, rng):
    w = len(bs)
    for _ in range(400):
        if side == 0:
            c, chis = -1, [1] * w
        else:
            c = rng.choice([-1, 2, 3, 5, 7, 11, 13, 4093])
            chis = rng.choice([[-1, 1], [1, -1]]) if w == 2 else rng.choice([[-1, -1, -1], [-1, 1, 1], [1, -1, 1], [1, 1, -1]])
        primes = []
        for i in range(w):
            p = prime_exact(bits[i], rng, q, bs[i], chis[i],
                            lambda p: p not in primes and (side == 0 or (c % p != 0 and chi(c, p) == chis[i])), tries=20000)
            if p is None:
                break
            primes.append(p)
        if len(primes) < w:
            continue
        n = 1
        for p in primes:
            n *= p
        if side == 1 and not class_ok(c, n):
            continue
        return c, chis, primes
    raise RuntimeError("no modulus")


def large_job(task):
    side, q, bs_want, bits, seed, nq, binary = task
    rng = random.Random(seed)
    c, chis, primes = find_large_modulus(side, q, bs_want, bits, rng)
    n, G, loc, lift, gens, bs = setup(side, q, c, primes, rng)
    assert bs == list(bs_want)
    w = len(primes)
    cache = {}
    text = ["N %d %d 64" % (n, c)]
    plan = []
    stats = dict(anchors=0, queries=0, accepted=0, rejected=0, canary=0)
    tags = {}
    bad = []

    def rand_unit(i):
        if side == 0:
            return rng.randrange(1, primes[i])
        while True:
            y = (rng.randrange(primes[i]), rng.randrange(primes[i]))
            if loc[i].R.norm(y):
                return y

    for j in range(1, min(bs) + 1):
        vs = sorted(set(v for v in (j + 1, max(bs) - 1, max(bs), max(bs) + 1) if v > j))
        for gi in range(2):
            g, gloc, units = make_root(q, j, loc, lift, gens, bs, rng)
            for v in vs:
                gap = v - j
                ref = reference(G, q, j, gap, g, cache)
                cons = []

                def root(i, l, t):
                    """a random solution of y^(q^l) = g_i^t in the Sylow subgroup at prime i (needs l <= b_i - j)"""
                    e = t * units[i] * q ** (bs[i] - j - l) + rng.randrange(q ** l) * q ** (bs[i] - l)
                    return loc[i].pow(gens[i], e)

                lmax = min(bs) - j
                for _ in range(nq):
                    l = rng.randrange(0, lmax + 1)
                    t = rng.randrange(1, q ** j)
                    if l >= 1 or rng.random() < 0.7:
                        while t % q == 0:
                            t = rng.randrange(1, q ** j)
                    i = rng.randrange(w)
                    good = [root(k, l, t) for k in range(w)]
                    y = lift(good)
                    cons.append((y, "on the diagonal, height %d" % l))
                    # another exponent at one prime: the top digit, the lowest digit, any
                    for tag, d in (("top digit", rng.randrange(1, q) * q ** (j - 1)), ("low digit", rng.randrange(1, q)),
                                   ("random exponent", rng.randrange(1, q ** j))):
                        parts = list(good)
                        parts[i] = root(i, l, (t + d) % q ** j) if (t + d) % q ** j else loc[i].one
                        cons.append((lift(parts), "off the diagonal at one prime (%s)" % tag))
                    # another height at one prime
                    l2 = rng.randrange(0, bs[i] - j + 1)
                    parts = list(good)
                    parts[i] = root(i, l2, t if l2 >= 1 or t % q else 1)
                    cons.append((lift(parts), "height %s at one prime" % ("equal" if l2 == l else "different")))
                    # the identity, or any element of the Sylow subgroup, at one prime
                    parts = list(good)
                    parts[i] = loc[i].one
                    cons.append((lift(parts), "one at a prime"))
                    parts = list(good)
                    parts[i] = loc[i].pow(gens[i], rng.randrange(q ** bs[i]))
                    cons.append((lift(parts), "member of <g> at the other primes, random Sylow element at one"))
                    # signs and other orders
                    parts = [L.one for L in loc]
                    parts[i] = loc[i].minus
                    cons.append((G.mul(y, lift(parts)), "sign at one prime"))
                    cons.append((G.mul(y, G.minus), "minus"))
                    parts = [L.one for L in loc]
                    parts[i] = rand_unit(i)
                    cons.append((G.mul(y, lift(parts)), "random unit factor at one prime"))
                    # full order of the Sylow subgroup at one prime (above q^v when b_i > v)
                    parts = list(good)
                    u = rng.randrange(1, q ** bs[i])
                    while u % q == 0:
                        u = rng.randrange(1, q ** bs[i])
                    parts[i] = loc[i].pow(gens[i], u)
                    cons.append((lift(parts), "full local order at one prime" + (" (above q^v)" if bs[i] > v else "")))
                    cons.append((lift([L.pow(gq, rng.randrange(q ** b)) for L, gq, b in zip(loc, gens, bs)]), "random element of the Sylow product"))
                    parts = list(good)
                    parts[i] = loc[i].zero
                    cons.append((lift(parts), "non-unit"))
                cons.append((G.random(rng), "random"))
                cons.append((G.zero, "zero"))
                cons.append((G.one, "one"))
                cons.append((g, "the root"))
                text.append("A %d %d %d %d %d 1 %s" % (side, q, j, j, gap, G.fmt2(g)))
                cmd = "LT" if side else "LS"
                for prim in (0, 1):
                    text.extend("%s %d %s" % (cmd, prim, G.fmt(y)) for y, _ in cons)
                text.append("C")
                plan.append((j, gap, g, cons, ref))
    out = run_harness(binary, "\n".join(text) + "\n")
    pos = 1
    for j, gap, g, cons, ref in plan:
        assert out[pos].startswith("A "), out[pos]
        pos += 1
        stats["anchors"] += 1
        cores = [ref(y) for y, _ in cons]
        for prim in (0, 1):
            for (y, tag), core in zip(cons, cores):
                gv = int(out[pos])
                pos += 1
                exp = lifted_verdict(core, q, prim)
                stats["queries"] += 1
                stats["accepted" if exp else "rejected"] += 1
                if prim == 0:
                    d = tags.setdefault(tag, [0, 0])
                    d[exp] += 1
                if gv != exp:
                    bad.append(dict(side=side, n=n, c=c, primes=primes, bs=bs, q=q, j=j, gap=gap, g=g, y=y, prim=prim, tag=tag,
                                    expected=exp, got=gv, core=core))
        chk = out[pos].split()
        pos += 1
        if int(chk[1]):
            stats["canary"] += 1
            bad.append(dict(side=side, n=n, q=q, j=j, gap=gap, canary=int(chk[1])))
    assert pos == len(out)
    return dict(kind="large", side=side, q=q, bs=bs, n=n, c=c, primes=primes, stats=stats, tags=tags, bad=bad, chis=chis,
                limbs=(n.bit_length() + 63) // 64)


SMALL_PATTERNS = {
    3: [(1, 1), (1, 2), (2, 2), (1, 3), (2, 3), (3, 3), (2, 4), (3, 4), (4, 4), (1, 1, 1), (1, 1, 2), (1, 2, 2), (2, 2, 2), (1, 2, 3), (2, 2, 3)],
    5: [(1, 1), (1, 2), (2, 2), (1, 3), (2, 3), (3, 3), (1, 1, 1), (1, 1, 2), (1, 2, 2), (2, 2, 2)],
    7: [(1, 1), (1, 2), (2, 2), (2, 3), (1, 1, 1), (1, 1, 2), (1, 2, 2)],
    11: [(1, 1), (1, 2), (1, 1, 1)],
}
LARGE_PATTERNS = [(1, 1), (1, 2), (2, 2), (2, 3), (3, 3), (1, 4), (2, 4), (3, 4), (4, 4), (1, 1, 1), (1, 1, 2), (1, 2, 2), (2, 2, 2), (1, 2, 3),
                  (2, 3, 4), (3, 3, 3), (4, 4, 4)]


def tasks(mode, binary):
    small, large = [], []
    seed = 77000
    for side in (0, 1):
        for q, pats in SMALL_PATTERNS.items():
            for pat in pats:
                if mode == "quick" and (sum(pat) > 5 or q > 7):
                    continue
                variants = [(-1, None)] if side == 0 else []
                if side == 1:
                    w = len(pat)
                    types = [[-1, 1], [1, -1]] if w == 2 else [[-1, -1, -1], [-1, 1, 1], [1, -1, 1]]
                    for ti, chis in enumerate(types):
                        for c in (-1, 2, 3, 5, 7):
                            variants.append((c, chis))
                    if mode == "quick":
                        variants = variants[:: 4]
                for c, chis in variants:
                    seed += 1
                    small.append((side, q, pat, c, chis if chis else [1] * len(pat), seed, binary))
        for q in (3, 5, 7):
            for pat in LARGE_PATTERNS:
                shapes = [(34, 45), (33, 33)] if len(pat) == 2 else [(36, 41, 45), (45, 45, 45), (33, 34, 35)]
                if mode == "quick":
                    if sum(pat) % 2:
                        continue
                    shapes = shapes[:1]
                for bits in shapes:
                    seed += 1
                    nq = (8 if mode == "quick" else 24) if side == 0 else (5 if mode == "quick" else 12)
                    large.append((side, q, pat, bits, seed, nq, binary))
    return small, large


def run(kind, fn, work, jobs):
    t0 = time.time()
    total = dict(anchors=0, queries=0, accepted=0, rejected=0, canary=0)
    per, bad, extra, skipped, skiplist = {}, [], {}, 0, []
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        for res in ex.map(fn, work, chunksize=1):
            if "skipped" in res:
                skipped += 1
                skiplist.append(res["skipped"])
                continue
            key = (res["side"], res.get("limbs", 1))
            d = per.setdefault(key, dict(moduli=0, anchors=0, queries=0, rejected=0, nmax=0))
            d["moduli"] += 1
            d["nmax"] = max(d["nmax"], res["n"])
            for k in ("anchors", "queries", "rejected"):
                d[k] += res["stats"][k]
            for k in total:
                total[k] += res["stats"][k]
            bad.extend(res["bad"])
            src = res.get("by_universe") or res.get("tags")
            for k, (a, b) in src.items():
                e = extra.setdefault((res["side"], k), [0, 0])
                e[0] += a
                e[1] += b
            for k, v in (res.get("hist") or {}).items():
                e = extra.setdefault((res["side"], "sylow product, prim=0: " + k), [0, 0])
                e[0] += v
    print("test_lifted %s: %d moduli (%d patterns without a small modulus skipped), %.1f s" % (kind, len(work) - skipped, skipped, time.time() - t0))
    for key in sorted(per):
        d = per[key]
        print("  %s side, %d-word moduli: %3d moduli (largest %d bits), anchors %5d, queries %8d, of which the definition rejects %8d" %
              ("torus " if key[0] else "scalar", key[1], d["moduli"], d["nmax"].bit_length(), d["anchors"], d["queries"], d["rejected"]))
    for key in sorted(extra):
        a, b = extra[key]
        if kind == "small":
            print("    %s %-52s %9d%s" % ("torus " if key[0] else "scalar", key[1], a, "" if "prim=0" in key[1] else "  (rejected %d)" % b))
        else:
            print("    %s %-66s rejected %7d accepted %7d" % ("torus " if key[0] else "scalar", key[1], a, b))
    print("  totals: anchors %(anchors)d, queries %(queries)d, accepted by the definition %(accepted)d, rejected %(rejected)d, "
          "protected-area failures %(canary)d" % total)
    if skiplist:
        print("  patterns without a modulus below 4*10^6 from the 12 smallest primes of each kind (side, q, valuations, c, types):")
        print("    " + "; ".join("%s q=%d %s c=%d %s" % ("torus" if sd else "scalar", q, list(bs), c, "".join("i" if x < 0 else "s" for x in chis))
                                 for sd, q, bs, c, chis in sorted(skiplist)))
    print("  disagreements: %d" % len(bad))
    for b in bad[:20]:
        print("  MISMATCH", b)
    return len(bad)


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "quick"
    jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    binary = FN_SAN if mode.startswith("san") else FN
    small, large = tasks("quick" if mode == "san" else "full" if mode == "sanfull" else mode, binary)
    nbad = run("small", small_job, small, jobs)
    nbad += run("large", large_job, large, jobs)
    return 1 if nbad else 0


if __name__ == "__main__":
    sys.exit(main())
