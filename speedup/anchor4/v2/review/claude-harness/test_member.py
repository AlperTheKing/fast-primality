#!/usr/bin/env python3
"""Part 3: s_member / t_member of a4v2.c against the definition "y is a power of h"
(with primitive flag: "... with an exponent prime to q").

For every anchor (q, v, kap, uses) on a modulus n with known factorization:
  h = g^(q^(v-kap)), g a root of exact order q^v modulo every prime of n, built by CRT from
  local generators of the q-Sylow subgroups (scalar side: of F_p^*; torus side: of the
  norm-one group of F_p[X]/(X^2-c)).
  Queries: members h^x; non-members that are powers of h modulo every prime but with
  different exponents (differing in the TOP digit only, in the lowest digit, in a middle
  digit, or by a random amount, at exactly one prime); members times an element of order
  q^(kap+1), of order 2 at one prime ("mixed signs") or everywhere, of another prime order;
  random units, 0, 1, -1, non-units; (torus) elements that are not of norm one.
  Every query is asked with primitive = 0 and 1.

Reference: brute force.  All q^kap powers of h are enumerated in Python and looked up, so
the reference does not use the factorization.  The construction is cross-checked against
it (a constructed member must be found with its exponent).

usage: test_member.py [quick|full] [jobs]
"""
import random, sys, time
from concurrent.futures import ProcessPoolExecutor
from common import *

LINEAR = {2: 16, 3: 12, 5: 8, 7: 7, 11: 5, 13: 5, 17: 4, 19: 4, 23: 4, 29: 4, 31: 4, 37: 3, 41: 3, 43: 3, 47: 3}
BSGS = {53: 3, 59: 3, 79: 3, 97: 3, 101: 3, 103: 2, 251: 2, 1021: 2, 1031: 1, 4099: 1, 65537: 1, 1048573: 1}
SHAPES = [("1limb", (31, 31)), ("1limb-top", (32, 32)), ("2limb", (38, 45)), ("2limb-3p", (36, 40, 44)), ("3limb", (45, 45, 45))]


def tested_cap(q):
    cap = 1 << 16 if q == 2 else 1 << 20
    k, Q = 1, q
    while Q * q <= cap:
        Q *= q
        k += 1
    return k


def make_modulus(side, q, v, shape, rng):
    """primes with q^v | p - 1 (scalar) or p - chi_i (torus); returns n, c, primes, local generators, exponents b_i"""
    name, bits = shape
    w = len(bits)
    for attempt in range(200):
        if side == 0:
            c = -1
            chis = [1] * w
        else:
            if q == 2:
                c = -1
            else:
                c = rng.choice([-1, 2, 3, 5, 7, 11, 13, 4093])
            chis = rng.choice([[-1, 1], [1, -1]]) if w == 2 else rng.choice([[-1, -1, -1], [-1, 1, 1], [1, -1, 1]])
        primes, bs = [], []
        ok = True
        for i in range(w):
            extra = rng.choice([0, 0, 1]) if q ** (v + 1) < (1 << (bits[i] - 6)) else 0
            b = v + extra
            if q ** b >= (1 << (bits[i] - 3)):
                ok = False
                break

            def cond(p, i=i):
                if p in primes or (c != -1 and p % abs(c) == 0):
                    return False
                if side == 1 and chi(c, p) != chis[i]:
                    return False
                if name == "1limb-top" and p < 3037000500:  # sqrt(2^63): the product has its top bit set
                    return False
                return True

            p = prime_exact(bits[i], rng, q, b, chis[i], cond)
            if p is None:
                ok = False
                break
            primes.append(p)
            bs.append(b)
        if not ok:
            continue
        n = 1
        for p in primes:
            n *= p
        if side == 1:
            # the residue class the program gives this c: -1 for n = 3 mod 4, 2 for n = 5 mod 8, an odd prime otherwise
            if c == -1 and n % 4 != 3:
                continue
            if c == 2 and n % 8 != 5:
                continue
            if c > 2 and n % 8 != 1:
                continue
        gens = []
        for p, b in zip(primes, bs):
            if side == 0:
                g, bb = scalar_sylow_gen(p, q, rng)
            else:
                g, bb = torus_sylow_gen(p, c, q, rng)
            assert bb == b
            gens.append(g)
        return n, c, primes, gens, bs
    raise RuntimeError("no modulus for q=%d v=%d %s" % (q, v, name))


def job(task):
    side, q, v, kaps, shape, uses_list, seed, nmem, binary = task
    rng = random.Random(seed)
    n, c, primes, gens, bs = make_modulus(side, q, v, shape, rng)
    w = len(primes)
    G = Side(side, n, c)
    loc = [Side(side, p, c) for p in primes]
    crt = CRT(primes)
    lift = (lambda parts: crt(parts)) if side == 0 else (lambda parts: crt.elt(parts))
    # root of exact order q^v at every prime
    units = []
    for _ in primes:
        u = rng.randrange(1, 2 * q)
        while u % q == 0:
            u = rng.randrange(1, 2 * q)
        units.append(u)
    gloc = [L.pow(g, q ** (b - v) * u) for L, g, b, u in zip(loc, gens, bs, units)]
    g = lift(gloc)
    assert G.pow(g, q ** v) == G.one and all(L.pow(x, q ** (v - 1)) != L.one for L, x in zip(loc, gloc))
    stats = dict(anchors=0, queries=0, members=0, nonmembers=0, prim_rejects=0, canary=0, top_digit=0)
    bad = []
    text = ["N %d %d %d" % (n, c, 8192)]
    plan = []  # (kap, uses, queries, expected)
    for kap in kaps:
        Q = q ** kap
        h = G.pow(g, q ** (v - kap))
        hloc = [L.pow(x, q ** (v - kap)) for L, x in zip(loc, gloc)]
        cons = []  # (element, constructed truth: exponent or None, tag)
        xs = [0, 1, Q - 1, Q // q, (Q // q) * (q - 1), q % Q] + [rng.randrange(Q) for _ in range(nmem)]
        xs += [rng.randrange(max(1, Q // q)) * q % Q for _ in range(nmem // 4)]
        for x in xs:
            cons.append((G.pow(h, x), x % Q, "member"))
        for _ in range(nmem):
            x = rng.randrange(Q)
            i = rng.randrange(w)
            for tag, delta in (("top", rng.randrange(1, q) * (Q // q)), ("low", rng.randrange(1, q)),
                               ("mid", rng.randrange(1, q) * q ** rng.randrange(kap)), ("rand", rng.randrange(1, Q))):
                parts = [L.pow(hh, x) for L, hh in zip(loc, hloc)]
                parts[i] = loc[i].pow(hloc[i], (x + delta) % Q)
                cons.append((lift(parts), None, tag))
            parts = [L.pow(hh, x) for L, hh in zip(loc, hloc)]
            parts[i] = loc[i].one
            cons.append((lift(parts), x if x == 0 else None, "one-at-a-prime"))
        for _ in range(nmem // 2):
            x = rng.randrange(Q)
            y = G.pow(h, x)
            i = rng.randrange(w)
            if v > kap:
                cons.append((G.mul(y, G.pow(g, q ** (v - kap - 1) * rng.randrange(1, q))), None, "order-above"))
            if bs[i] > kap:
                parts = [L.one for L in loc]
                parts[i] = loc[i].pow(gens[i], q ** (bs[i] - kap - 1) * rng.randrange(1, q))
                cons.append((G.mul(y, lift(parts)), None, "order-above-one-prime"))
            minus = [L.one for L in loc]
            minus[i] = (primes[i] - 1) if side == 0 else (primes[i] - 1, 0)
            cons.append((G.mul(y, lift(minus)), "?", "sign-at-one-prime"))
            cons.append((G.mul(y, (n - 1) if side == 0 else (n - 1, 0)), "?", "minus"))
            if side == 0:
                r = rng.randrange(2, n)
                cons.append((r, "?", "random"))
                cons.append((crt([0 if k == i else pow(h, x, p) for k, p in enumerate(primes)]), None, "non-unit"))
                ell = 3 if q != 3 else 5
                if (primes[i] - 1) % ell == 0:
                    rho = pow(rng.randrange(2, primes[i]), (primes[i] - 1) // ell, primes[i])
                    parts = [1] * w
                    parts[i] = rho
                    cons.append((y * crt(parts) % n, "?", "other-order"))
            else:
                cons.append(((rng.randrange(n), rng.randrange(n)), "?", "random"))
                cons.append((G.R.rot((rng.randrange(1, n), rng.randrange(n))), "?", "random-norm-one"))
                cons.append((G.mul(y, (2, 0)), None, "scalar-multiple"))
                parts = [L.pow(hh, x) for L, hh in zip(loc, hloc)]
                parts[i] = (0, 0)
                cons.append((lift(parts), None, "non-unit"))
        cons.append(((0 if side == 0 else (0, 0)), None, "zero"))
        cons.append((G.one, 0, "one"))
        # brute-force reference: every power of h
        wanted = set(y for y, _, _ in cons)
        idx = {}
        cur = G.one
        mul = G.mul
        for x in range(Q):
            if cur in wanted:
                idx.setdefault(cur, x)
            cur = mul(cur, h)
        assert cur == G.one
        for y, truth, tag in cons:
            if truth is None:
                assert y not in idx, ("constructed non-member is a member", tag, q, kap)
            elif truth != "?":
                assert idx.get(y) == truth, ("constructed member not found", tag, q, kap)
        queries = [(y, prim, tag) for y, _, tag in cons for prim in (0, 1)]
        expected = [int(y in idx and not (prim and idx[y] % q == 0)) for y, prim, _ in queries]
        for uses in uses_list:
            text.append("A %d %d %d %d 0 %d %s" % (side, q, v, kap, uses, G.fmt(g) if side else "%d 0" % g))
            cmd = "T" if side else "S"
            text.extend("%s %d %s" % (cmd, prim, G.fmt(y)) for y, prim, _ in queries)
            text.append("C")
            plan.append((kap, uses, queries, expected, idx))
    out = run_harness(binary, "\n".join(text) + "\n")
    pos = 1
    tables = {}
    for kap, uses, queries, expected, idx in plan:
        head = out[pos].split()
        assert head[0] == "A", out[pos]
        tables[(kap, uses)] = int(head[1])
        pos += 1
        stats["anchors"] += 1
        for (y, prim, tag), exp in zip(queries, expected):
            got = int(out[pos])
            pos += 1
            stats["queries"] += 1
            if y in idx:
                stats["members"] += 1
                if exp == 0:
                    stats["prim_rejects"] += 1
            else:
                stats["nonmembers"] += 1
                if tag == "top":
                    stats["top_digit"] += 1
            if got != exp:
                bad.append(dict(side=side, n=n, c=c, primes=primes, q=q, v=v, kap=kap, uses=uses, T=tables[(kap, uses)], g=g, y=y,
                                prim=prim, tag=tag, expected=exp, got=got, exponent=idx.get(y)))
        chk = out[pos].split()
        pos += 1
        assert chk[0] == "C"
        if int(chk[1]):
            stats["canary"] += 1
            bad.append(dict(side=side, n=n, q=q, v=v, kap=kap, uses=uses, canary=int(chk[1])))
    assert pos == len(out)
    return dict(side=side, q=q, v=v, shape=shape[0], n=n, c=c, bits=n.bit_length(), tables=sorted(set(tables.values())), stats=stats,
                bad=bad, kaps=kaps, clamped=sum(1 for t in tables.values() if t == q and q > 48))


def tasks(mode, binary):
    out = []
    seed = 20261129
    nmem = 12 if mode == "quick" else 28
    for qi, (q, _) in enumerate(list(LINEAR.items()) + list(BSGS.items())):
        cap = tested_cap(q)
        assert cap == {**LINEAR, **BSGS}[q], (q, cap)
        linear = q <= 48
        for side in (0, 1):
            for si, shape in enumerate(SHAPES):
                if mode == "quick" and si not in (qi % 5, (qi + 2) % 5):
                    continue
                # the full range of levels on one shape per prime (rotating), levels with
                # q^kap <= 2^14 on the others; v = cap, and v = cap + 1 on the 2-limb shapes
                full = si in ((qi + side) % len(SHAPES), (qi + side + 2) % len(SHAPES))
                v = cap + (1 if shape[0] in ("2limb", "3limb") and q ** (cap + 1) < (1 << 30) else 0)
                kaps = [k for k in range(1, cap + 1) if full or q ** k <= (1 << 14) or k == 1]
                if mode == "quick":
                    kaps = [k for k in kaps if q ** k <= (1 << 12) or (full and k == cap)]
                if linear:
                    uses = [52]
                else:
                    uses = [0, 1, 2, 13, 52]
                    if q > 5000:
                        uses = [1, 2, 13, 52] + ([0] if full and q == 65537 else [])
                seed += 1
                nm = nmem if q < 5000 else max(6, nmem // 3)
                out.append((side, q, v, kaps, shape, uses, seed, nm, binary))
    return out


def main():
    mode = sys.argv[1] if len(sys.argv) > 1 else "quick"
    jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    binary = FN_SAN if mode.startswith("san") else FN
    work = tasks("quick" if mode == "san" else "full" if mode == "sanfull" else mode, binary)
    t0 = time.time()
    total = dict(anchors=0, queries=0, members=0, nonmembers=0, prim_rejects=0, canary=0, top_digit=0)
    per = {}
    bad = []
    tabs = {0: set(), 1: set()}
    levels = {}
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        for res in ex.map(job, work, chunksize=1):
            key = (res["side"], res["shape"])
            d = per.setdefault(key, dict(moduli=0, anchors=0, queries=0, nonmembers=0))
            d["moduli"] += 1
            for k in ("anchors", "queries", "nonmembers"):
                d[k] += res["stats"][k]
            for k in total:
                total[k] += res["stats"][k]
            bad.extend(res["bad"])
            if res["q"] > 48:
                tabs[res["side"]].update(res["tables"])
            cov = levels.setdefault((res["side"], res["q"]), [0, 0, 0, set()])
            cov[0] = max(cov[0], max(res["kaps"], default=0))
            cov[1] = max(cov[1], res["v"])
            cov[2] += res["clamped"]
            cov[3].add((res["bits"] + 63) // 64)
    print("test_member (%s, binary %s): %d moduli, %.1f s" % (mode, os.path.basename(binary), len(work), time.time() - t0))
    for key in sorted(per):
        print("  side=%s shape=%-9s moduli %3d anchors %4d queries %7d non-members %7d" %
              ("torus " if key[0] else "scalar", key[1], per[key]["moduli"], per[key]["anchors"], per[key]["queries"],
               per[key]["nonmembers"]))
    print("  primes q: linear %s; baby-step/giant-step %s" % (sorted(LINEAR), sorted(BSGS)))
    for s in (0, 1):
        print("  %s side, q: largest level kap tested / largest order exponent v of the root / anchors with T = q (table clamped):" %
              ("torus" if s else "scalar"))
        print("    " + "  ".join("%d: %d/%d/%d" % (q, levels[(s, q)][0], levels[(s, q)][1], levels[(s, q)][2])
                                 for (ss, q) in sorted(levels) if ss == s))
    for s in (0, 1):
        t = sorted(tabs[s])
        print("  baby-step table sizes T on the %s side: min %s, max %s, %d distinct (T = 1: %s)" %
              ("torus" if s else "scalar", t[0] if t else "-", t[-1] if t else "-", len(t), 1 in t))
    print("  totals: anchors %(anchors)d, queries %(queries)d, members %(members)d (of which rejected only by the primitive flag "
          "%(prim_rejects)d), non-members %(nonmembers)d (of which differing from a member in the top digit at one prime "
          "%(top_digit)d), protected-area failures %(canary)d" % total)
    print("  disagreements: %d" % len(bad))
    for b in bad[:20]:
        print("  MISMATCH", b)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
