#!/usr/bin/env python3
"""
Brute-force test of PROOF-v2.md Section 5 (anchors of partial order) in (Z/n)^*.
Written from the mathematical statements of the note; reference implementation
(slow, literal). zn_lifted.c is the fast twin; their line outputs are diffed.

For every odd composite non-square n in [LO, HI):
  for every odd prime q with q^v || n-1, every j in 1..v:
    every g in [1,n-1] with g^(q^j) = 1 and gcd(g^(q^(j-1)) - 1, n) = 1  (Definition)
    deduplicated by the subgroup <g>;  for every such subgroup:
      * Lemma 1' is checked on the factorisation (orders mod p_i and p_i^e_i, q^j | p_i-1,
        j <= b_i <= v with q^(b_i) = #{x mod p_i^e_i : x^(q^v) = 1}, S_i cyclic,
        image of <g> = the subgroup of order q^j of S_i);
      * every b in [1,n-1] goes through the lifted condition for y = b^((n-1)/q^v);
      * the count is compared with |L|*A/|S| (Lemma C) and with the bounds
        |L|*q^(j(1-omega)) and (n-1)*q^(j(1-Omega)) (Lemma 2').
  pairs of anchors at two different odd primes, and every anchor together with the
  condition b^((n-1)/2) = +-1 mod n (the anchor at 2 at tested level 1).
For every odd prime n in [LO, PHI): every odd q | n-1, every j in 1..v: every b must pass.

usage: zn_lifted.py LO HI [PHI]        lines go to stdout, summary lines start with '#'
"""
import sys
from math import gcd

LO = int(sys.argv[1]) if len(sys.argv) > 1 else 9
HI = int(sys.argv[2]) if len(sys.argv) > 2 else 6000
PHI = int(sys.argv[3]) if len(sys.argv) > 3 else 3000

st = {}


def inc(key, by=1):
    st[key] = st.get(key, 0) + by


def factor(n):
    f = []
    d = 2
    while d * d <= n:
        if n % d == 0:
            e = 0
            while n % d == 0:
                n //= d
                e += 1
            f.append((d, e))
        d += 1 if d == 2 else 2
    if n > 1:
        f.append((n, 1))
    return f


def is_square(n):
    r = int(round(n ** 0.5))
    while r * r > n:
        r -= 1
    while (r + 1) * (r + 1) <= n:
        r += 1
    return r * r == n


def vq(m, q):
    k = 0
    while m % q == 0:
        m //= q
        k += 1
    return k


def lifted_lt(y, n, q, j, v):
    """The first half of the lifted condition, literally: None if y^(q^v) != 1,
    else (l, y^(q^l)) with l >= 0 least such that y^(q^(j+l)) = 1."""
    if pow(y, q ** v, n) != 1:
        return None
    l = 0
    while pow(y, q ** (j + l), n) != 1:
        l += 1
    return l, pow(y, q ** l, n)


def subgroup_of(g, n, order):
    return [pow(g, k, n) for k in range(order)]


def generators_of(elems, n, order):
    """Elements x of the cyclic group 'elems' whose powers run through the whole group."""
    es = set(elems)
    gens = set()
    for x in elems:
        if order <= 400:
            if len({pow(x, k, n) for k in range(order)}) == order:
                gens.add(x)
        else:
            # order of x: least m >= 1 with x^m = 1
            m, z = 1, x
            while z != 1:
                z = z * x % n
                m += 1
            if m == order:
                gens.add(x)
    return es, gens


def X(msg):
    inc("X_lines")
    print("X " + msg)


def do_prime(n):
    nm1 = n - 1
    for q, v in factor(nm1):
        if q == 2:
            continue
        m = nm1 // q ** v
        ys = [pow(b, m, n) for b in range(1, n)]
        for j in range(1, v + 1):
            qj = q ** j
            anchors = [g for g in range(1, n) if pow(g, qj, n) == 1 and gcd(pow(g, qj // q, n) - 1, n) == 1]
            seen = set()
            nsub = 0
            for g in anchors:
                if g in seen:
                    continue
                elems = subgroup_of(g, n, qj)
                es, gens = generators_of(elems, n, qj)
                seen |= gens
                nsub += 1
                rep = min(gens)
                cnt = 0
                for y in ys:
                    r = lifted_lt(y, n, q, j, v)
                    if r is None:
                        continue
                    l, t = r
                    if t in es and (l == 0 or t in gens):
                        cnt += 1
                print("R %d %d %d %d %d %d" % (n, q, v, j, rep, cnt))
                inc("prime_cases")
                if j < v:
                    inc("prime_cases_partial")
                inc("prime_bases_tested", n - 1)
                if cnt != n - 1:
                    inc("prime_rejections")
                    X("prime n=%d q=%d v=%d j=%d g=%d: only %d of %d bases pass" % (n, q, v, j, rep, cnt, n - 1))
            if nsub != 1:
                X("prime n=%d q=%d j=%d: %d anchor subgroups (expected 1)" % (n, q, j, nsub))


def do_composite(n, fac):
    omega = len(fac)
    Omega = sum(e for _, e in fac)
    nm1 = n - 1
    mods = [p ** e for p, e in fac]
    inc("composites")
    lazy = {}
    cases = []  # for the pair test: (q, j, rep, mode, bitset, num, den)
    for q, v in factor(nm1):
        if q == 2:
            continue
        qv = q ** v
        ys = None
        for j in range(1, v + 1):
            qj = q ** j
            inc("triples_nqj")
            anchors = [g for g in range(1, n) if pow(g, qj, n) == 1 and gcd(pow(g, qj // q, n) - 1, n) == 1]
            # ---- deduplicate by the subgroup generated
            seen = set()
            subs = []
            for g in anchors:
                if g in seen:
                    continue
                elems = subgroup_of(g, n, qj)
                es, gens = generators_of(elems, n, qj)
                if len(es) != qj:
                    X("n=%d q=%d j=%d g=%d: <g> has %d elements, not q^j" % (n, q, j, g, len(es)))
                for x in gens:
                    if not (pow(x, qj, n) == 1 and gcd(pow(x, qj // q, n) - 1, n) == 1):
                        X("n=%d q=%d j=%d: generator %d of <%d> is not an anchor" % (n, q, j, x, g))
                seen |= gens
                subs.append((min(gens), es, gens))
            print("N %d %d %d %d %d %d" % (n, q, v, j, len(anchors), len(subs)))
            phi = qj - qj // q
            alldiv = all((p - 1) % qj == 0 for p, _ in fac)
            exp_sub = phi ** (omega - 1) if alldiv else 0
            exp_anch = phi ** omega if alldiv else 0
            if len(subs) != exp_sub or len(anchors) != exp_anch:
                X("enum n=%d q=%d j=%d: %d anchors in %d subgroups, expected %d in %d" % (n, q, j, len(anchors), len(subs), exp_anch, exp_sub))
            if not subs:
                continue
            inc("triples_with_anchor")
            # ---- per-n and per-(n,q) data, by brute force, computed on first use
            if "L" not in lazy:
                half = [pow(b, nm1 // 2, n) for b in range(1, n)]
                lazy["L"] = sum(1 for h in half if h * h % n == 1)
                lazy["ex2"] = any(h == n - 1 for h in half)
                sg = 0
                for i, h in enumerate(half):
                    if h == 1 or h == n - 1:
                        sg |= 1 << i
                lazy["sign"] = sg
                Lf = 1
                for p, _ in fac:
                    Lf *= gcd(nm1, p - 1)
                if Lf != lazy["L"]:
                    X("n=%d: |L| brute %d != prod gcd(n-1,p_i-1) = %d" % (n, lazy["L"], Lf))
                Lb2 = sum(1 for b in range(1, n) if pow(b, nm1, n) == 1)
                if Lb2 != lazy["L"]:
                    X("n=%d: |L| two ways differ" % n)
                print("L %d %d %d %d" % (n, omega, Omega, lazy["L"]))
                inc("composites_with_anchor")
                # the 2-part: s, local 2-Sylow exponents of L_i by brute force
                s = vq(nm1, 2)
                ci = []
                for mi in mods:
                    c2 = sum(1 for x in range(1, mi) if pow(x, 2 ** s, mi) == 1)
                    ci.append(vq(c2, 2))
                    if 2 ** ci[-1] != c2:
                        X("n=%d: 2-Sylow count not a power of 2" % n)
                lazy["s"] = s
                lazy["ci"] = ci
                k = sum(1 for c in ci if c == s)
                if (k == omega) != lazy["ex2"]:
                    X("n=%d: existence of b with b^((n-1)/2)=-1 (%s) disagrees with 2^s | p_i-1 for all i" % (n, lazy["ex2"]))
                lazy["f2"] = (2, 2 ** omega) if k == omega else (1, 2 ** k)
            L = lazy["L"]
            if ys is None:
                ys = [pow(b, nm1 // qv, n) for b in range(1, n)]
                bi = []
                for (p, e), mi in zip(fac, mods):
                    c = sum(1 for x in range(1, mi) if pow(x, qv, mi) == 1)
                    k = vq(c, q)
                    if q ** k != c:
                        X("n=%d q=%d p=%d: #{x: x^(q^v)=1} = %d is not a power of q" % (n, q, p, c))
                    bi.append(k)
                    if k != min(v, vq(p - 1, q)):
                        X("n=%d q=%d p=%d: b_i brute %d != min(v, v_q(p-1))" % (n, q, p, k))
                    if k >= 1:
                        c1 = sum(1 for x in range(1, mi) if pow(x, q, mi) == 1)
                        if c1 != q:
                            X("n=%d q=%d p=%d: S_i not cyclic (%d elements of order dividing q)" % (n, q, p, c1))
                print("S %d %d %d %s" % (n, q, v, ",".join(str(k) for k in bi)))
            lts = [lifted_lt(y, n, q, j, v) for y in ys]
            # tested-level power b^((n-1)/q^j) = y^(q^(v-j))
            lvl_pow = [pow(y, q ** (v - j), n) for y in ys]
            # ---- Lemma 1' data that depends on (n,q,j) only
            tors = [sum(1 for x in range(1, mi) if pow(x, qj, mi) == 1) for mi in mods]
            bmin = min(bi)
            A = qj + phi * sum(q ** (omega * l) for l in range(1, bmin - j + 1))
            S = q ** sum(bi)
            for rep, es, gens in subs:
                # Lemma 1'
                for (p, e), mi, k, tcount in zip(fac, mods, bi, tors):
                    op = next(m for m in range(1, qj + 2) if pow(rep, m, p) == 1 or m == qj + 1)
                    om = next(m for m in range(1, qj + 2) if pow(rep, m, mi) == 1 or m == qj + 1)
                    if op != qj or om != qj:
                        X("lemma1' n=%d q=%d j=%d g=%d p=%d: orders %d, %d != q^j" % (n, q, j, rep, p, op, om))
                    if (p - 1) % qj:
                        X("lemma1' n=%d q=%d j=%d g=%d p=%d: q^j does not divide p-1" % (n, q, j, rep, p))
                    if not (j <= k <= v):
                        X("lemma1' n=%d q=%d j=%d p=%d: b_i=%d outside [j,v]" % (n, q, j, p, k))
                    img = {x % mi for x in es}
                    sub = {x for x in range(1, mi) if pow(x, qj, mi) == 1}
                    if len(img) != qj or img != sub or tcount != qj:
                        X("lemma1' n=%d q=%d j=%d g=%d p=%d: image of <g> is not the subgroup of order q^j" % (n, q, j, rep, p))
                # count
                bits = 0
                cnt = 0
                for i, r in enumerate(lts):
                    if r is None:
                        continue
                    l, t = r
                    if t in es and (l == 0 or t in gens):
                        cnt += 1
                        bits |= 1 << i
                lvlbits = 0
                lvl = 0
                for i, r in enumerate(lts):
                    if r is not None and lvl_pow[i] in es:
                        lvl += 1
                        lvlbits |= 1 << i
                if (L * A) % S:
                    X("n=%d q=%d j=%d: |L|*A/|S| not an integer" % (n, q, j))
                pred = L * A // S
                eqC = 1 if cnt * qj ** (omega - 1) == L else 0
                eq2 = 1 if cnt * qj ** (Omega - 1) == nm1 else 0
                print("C %d %d %d %d %d %d %d %d %d %d %d %d %d" % (n, q, v, j, rep, cnt, pred, A, S, L, eqC, eq2, lvl))
                inc("cases")
                inc("cases_partial" if j < v else "cases_full")
                if len(set(bi)) > 1:
                    inc("cases_unequal_b")
                inc("cases_bminus_j_%d" % (bmin - j))
                inc("cases_omega_%d" % omega)
                if Omega > omega:
                    inc("cases_nonsquarefree")
                if eqC:
                    inc("cases_eq_lemmaC")
                if eq2:
                    inc("cases_eq_lemma2")
                if cnt != pred:
                    inc("count_mismatch")
                    X("count n=%d q=%d v=%d j=%d g=%d: brute %d != predicted %d" % (n, q, v, j, rep, cnt, pred))
                if cnt * qj ** (omega - 1) > L:
                    inc("viol_lemmaC")
                    X("bound(C) n=%d q=%d j=%d g=%d: count %d > |L| q^(j(1-omega))" % (n, q, j, rep, cnt))
                if cnt * qj ** (Omega - 1) > nm1:
                    inc("viol_lemma2")
                    X("bound(2') n=%d q=%d j=%d g=%d: count %d > (n-1) q^(j(1-Omega))" % (n, q, j, rep, cnt))
                # tested-level variant (Lemma 2 of PROOF.md) is defined for a full anchor: all b_i = v
                full_exists = all(k == v for k in bi)
                if full_exists:
                    inc("lvl_cases")
                    if lvl * qj ** (omega - 1) != L:
                        inc("lvl_mismatch")
                        X("level n=%d q=%d v=%d j=%d g=%d: tested-level count %d != |L| q^(j(1-omega))" % (n, q, v, j, rep, lvl))
                # ---- with the anchor at 2 at tested level 1
                cnt2 = (bits & lazy["sign"]).bit_count()
                f2n, f2d = lazy["f2"]
                num = L * A * f2n
                den = S * f2d
                if num % den:
                    X("n=%d q=%d j=%d: prediction with 2 not an integer" % (n, q, j))
                pred2 = num // den
                print("T %d %d %d %d %d %d %d" % (n, q, j, rep, 1 if lazy["ex2"] else 0, cnt2, pred2))
                inc("two_cases")
                if lazy["ex2"]:
                    inc("two_cases_anchor2_exists")
                    if cnt2 * (2 * qj) ** (omega - 1) > L:
                        inc("viol_two")
                        X("bound with 2 n=%d q=%d j=%d g=%d: %d > |L| (2q^j)^(1-omega)" % (n, q, j, rep, cnt2))
                    if cnt2 * (2 * qj) ** (Omega - 1) > nm1:
                        inc("viol_two")
                        X("bound(2') with 2 n=%d q=%d j=%d g=%d: %d > (n-1)(2q^j)^(1-Omega)" % (n, q, j, rep, cnt2))
                if cnt2 != pred2:
                    inc("two_mismatch")
                    X("with 2: n=%d q=%d j=%d g=%d: brute %d != predicted %d" % (n, q, j, rep, cnt2, pred2))
                cases.append((q, j, rep, 0, bits, A, S))
                if full_exists and j < v:
                    cases.append((q, j, rep, 1, lvlbits, 1, qj ** (omega - 1)))
    # ---- pairs at two different odd primes
    for a in range(len(cases)):
        for c in range(a + 1, len(cases)):
            q1, j1, g1, m1, bits1, n1, d1 = cases[a]
            q2, j2, g2, m2, bits2, n2, d2 = cases[c]
            if q1 == q2:
                continue
            L = lazy["L"]
            both = bits1 & bits2
            cnt = both.bit_count()
            num = L * n1 * n2
            den = d1 * d2
            if num % den:
                X("pair n=%d: prediction not an integer" % n)
            pred = num // den
            cnt2 = (both & lazy["sign"]).bit_count()
            f2n, f2d = lazy["f2"]
            pred2 = (num * f2n) // (den * f2d)
            if (num * f2n) % (den * f2d):
                X("pair n=%d: prediction with 2 not an integer" % n)
            print("P %d %d %d %d %d %d %d %d %d %d %d %d %d" % (n, q1, j1, g1, m1, q2, j2, g2, m2, cnt, pred, cnt2, pred2))
            inc("pair_cases")
            if m1 == 0 and m2 == 0:
                inc("pair_cases_lifted_lifted")
            if cnt != pred or cnt2 != pred2:
                inc("pair_mismatch")
                X("pair n=%d (%d,%d,%d,%d) (%d,%d,%d,%d): %d/%d, with 2: %d/%d" % (n, q1, j1, g1, m1, q2, j2, g2, m2, cnt, pred, cnt2, pred2))
            d = q1 ** j1 * q2 ** j2
            if cnt * d ** (omega - 1) > L or cnt * d ** (Omega - 1) > nm1:
                inc("viol_pair")
                X("pair bound n=%d d=%d: count %d" % (n, d, cnt))
            if lazy["ex2"] and (cnt2 * (2 * d) ** (omega - 1) > L or cnt2 * (2 * d) ** (Omega - 1) > nm1):
                inc("viol_pair")
                X("pair bound with 2 n=%d d=%d: count %d" % (n, 2 * d, cnt2))


def main():
    for n in range(LO | 1, HI, 2):
        if n < 3:
            continue
        fac = factor(n)
        if len(fac) == 1 and fac[0][1] == 1:
            if n < PHI:
                inc("primes")
                do_prime(n)
            continue
        if is_square(n):
            continue
        do_composite(n, fac)
    for k in sorted(st):
        print("# %s %d" % (k, st[k]))


if __name__ == "__main__":
    main()
