#!/usr/bin/env python3
"""Part 2: torus anchors of partial order (PROOF-v2.md Section 5, torus side of Lemma 1',
Lemma C and Lemma 3' first part), by enumeration.

For an odd composite non-square n, a discriminant c with (c/n) = -1, an odd prime q with
q^v || n+1, v >= 2, and 1 <= j < v:

  T    = {x0 + x1 X : x0^2 - c x1^2 = 1}            every solution, by a table of squares
  anchors of order q^j: every g in T with g^(q^j) = 1 and gcd(x0 - 1, n) = 1 for
         g^(q^(j-1)) = x0 + x1 X; grouped by the subgroup <g>
  S'   = {u in T : u^(q^v) = 1} (= the q-part of {u : u^(n+1) = 1}), and locally
         S'_i = the same modulo p_i^e_i, |S'_i| = q^b_i, by enumeration of T_i
  H    = {units z : z^n = conj(z)}, from the local groups H_i by the Chinese remainder
         theorem; H_i by one power per projective class w and the scalars lam with
         (lam w)^n = lam^n w^n  (every unit is lam * w for one class); checked against the
         plain enumeration of all n^2 elements when n <= NAIVE
  y'   = (conj(z)/z)^((n+1)/q^v) for every z in H
  lifted condition for <g>: l least with y'^(q^(j+l)) = 1; accept iff y'^(q^l) in <g>
         and, if l >= 1, y'^(q^l) generates <g>

Compared: the number of accepted z with |H| A / |S'| (A of Lemma C with b = min b_i and
omega = number of prime factors), the number of accepted y in S' with A, and the bound
|H| q^(j(1-omega)).  Also: Lemma 1' (orders, b_i = min(v, v_q(p_i - chi_i)), number of
anchors), uniformity of y' on S', the same count among the z with (Norm(z)/n) = -1.

usage: part2_torus.py LIMIT [JOBS] [extra n:c ...]   (composites below LIMIT, then the extra pairs)
       part2_torus.py primes LIMIT                   (primes below LIMIT)
"""
import sys
import time
from itertools import product
from math import gcd, isqrt
from multiprocessing import Pool

from common import jacobi, is_prime, factor, vq, rmul, rpow, rconj, rnorm, crt_pair

NAIVE = 420  # below this modulus H is also enumerated element by element
HCAP = 60000  # above this order H is not listed; the distribution of y' comes from the local groups
ONE = (1, 0)


def c_list(n):
    if n % 4 == 3:
        return [-1]
    if n % 8 == 5:
        return [2]
    return [c for c in range(2, 30) if jacobi(c, n) == -1]


def torus(n, c):
    """all (x0, x1) with x0^2 - c x1^2 = 1 modulo n"""
    sq = {}
    for x in range(n):
        sq.setdefault(x * x % n, []).append(x)
    out = []
    for x1 in range(n):
        for x0 in sq.get((1 + c * x1 * x1) % n, ()):
            out.append((x0, x1))
    return out


def local_H(p, e, c, n):
    """H_i = {units z of R/p^e : z^n = conj(z)}; also the number of units"""
    M = p ** e
    by = {}
    for lam in range(1, M):
        if lam % p:
            by.setdefault(pow(lam, n - 1, M), []).append(lam)
    nlam = sum(len(v) for v in by.values())
    H, units = [], 0
    reps = [(1, s) for s in range(M)] + [(s, 1) for s in range(0, M, p)]
    for w in reps:
        if (w[0] * w[0] - c * w[1] * w[1]) % p == 0:
            continue
        units += nlam
        wn = rpow(w, n, c, M)
        wc = (w[0], (-w[1]) % M)
        mu = wn[0] * pow(wc[0], -1, M) % M if wc[0] % p else wn[1] * pow(wc[1], -1, M) % M
        if (mu * wc[0] - wn[0]) % M or (mu * wc[1] - wn[1]) % M or mu % p == 0:
            continue
        for lam in by.get(pow(mu, -1, M), ()):  # (lam w)^n = lam^n mu conj(w) = lam conj(w)
            H.append((lam * w[0] % M, lam * w[1] % M))
    return H, units


def naive_H(n, c):
    H = []
    for x0 in range(n):
        for x1 in range(n):
            if gcd(x0 * x0 - c * x1 * x1, n) != 1:
                continue
            z = (x0, x1)
            if rpow(z, n, c, n) == (x0, (-x1) % n):
                H.append(z)
    return H


def crt_product(parts, mods):
    """all tuples of the local lists as elements modulo the product"""
    out = [((0, 0), 1)]
    for lst, M in zip(parts, mods):
        nxt = []
        for (a, m) in out:
            for b in lst:
                nxt.append(((crt_pair(a[0], m, b[0], M), crt_pair(a[1], m, b[1], M)), m * M))
        out = nxt
    return [a for a, _ in out]


def lemma_c_A(q, j, b, w):
    phi = q ** j - q ** (j - 1)
    return q ** j + phi * sum(q ** (w * l) for l in range(1, b - j + 1))


def analyse(n, c, extra=False):
    """all cases (q, j, subgroup) of one pair (n, c); list of result lines and a tally"""
    fac = factor(n)
    w = len(fac)
    lines, tally, bad = [], {}, []

    def add(k, v=1):
        tally[k] = tally.get(k, 0) + v

    qs = [q for q, e in factor(n + 1) if q > 2 and e >= 2]
    if not qs:
        return lines, tally, bad
    add("pairs (n, c) examined")
    T = torus(n, c)
    # |T| = prod p^(e-1) (p - chi)
    chis = [jacobi(c, p) for p, _ in fac]
    expT = 1
    for (p, e), chi in zip(fac, chis):
        expT *= p ** (e - 1) * (p - chi)
    if len(T) != expT:
        bad.append("n=%d c=%d |T|=%d expected %d" % (n, c, len(T), expT))
    H = None
    for q in qs:
        v = vq(n + 1, q)
        qv = q ** v
        # the q-part S' of T and the exponent k(u) of the order of each of its elements
        Sp = {}
        for u in T:
            if rpow(u, qv, c, n) == ONE:
                k, x = 0, u
                while x != ONE:
                    x = rpow(x, q, c, n)
                    k += 1
                Sp[u] = k
        # local structure by enumeration of T_i
        bs, loc_ok = [], True
        for (p, e), chi in zip(fac, chis):
            M = p ** e
            Ti = torus(M, c)
            Ci = [u for u in Ti if rpow(u, n + 1, c, M) == ONE]
            Si = [u for u in Ci if rpow(u, qv, c, M) == ONE]
            if len(Ci) != gcd(n + 1, p - chi):
                bad.append("n=%d c=%d p=%d: |{u in T_i: u^(n+1)=1}| = %d, gcd(n+1, p-chi) = %d" % (n, c, p, len(Ci), gcd(n + 1, p - chi)))
            bi = 0
            while q ** bi < len(Si):
                bi += 1
            if q ** bi != len(Si) or bi != min(v, vq(p - chi, q)):
                bad.append("n=%d c=%d q=%d p=%d: |S'_i| = %d, expected q^min(v, v_q(p-chi))" % (n, c, q, p, len(Si)))
                loc_ok = False
            # cyclic: an element of order q^bi exists
            if bi and not any(rpow(u, q ** (bi - 1), c, M) != ONE for u in Si):
                bad.append("n=%d c=%d q=%d p=%d: S'_i not cyclic" % (n, c, q, p))
            bs.append(bi)
        sizeS = 1
        for bi in bs:
            sizeS *= q ** bi
        if len(Sp) != sizeS:
            bad.append("n=%d c=%d q=%d: |S'| = %d, product of the local orders %d" % (n, c, q, len(Sp), sizeS))
        yvals = None
        for j in range(1, v):
            add("triples (n, c, q, j) examined")
            # every anchor of order q^j
            anchors = []
            for u, k in Sp.items():
                if 1 <= k <= j:
                    x = rpow(u, q ** (j - 1), c, n)
                    if gcd(x[0] - 1, n) == 1:
                        anchors.append(u)
            possible = all((p - chi) % q ** j == 0 for (p, _), chi in zip(fac, chis))
            phi = q ** j - q ** (j - 1)
            if len(anchors) != (phi ** w if possible else 0):
                bad.append("n=%d c=%d q=%d j=%d: %d anchors, Lemma 1' predicts %d" % (n, c, q, j, len(anchors), phi ** w if possible else 0))
            if not anchors:
                add("triples without anchors")
                continue
            add("triples with anchors")
            # subgroups
            groups = {}
            for g in anchors:
                elems, x = [], ONE
                for _ in range(q ** j):
                    elems.append(x)
                    x = rmul(x, g, c, n)
                if x != ONE or len(set(elems)) != q ** j:
                    bad.append("n=%d c=%d q=%d j=%d: anchor not of order q^j" % (n, c, q, j))
                key = frozenset(elems)
                groups.setdefault(key, []).append(g)
            if len(groups) != phi ** (w - 1) or any(len(m) != phi for m in groups.values()):
                bad.append("n=%d c=%d q=%d j=%d: %d subgroups, expected phi(q^j)^(w-1)" % (n, c, q, j, len(groups)))
            # Lemma 1': order q^j modulo every p_i and p_i^e_i; j <= b_i <= v
            for g in anchors:
                for (p, e), bi in zip(fac, bs):
                    for M in (p, p ** e):
                        gl = (g[0] % M, g[1] % M)
                        if rpow(gl, q ** j, c, M) != ONE or rpow(gl, q ** (j - 1), c, M) == ONE:
                            bad.append("n=%d c=%d q=%d j=%d: anchor not of exact order q^j modulo %d" % (n, c, q, j, M))
                    if not j <= bi <= v:
                        bad.append("n=%d c=%d q=%d j=%d: b_i = %d outside [j, v]" % (n, c, q, j, bi))
            # H and the values y'
            if H is None:
                parts, mods = [], []
                for (p, e) in fac:
                    Hi, units = local_H(p, e, c, n)
                    chi = jacobi(c, p)
                    if units != p ** (2 * (e - 1)) * (p - 1) * (p - chi):
                        bad.append("n=%d c=%d p=%d: unit count %d" % (n, c, p, units))
                    # the local order quoted in PROOF.md (Damgard-Frandsen); for e = 1 it is the whole statement
                    if e == 1:
                        dfo = gcd(n - p, p * p - 1) if chi == -1 else gcd(n * n - 1, p - 1)
                        add("local groups H_i compared with gcd(n-p, p^2-1) / gcd(n^2-1, p-1)")
                        if len(Hi) != dfo:
                            bad.append("n=%d c=%d p=%d: |H_i| = %d, formula %d" % (n, c, p, len(Hi), dfo))
                    parts.append(Hi)
                    mods.append(p ** e)
                sizeH = 1
                for part in parts:
                    sizeH *= len(part)
                big = sizeH > HCAP
                H = [] if big else crt_product(parts, mods)
                if big:
                    add("pairs with |H| above %d: y' from the local groups only" % HCAP)
                elif n <= NAIVE:
                    add("pairs with H also enumerated over all n^2 elements")
                    if sorted(H) != sorted(naive_H(n, c)):
                        bad.append("n=%d c=%d: H by classes and CRT differs from the plain enumeration" % (n, c))
                else:
                    # spot check of the definition on the combined elements
                    for z in H[:: max(1, len(H) // 50)]:
                        if gcd(rnorm(z, c, n), n) != 1 or rpow(z, n, c, n) != rconj(z, n):
                            bad.append("n=%d c=%d: element of H fails z^n = conj(z)" % (n, c))
                Hneg = [jacobi(rnorm(z, c, n), n) == -1 for z in H]
            if yvals is None:
                ex = (n + 1) // qv
                # (a) from the local groups: the pairs (y' mod p^e, symbol of the norm) of every z_i in H_i,
                #     combined by the Chinese remainder theorem
                loc = []
                for part, M, (p, e) in zip(parts, mods, fac):
                    d = {}
                    for z in part:
                        N = rnorm(z, c, M)
                        zc = rconj(z, M)
                        sq2 = rmul(zc, zc, c, M)
                        Ni = pow(N, -1, M)
                        y = rpow((sq2[0] * Ni % M, sq2[1] * Ni % M), ex, c, M)
                        eps = jacobi(N, p) if e % 2 else 1
                        d[(y, eps)] = d.get((y, eps), 0) + 1
                    loc.append(d)
                yloc = {}
                for combo in product(*[list(d.items()) for d in loc]):
                    y, m, eps, cnt = (0, 0), 1, 1, 1
                    for ((yi, ei), k), M in zip(combo, mods):
                        y = (crt_pair(y[0], m, yi[0], M), crt_pair(y[1], m, yi[1], M))
                        m *= M
                        eps *= ei
                        cnt *= k
                    rec = yloc.setdefault(y, [0, 0])
                    rec[0] += cnt
                    rec[1] += cnt if eps == -1 else 0
                # (b) directly from every z of H (when H was built)
                yvals = {}
                for z, neg in zip(H, Hneg):
                    N = rnorm(z, c, n)
                    zc = rconj(z, n)
                    s = rmul(zc, zc, c, n)
                    Ni = pow(N, -1, n)
                    u = (s[0] * Ni % n, s[1] * Ni % n)
                    y = rpow(u, ex, c, n)
                    rec = yvals.setdefault(y, [0, 0])
                    rec[0] += 1
                    rec[1] += neg
                if big:
                    yvals = yloc
                else:
                    add("triples (n, c, q) with y' computed both from every z of H and from the local groups")
                    if yvals != yloc:
                        bad.append("n=%d c=%d q=%d: the two computations of the distribution of y' differ" % (n, c, q))
                # y' in S', onto, uniform
                if set(yvals) != set(Sp):
                    bad.append("n=%d c=%d q=%d: the values y' are not exactly S' (%d values, |S'| = %d)" % (n, c, q, len(yvals), len(Sp)))
                if sizeH % len(Sp) or any(r[0] * len(Sp) != sizeH for r in yvals.values()):
                    bad.append("n=%d c=%d q=%d: y' not uniform on S'" % (n, c, q))
                nneg = sum(r[1] for r in yvals.values())
                if not big and nneg != sum(Hneg):
                    bad.append("n=%d c=%d q=%d: count of negative norm symbols" % (n, c, q))
                if nneg and any(r[1] * len(Sp) != nneg for r in yvals.values()):
                    bad.append("n=%d c=%d q=%d: y' not uniform on S' among the z of negative norm symbol" % (n, c, q))
            b = min(bs)
            A = lemma_c_A(q, j, b, w)
            for key, members in sorted(groups.items(), key=lambda kv: min(kv[1])):
                gens = set(members)
                # lifted condition for every y in S'
                passing, bylevel = 0, {}
                acc = accneg = 0
                for y in Sp:
                    l, x = 0, rpow(y, q ** j, c, n)
                    while x != ONE:
                        x = rpow(x, q, c, n)
                        l += 1
                    assert l <= v - j
                    yl = rpow(y, q ** l, c, n)
                    ok = yl in key and (l == 0 or yl in gens)
                    # the generator clause is implied by the minimality of l: count if it ever decides
                    if yl in key and l >= 1 and yl not in gens:
                        add("y with l >= 1 in <g> but not a generator")
                    if ok:
                        passing += 1
                        bylevel[l] = bylevel.get(l, 0) + 1
                        r = yvals.get(y, (0, 0))
                        acc += r[0]
                        accneg += r[1]
                add("cases (n, c, q, j, subgroup)")
                add("cases with omega = %d" % w)
                add("cases with q = %d" % q)
                if any(e > 1 for _, e in fac):
                    add("cases with n not squarefree")
                if extra:
                    add("cases from the constructed moduli")
                if b > j:
                    add("cases with b > j (elements pass at height l >= 1)")
                    if max(bylevel) < 1:
                        bad.append("n=%d c=%d q=%d j=%d: no element at positive height although b > j" % (n, c, q, j))
                if len(set(bs)) > 1:
                    add("cases with unequal b_i")
                if j >= 2:
                    add("cases with j >= 2")
                status = []
                if passing != A:
                    status.append("A-MISMATCH")
                    bad.append("n=%d c=%d q=%d j=%d: %d elements of S' pass, Lemma C gives A = %d" % (n, c, q, j, passing, A))
                if acc * len(Sp) != sizeH * A:
                    status.append("COUNT-MISMATCH")
                    bad.append("n=%d c=%d q=%d j=%d: %d of |H| = %d pass, |H| A/|S'| = %s" % (n, c, q, j, acc, sizeH, sizeH * A / len(Sp)))
                if accneg * len(Sp) != nneg * A:
                    status.append("NEG-MISMATCH")
                    bad.append("n=%d c=%d q=%d j=%d: negative-symbol count %d, expected %s" % (n, c, q, j, accneg, nneg * A / len(Sp)))
                lhs, rhs = acc * q ** (j * (w - 1)), sizeH
                if lhs > rhs:
                    status.append("BOUND-VIOLATED")
                    bad.append("n=%d c=%d q=%d j=%d: %d accepted > |H| q^(j(1-w)) = %s" % (n, c, q, j, acc, rhs / q ** (j * (w - 1))))
                elif lhs == rhs:
                    add("cases where the bound |H| q^(j(1-omega)) is attained")
                    status.append("bound attained")
                    # for omega >= 2 equality needs b_1 = ... = b_omega = j (for omega = 1 the bound is |H| itself)
                    if w >= 2 and any(bi != j for bi in bs):
                        bad.append("n=%d c=%d q=%d j=%d: bound attained although some b_i != j" % (n, c, q, j))
                else:
                    add("cases strictly below the bound")
                    if all(bi == j for bi in bs):
                        bad.append("n=%d c=%d q=%d j=%d: below the bound although all b_i = j" % (n, c, q, j))
                if nneg == 0:
                    add("cases where no z in H has norm symbol -1")
                lines.append("n=%d=%s c=%d chi=%s q=%d v=%d j=%d b=%s |T|=%d |H|=%d Hneg=%d |S'|=%d g=%d+%dX A=%d pass_in_S'=%d by_height=%s accepted=%d expected=%d bound=%s accepted_neg=%d %s"
                             % (n, "*".join("%d^%d" % pe if pe[1] > 1 else "%d" % pe[0] for pe in fac), c,
                                "".join("+" if x > 0 else "-" for x in chis), q, v, j, bs, len(T), sizeH, nneg, len(Sp),
                                min(members)[0], min(members)[1], A, passing, sorted(bylevel.items()), acc,
                                sizeH * A // len(Sp), "%d/%d" % (sizeH, q ** (j * (w - 1))), accneg, " ".join(status) or "ok"))
    return lines, tally, bad


def work(task):
    n, c, extra = task
    return (n, c) + analyse(n, c, extra)


def analyse_prime(n, c):
    """prime n: every nonzero z must pass for every anchor of partial order"""
    tally, bad, lines = {}, [], []

    def add(k, v=1):
        tally[k] = tally.get(k, 0) + v

    qs = [q for q, e in factor(n + 1) if q > 2 and e >= 2]
    T = torus(n, c)
    if len(T) != n + 1:
        bad.append("prime n=%d c=%d: |T| = %d" % (n, c, len(T)))
    for q in qs:
        v = vq(n + 1, q)
        qv = q ** v
        Sp = [u for u in T if rpow(u, qv, c, n) == ONE]
        if len(Sp) != qv:
            bad.append("prime n=%d c=%d q=%d: |S'| = %d" % (n, c, q, len(Sp)))
        ex = (n + 1) // qv
        # y' for every projective class of z; each class has n - 1 elements
        classes = [(1, s) for s in range(n)] + [(0, 1)]
        ys = {}
        for wz in classes:
            N = rnorm(wz, c, n)
            assert N  # c is a non-residue: no zero divisors
            zc = rconj(wz, n)
            s = rmul(zc, zc, c, n)
            Ni = pow(N, -1, n)
            y = rpow((s[0] * Ni % n, s[1] * Ni % n), ex, c, n)
            ys[y] = ys.get(y, 0) + 1
        if n <= 110:
            # all n^2 - 1 elements, one by one
            add("primes with every z enumerated one by one")
            ys2 = {}
            for x0 in range(n):
                for x1 in range(n):
                    if x0 or x1:
                        z = (x0, x1)
                        zc = rconj(z, n)
                        s = rmul(zc, zc, c, n)
                        Ni = pow(rnorm(z, c, n), -1, n)
                        y = rpow((s[0] * Ni % n, s[1] * Ni % n), ex, c, n)
                        ys2[y] = ys2.get(y, 0) + 1
            if ys2 != {y: k * (n - 1) for y, k in ys.items()}:
                bad.append("prime n=%d c=%d q=%d: classes and plain enumeration differ" % (n, c, q))
        for j in range(1, v):
            anchors = []
            for u in Sp:
                if rpow(u, q ** j, c, n) == ONE:
                    x = rpow(u, q ** (j - 1), c, n)
                    if gcd(x[0] - 1, n) == 1:
                        anchors.append(u)
            groups = {}
            for g in anchors:
                elems, x = [], ONE
                for _ in range(q ** j):
                    elems.append(x)
                    x = rmul(x, g, c, n)
                groups.setdefault(frozenset(elems), []).append(g)
            if len(groups) != 1 or len(anchors) != q ** j - q ** (j - 1):
                bad.append("prime n=%d c=%d q=%d j=%d: %d anchors in %d subgroups" % (n, c, q, j, len(anchors), len(groups)))
            for key, members in groups.items():
                gens = set(members)
                rejected = 0
                heights = {}
                for y, k in ys.items():
                    if rpow(y, qv, c, n) != ONE:
                        rejected += k
                        continue
                    l, x = 0, rpow(y, q ** j, c, n)
                    while x != ONE:
                        x = rpow(x, q, c, n)
                        l += 1
                    yl = rpow(y, q ** l, c, n)
                    if not (yl in key and (l == 0 or yl in gens)):
                        rejected += k
                    else:
                        heights[l] = heights.get(l, 0) + k * (n - 1)
                add("prime cases (n, c, q, j)")
                add("prime cases with q = %d" % q)
                add("elements z checked (n^2 - 1 per case)", n * n - 1)
                if rejected:
                    bad.append("PRIME REJECTED: n=%d c=%d q=%d j=%d: %d classes of z fail the lifted condition" % (n, c, q, j, rejected))
                lines.append("prime n=%d c=%d q=%d v=%d j=%d anchors=%d accepted=%d of %d by_height=%s"
                             % (n, c, q, v, j, len(anchors), sum(heights.values()), n * n - 1, sorted(heights.items())))
    return lines, tally, bad


def work_prime(task):
    n, c = task
    return (n, c) + analyse_prime(n, c)


def main():
    t0 = time.time()
    if sys.argv[1] == "primes":
        limit = int(sys.argv[2])
        tasks = []
        for n in range(3, limit, 2):
            if is_prime(n) and any(q > 2 and e >= 2 for q, e in factor(n + 1)):
                tasks += [(n, c) for c in c_list(n)]
        fn = work_prime
        print("primes below %d with q^2 | n+1 for an odd prime q: %d, pairs (n, c): %d" % (limit, len({n for n, _ in tasks}), len(tasks)))
    else:
        limit = int(sys.argv[1])
        jobs = int(sys.argv[2]) if len(sys.argv) > 2 else 4
        tasks = []
        for n in range(9, limit, 2):
            if is_prime(n) or isqrt(n) ** 2 == n:
                continue
            if any(q > 2 and e >= 2 for q, e in factor(n + 1)):
                tasks += [(n, c, False) for c in c_list(n)]
        print("odd composite non-squares below %d with q^2 | n+1 for an odd prime q: %d, pairs (n, c): %d"
              % (limit, len({n for n, _, _ in tasks}), len(tasks)))
        for spec in sys.argv[3:]:
            a, _, b = spec.partition(":")
            tasks.append((int(a), int(b), True))
        fn = work
    jobs = int(sys.argv[2]) if len(sys.argv) > 2 and sys.argv[1] != "primes" else 4
    total, allbad, out = {}, [], []
    with Pool(jobs) as pool:
        for res in pool.imap_unordered(fn, tasks, chunksize=4):
            n, c, lines, tally, bad = res
            out += [(n, c, x) for x in lines]
            allbad += bad
            for k, v in tally.items():
                total[k] = total.get(k, 0) + v
    for _, _, x in sorted(out):
        print(x)
    print()
    for k in sorted(total):
        print("%10d  %s" % (total[k], k))
    print("mismatches: %d" % len(allbad))
    for x in allbad[:40]:
        print("  MISMATCH", x)
    print("%.1f s" % (time.time() - t0))
    return 1 if allbad else 0


if __name__ == "__main__":
    sys.exit(main())
