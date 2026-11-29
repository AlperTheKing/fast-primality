#!/usr/bin/env python3
"""
sec6_brute.py -- independent brute-force test of Section 6 of PROOF-v2.md
(the 2-part of n^2-1 for n = 1 mod 4: the element G, condition 3+, Lemma 3'
second part, and "what the program computes").

Plain Python integers only.  R = (Z/n)[X]/(X^2 - a); an element is a pair
(x, y) meaning x + y*X.  Written from PROOF-v2.md sections 1 and 6 and
../PROOF.md sections 1-5 only, before reading setup_joint_root, joint_member
or ring_accept in a4v2.c.

Subcommands
  list  LIMIT              admissible (n, a) pairs for composite n < LIMIT
  sweep LIMIT              every admissible (n, a), n odd composite non-square,
                           n = 1 mod 4, n < LIMIT, every nonzero z of R
  big   n1,n2,... [-b K]   the same for the listed n with at most K bases each
  pair  n a                one pair
  primes LIMIT             every prime n = 1 mod 4 below LIMIT, least non-residue
"""
import sys, time, json, argparse
from math import gcd, isqrt
from collections import Counter
from itertools import combinations
from multiprocessing import Pool


# ----------------------------------------------------------------- integers
def jacobi(a, n):
    assert n > 0 and n % 2 == 1
    a %= n
    t = 1
    while a != 0:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                t = -t
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            t = -t
        a %= n
    return t if n == 1 else 0


def factor(n):
    out = []
    p = 2
    while p * p <= n:
        if n % p == 0:
            e = 0
            while n % p == 0:
                n //= p
                e += 1
            out.append((p, e))
        p += 1 if p == 2 else 2
    if n > 1:
        out.append((n, 1))
    return out


def is_prime(n):
    return n >= 2 and factor(n) == [(n, 1)]


def is_square(n):
    r = isqrt(n)
    return r * r == n


def odd_divisors(u):
    return [d for d in range(1, u + 1, 2) if u % d == 0]


# ------------------------------------------------------------- the ring R
def rmul(p, q, a, n):
    return ((p[0] * q[0] + a * p[1] * q[1]) % n, (p[0] * q[1] + p[1] * q[0]) % n)


def rpow(z, e, a, n):
    """z^e by the right-to-left binary method (generic, used for definitions)."""
    r = (1 % n, 0)
    b = (z[0] % n, z[1] % n)
    while e > 0:
        if e & 1:
            r = rmul(r, b, a, n)
        b = rmul(b, b, a, n)
        e >>= 1
    return r


def order_in(z, a, n, cap=1 << 20):
    one = (1 % n, 0)
    k = 1
    t = z
    while t != one:
        t = rmul(t, z, a, n)
        k += 1
        if k > cap:
            return None
    return k


# ------------------------------------------------------ bases and anchors
def admissible_bases(n):
    """a in [2, n-1] with a^((n-1)/2) = -1 mod n and Jacobi (a/n) = -1.
    Returns (list, #a with Jacobi -1, #a with a^((n-1)/2) = -1 but Jacobi != -1)."""
    adm = []
    jac_minus = 0
    euler_not_jac = 0
    for a in range(2, n):
        j = jacobi(a, n)
        e = pow(a, (n - 1) // 2, n)
        if j == -1:
            jac_minus += 1
        if e == n - 1:
            if j == -1:
                adm.append(a)
            else:
                euler_not_jac += 1
    return adm, jac_minus, euler_not_jac


def least_prime_base(n):
    """the base of step 2 of PROOF.md: least prime a with (a/n) = -1."""
    a = 2
    while True:
        if is_prime(a) and jacobi(a, n) == -1:
            return a
        a += 1


def odd_anchors(n, a):
    """Scalar chain with base a at the odd primes q | n-1 (PROOF-v2 step 3).
    Returns (anchors, chain_rejects); an anchor is (q, v, j, g_q) with j the
    order exponent: j = v full anchor, 0 < j < v anchor of partial order."""
    s = 0
    u = n - 1
    while u % 2 == 0:
        u //= 2
        s += 1
    anchors = []
    rejects = False
    for q, v in factor(u):
        gq = pow(a, (n - 1) // q ** v, n)
        j = 0
        t = gq
        while t != 1:
            t = pow(t, q, n)
            j += 1
            assert j <= v, "a^(n-1) != 1"
        if j == 0:
            continue
        x = pow(gq, q ** (j - 1), n)
        if gcd(x - 1, n) != 1:
            rejects = True
            continue
        anchors.append((q, v, j, gq))
    return anchors, rejects


def lifted_ok(y, q, v, j, sub, n):
    """lifted condition of Section 5 for an anchor of order q^j (j = v: plain membership)."""
    if pow(y, q ** v, n) != 1:
        return False
    l = 0
    while pow(y, q ** (j + l), n) != 1:
        l += 1
    t = pow(y, q ** l, n)
    if t not in sub:
        return False
    if l >= 1 and pow(t, q ** (j - 1), n) == 1:
        return False
    return True


# ------------------------------------------------------- local groups H_i
def local_group(n, a, p, e):
    """H_i = {units z of R/p^e : z^n = conj(z)} by enumeration of R/p^e."""
    pe = p ** e
    al = a % pe
    H = []
    for x in range(pe):
        for y in range(pe):
            if (x * x - al * y * y) % p == 0:
                continue
            if rpow((x, y), n, al, pe) == (x, (-y) % pe):
                H.append((x, y))
    order = len(H)
    cyclic = True
    for (l, _) in factor(order):
        cnt = sum(1 for z in H if rpow(z, l, al, pe) == (1, 0))
        if cnt != l:
            cyclic = False
    return order, cyclic


def v2(k):
    c = 0
    while k % 2 == 0:
        k //= 2
        c += 1
    return c


# ---------------------------------------------------------- one (n, a) pair
def analyze(task):
    n, a, stride = task
    t0 = time.time()
    viol = []                       # everything that does not match the note
    prime = is_prime(n)
    fac = factor(n)
    w = len(fac)
    Om = sum(e for _, e in fac)
    s = 0
    u = n - 1
    while u % 2 == 0:
        u //= 2
        s += 1
    assert n % 4 == 1 and s >= 2
    assert jacobi(a, n) == -1
    g = pow(a, u, n)
    assert pow(g, 1 << (s - 1), n) == n - 1, "a^((n-1)/2) != -1"
    h = pow(a, (u - 1) // 2, n)
    hinv = pow(h, -1, n)
    G = (0, h)
    m = (n * n - 1) >> (s + 1)
    if (m << (s + 1)) != n * n - 1 or m % 2 != 1:
        viol.append("m = (n^2-1)/2^(s+1) is not an odd integer")

    # ---- the element G
    if rmul(G, G, a, n) != (g, 0):
        viol.append("G^2 != g")
    if rpow(G, 1 << s, a, n) != (n - 1, 0):
        viol.append("G^(2^s) != -1")
    if (h * h * a) % n != g:
        viol.append("h^2 a != g")
    ordG = order_in(G, a, n)
    ordG_loc = [order_in((0, h % p ** e), a % p ** e, p ** e) for p, e in fac]
    if ordG != 1 << (s + 1) or any(o != 1 << (s + 1) for o in ordG_loc):
        viol.append("order of G is not 2^(s+1) in R or in some R_i: %r %r" % (ordG, ordG_loc))
    oddG = set(rpow(G, j, a, n) for j in range(1, 1 << (s + 1), 2))
    subg = set(pow(g, k, n) for k in range(1 << s))
    oddg = set(pow(g, k, n) for k in range(1, 1 << s, 2))
    cosetG = set((0, h * t % n) for t in subg)
    if len(subg) != 1 << s or len(oddg) != 1 << (s - 1):
        viol.append("<g> does not have 2^s elements")
    if len(oddG) != 1 << s or oddG != cosetG:
        viol.append("odd powers of G are not the coset G<g>")
    G_frob = rpow(G, n, a, n) == (0, (-h) % n)
    G_jac = jacobi((-h * h * a) % n, n)

    # ---- odd anchors from the same base
    anchors, chain_rejects = odd_anchors(n, a)
    subs = {}
    for (q, v, j, gq) in anchors:
        sub = set(pow(gq, k, n) for k in range(q ** j))
        if len(sub) != q ** j:
            viol.append("anchor at %d does not have order q^j" % q)
        subs[q] = sub

    fs = odd_divisors(u)
    jt = [jacobi(r, n) for r in range(n)]
    eW = (u - 1) // 2
    bits = bin(eW)[3:] if eW > 0 else ""
    sm1 = s - 1

    cntJ = [0, 0, 0]                # index jacobi+1, over nonzero z
    n_frob = 0                      # nonzero z with z^n = conj(z)
    nonunit_frob = 0                # of these, the non-units
    cross_checked = 0
    cross_bad = 0
    u0_total = 0                    # nonzero z with first coordinate of z^((n+1)/2) equal to 0
    Hrec = []                       # (x, y, N z, jac, in3, in3p, zm, y-labels)
    ident_bad = Counter()           # f -> # z in H with sigma*U != z^m
    equiv_bad = Counter()           # f -> # z in H with [program test] != [z in P3plus]
    outside_pass = Counter()        # (f, jac of norm, frob) -> # z not in H passing the program's joint test
    outside_u0 = Counter()          # (jac of norm, frob) -> # z not in H with U = yX
    zm2_bad = 0

    def joint(x, y, nz, ux, uy, f):
        E = u // f
        W = rpow((x, y), (E - 1) // 2, a, n)
        NW = (W[0] * W[0] - a * W[1] * W[1]) % n
        sigma = pow(NW, f, n) * pow(nz, (f - 1) // 2, n) % n
        passed = (ux == 0) and ((sigma * uy % n) * hinv % n in subg)
        return passed, sigma

    for x in range(n):
        xx = x * x
        for y in range(n):
            if not (x or y):
                continue
            nz = (xx - a * y * y) % n
            jz = jt[nz]
            cntJ[jz + 1] += 1
            # the chain of the note with f = 1: W = z^((u-1)/2), A = W^2 z = z^u,
            # B = A^(2^(s-1)) = z^((n-1)/2), U = B z = z^((n+1)/2), z^n = U B
            if eW == 0:
                wx, wy = 1, 0
            else:
                wx, wy = x, y
                for b in bits:
                    wx, wy = (wx * wx + a * wy * wy) % n, 2 * wx * wy % n
                    if b == '1':
                        wx, wy = (wx * x + a * wy * y) % n, (wx * y + wy * x) % n
            tx, ty = (wx * wx + a * wy * wy) % n, 2 * wx * wy % n
            bx, by = (tx * x + a * ty * y) % n, (tx * y + ty * x) % n
            for _ in range(sm1):
                bx, by = (bx * bx + a * by * by) % n, 2 * bx * by % n
            ux, uy = (bx * x + a * by * y) % n, (bx * y + by * x) % n
            zx, zy = (ux * bx + a * uy * by) % n, (ux * by + uy * bx) % n
            frob = (zx == x and (zy + y) % n == 0)
            if stride and (x * n + y) % stride == 0:
                cross_checked += 1
                if rpow((x, y), n, a, n) != (zx, zy) or rpow((x, y), (n + 1) // 2, a, n) != (ux, uy):
                    cross_bad += 1
            if ux == 0:
                u0_total += 1
            if not frob and ux != 0:
                continue
            if frob:
                n_frob += 1
            if frob and jz != 0:
                # ---- z in H
                z = (x, y)
                zm = rpow(z, m, a, n)
                in3p = zm in oddG
                t3 = pow(nz, u, n)
                in3 = t3 in oddg
                if rmul(zm, zm, a, n) != (t3, 0):
                    zm2_bad += 1
                for f in fs:
                    passed, sigma = joint(x, y, nz, ux, uy, f)
                    if (sigma * ux % n, sigma * uy % n) != zm:
                        ident_bad[f] += 1
                    if passed != in3p:
                        equiv_bad[f] += 1
                labels = tuple(pow(nz, (n - 1) // q ** v, n) for (q, v, j, gq) in anchors)
                Hrec.append((x, y, nz, jz, in3, in3p, zm, labels))
            else:
                # ---- z not in H: what would the program's joint test say?
                if frob:
                    nonunit_frob += 1
                if ux == 0:
                    outside_u0[(jz, frob)] += 1
                for f in fs:
                    passed, sigma = joint(x, y, nz, ux, uy, f)
                    if passed:
                        outside_pass[(f, jz, frob)] += 1

    # ------------------------------------------------------------ evaluation
    Hn = len(Hrec)
    Runits = cntJ[0] + cntJ[2]
    S = cntJ[0] + cntJ[1]
    if cross_bad:
        viol.append("chain value of z^n or z^((n+1)/2) differs from direct power: %d" % cross_bad)
    if cntJ[0] != cntJ[2]:
        viol.append("units of norm symbol -1 are not half of R*")
    chi = [jacobi(a, p) for p, e in fac]
    Runits_formula = 1
    for (p, e), c in zip(fac, chi):
        Runits_formula *= p ** (2 * (e - 1)) * (p - 1) * (p - c)
    if Runits != Runits_formula:
        viol.append("|R*| formula")
    if S != n * n - 1 - Runits // 2:
        viol.append("|S| != n^2-1-|R*|/2")

    # local groups
    loc = []
    if prime:
        loc = [(n * n - 1, True)]
    else:
        for p, e in fac:
            loc.append(local_group(n, a, p, e))
    prodloc = 1
    for o, c in loc:
        prodloc *= o
    if prodloc != Hn:
        viol.append("|H| != prod |H_i|: %d vs %r" % (Hn, loc))
    for (o, cyc), (p, e), c in zip(loc, fac, chi):
        if not cyc:
            viol.append("H_i not cyclic at p=%d" % p)
        if (n * n - 1) % o:
            viol.append("|H_i| does not divide n^2-1")
        if c == 1 and (p - 1) % o:
            viol.append("split: |H_i| does not divide p-1")
        if c == -1 and (p * p - 1) % o:
            viol.append("inert: |H_i| does not divide p^2-1")
        df = gcd(n * n - 1, p - 1) if c == 1 else gcd(n - p, p * p - 1)
        if df != o:
            viol.append("|H_i| != Damgard-Frandsen local count at p=%d: %d vs %d" % (p, o, df))
    v2loc = [v2(o) for o, c in loc]
    if any(t > s + 1 for t in v2loc):
        viol.append("v2(|H_i|) > s+1")
    all_full = all(t == s + 1 for t in v2loc)

    P3 = [r for r in Hrec if r[4]]
    P3p = [r for r in Hrec if r[5]]
    n3, n3p = len(P3), len(P3p)
    subset_ok = all(r[4] for r in P3p)
    if not subset_ok:
        viol.append("P3plus is not a subset of P3")
    num = Hn * (1 << s)
    den = 1 << ((s + 1) * w)
    pred3p = num // den if num % den == 0 else None
    if all_full:
        if pred3p is None or n3p != pred3p or n3p == 0:
            viol.append("|P3plus| = %d, predicted |H| 2^s / 2^((s+1)w) = %r" % (n3p, pred3p))
    else:
        if n3p != 0:
            viol.append("P3plus nonempty although some v2(|H_i|) < s+1")
    jac3p = Counter(r[3] for r in P3p)
    jac3 = Counter(r[3] for r in P3)
    if set(jac3p) - {-1}:
        viol.append("element of P3plus with norm symbol != -1: %r" % dict(jac3p))
    if zm2_bad:
        viol.append("z^m squared != N(z)^u for %d elements of H" % zm2_bad)
    for f in fs:
        if ident_bad[f]:
            viol.append("f=%d: sigma*U != z^m for %d elements of H" % (f, ident_bad[f]))
        if equiv_bad[f]:
            viol.append("f=%d: program test != membership in P3plus for %d elements of H" % (f, equiv_bad[f]))
    # uniformity of Lambda on H
    hist = Counter(r[6] for r in Hrec)
    lam_distinct = len(hist)
    lam_mult = sorted(set(hist.values()))
    if all_full:
        if lam_distinct != den or lam_mult != [Hn // den]:
            viol.append("Lambda not uniform on prod P_i: %d values, multiplicities %r" % (lam_distinct, lam_mult))
    # G itself
    G_in_H = any(r[0] == 0 and r[1] == h for r in Hrec)
    G_in_3p = any(r[0] == 0 and r[1] == h and r[5] for r in Hrec)

    # version 1 count for condition 3 (remark after Lemma 3 of PROOF.md)
    pred3 = None
    if (Hn * (1 << (s - 1))) % (1 << (s * w)) == 0:
        pred3 = Hn * (1 << (s - 1)) // (1 << (s * w))

    # ---- with odd anchors: every subset of the available anchors
    combos = []
    idx = list(range(len(anchors)))
    for k in range(len(idx) + 1):
        for sel in combos_of(idx, k):
            D = 1 << (s + 1)
            partial = False
            for i in sel:
                q, v, j, gq = anchors[i]
                D *= q ** j
                if j < v:
                    partial = True
            acc = 0
            acc_badjac = 0
            # joint uniformity of (Lambda, labels)
            jh = Counter()
            for r in Hrec:
                jh[(r[6],) + tuple(r[7][i] for i in sel)] += 1
                if not r[5]:
                    continue
                ok = True
                for i in sel:
                    q, v, j, gq = anchors[i]
                    if not lifted_ok(r[7][i], q, v, j, subs[q], n):
                        ok = False
                        break
                if ok:
                    acc += 1
                    if r[3] != -1:
                        acc_badjac += 1
            # count bound: acc <= |H| D^(1-w) / 2
            lhs = 2 * acc * D ** (w - 1)
            count_ok = lhs <= Hn
            count_eq = lhs == Hn
            # first bound: acc/|S| <= F D^(1-w), F = |H|/|R*|
            b1_ok = acc * Runits * D ** (w - 1) <= Hn * S
            # second bound: acc/|S| <= D^(1-Omega)
            b2_ok = acc * D ** (Om - 1) <= S
            b2_eq = acc * D ** (Om - 1) == S
            full_sel = not partial
            jdist = len(jh)
            jmult = sorted(set(jh.values()))
            if not count_ok:
                viol.append("D=%d: accepted %d > |H| D^(1-w)/2" % (D, acc))
            if full_sel and not count_eq:
                viol.append("D=%d (full anchors): accepted %d != |H| D^(1-w)/2 = %s" % (D, acc, Hn / (2 * D ** (w - 1))))
            if not b1_ok:
                viol.append("D=%d: first bound of Lemma 3 violated" % D)
            if not b2_ok:
                viol.append("D=%d: accepted/|S| = %d/%d > D^(1-Omega)" % (D, acc, S))
            if acc_badjac:
                viol.append("D=%d: accepted element with norm symbol != -1" % D)
            if full_sel:
                exp_dist = den
                for i in sel:
                    q, v, j, gq = anchors[i]
                    exp_dist *= q ** (v * w)
                if jdist != exp_dist or len(jmult) != 1:
                    viol.append("D=%d: (Lambda, odd labels) not uniform: %d values (expected %d), mult %r"
                                % (D, jdist, exp_dist, jmult))
            combos.append(dict(qs=[anchors[i][:3] for i in sel], D=D, partial=partial, accepted=acc,
                               count_eq=count_eq, b2_eq=b2_eq,
                               prob=acc / S, bound1=(Hn / Runits) * D ** (1 - w), bound2=float(D) ** (1 - Om)))

    res = dict(n=n, a=a, prime=prime, fac=fac, s=s, u=u, w=w, Om=Om, g=g, h=h, m=m,
               prog_base=(a == least_prime_base(n)),
               chi=chi, Runits=Runits, S=S, H=Hn, n_frob=n_frob, nonunit_frob=nonunit_frob,
               loc=[o for o, c in loc], v2loc=v2loc, all_full=all_full,
               P3=n3, P3pred=pred3, P3plus=n3p, P3plus_pred=pred3p, subset=subset_ok,
               jac3p={str(k): v for k, v in jac3p.items()}, jac3={str(k): v for k, v in jac3.items()},
               lam_distinct=lam_distinct, lam_mult=lam_mult,
               G_frob=G_frob, G_jac=G_jac, G_in_H=G_in_H, G_in_3p=G_in_3p,
               fs=fs, ident_bad=sum(ident_bad.values()), equiv_bad=sum(equiv_bad.values()),
               u0_total=u0_total,
               outside_u0={"%d,%d" % (k[0], int(k[1])): v for k, v in sorted(outside_u0.items())},
               outside_pass={"f=%d,jac=%d,frob=%d" % (k[0], k[1], int(k[2])): v for k, v in sorted(outside_pass.items())},
               anchors=[t[:3] for t in anchors], chain_rejects=chain_rejects, combos=combos,
               cross_checked=cross_checked, cross_bad=cross_bad,
               viol=viol, secs=round(time.time() - t0, 2))
    return res


def combos_of(idx, k):
    return list(combinations(idx, k))


# ------------------------------------------------------------------ primes
def analyze_prime(task):
    """prime n = 1 mod 4, a = least non-residue: every z with non-residue norm
    must satisfy 3+, by the definition and by the program's formula for every odd f | u."""
    n, stride = task
    t0 = time.time()
    viol = []
    a = 2
    while jacobi(a, n) != -1:
        a += 1
    s = 0
    u = n - 1
    while u % 2 == 0:
        u //= 2
        s += 1
    g = pow(a, u, n)
    if pow(g, 1 << (s - 1), n) != n - 1:
        viol.append("a^((n-1)/2) != -1 for a prime")
    h = pow(a, (u - 1) // 2, n)
    hinv = pow(h, -1, n)
    G = (0, h)
    m = (n * n - 1) >> (s + 1)
    if rmul(G, G, a, n) != (g, 0) or rpow(G, 1 << s, a, n) != (n - 1, 0) or order_in(G, a, n) != 1 << (s + 1):
        viol.append("G")
    oddG = set(rpow(G, j, a, n) for j in range(1, 1 << (s + 1), 2))
    subg = set(pow(g, k, n) for k in range(1 << s))
    fs = odd_divisors(u)
    jt = [jacobi(r, n) for r in range(n)]
    nonres = 0
    nonres_3p = 0
    res_3p = 0
    not_frob = 0
    formula_bad = Counter()
    ident_bad = Counter()
    res_formula_pass = Counter()
    for x in range(n):
        for y in range(n):
            if not (x or y):
                continue
            z = (x, y)
            nz = (x * x - a * y * y) % n
            jz = jt[nz]
            if jz == 0:
                viol.append("non-unit in a field?")
                continue
            if rpow(z, n, a, n) != (x, (-y) % n):
                not_frob += 1
            zm = rpow(z, m, a, n)
            in3p = zm in oddG
            U = rpow(z, (n + 1) // 2, a, n)
            if jz == -1:
                nonres += 1
                if in3p:
                    nonres_3p += 1
            elif in3p:
                res_3p += 1
            for f in fs:
                E = u // f
                W = rpow(z, (E - 1) // 2, a, n)
                NW = (W[0] * W[0] - a * W[1] * W[1]) % n
                sigma = pow(NW, f, n) * pow(nz, (f - 1) // 2, n) % n
                passed = (U[0] == 0) and ((sigma * U[1] % n) * hinv % n in subg)
                if (sigma * U[0] % n, sigma * U[1] % n) != zm:
                    ident_bad[f] += 1
                if jz == -1 and not passed:
                    formula_bad[f] += 1
                if jz == 1 and passed:
                    res_formula_pass[f] += 1
    if not_frob:
        viol.append("z^n != conj(z) for %d z" % not_frob)
    if nonres != nonres_3p:
        viol.append("%d z of non-residue norm fail 3+" % (nonres - nonres_3p))
    if res_3p:
        viol.append("%d z of residue norm satisfy 3+" % res_3p)
    if sum(formula_bad.values()):
        viol.append("program formula rejects z of non-residue norm: %r" % dict(formula_bad))
    if sum(ident_bad.values()):
        viol.append("sigma*U != z^m: %r" % dict(ident_bad))
    if sum(res_formula_pass.values()):
        viol.append("program formula accepts z of residue norm: %r" % dict(res_formula_pass))
    return dict(n=n, a=a, s=s, u=u, fs=fs, nonres=nonres, nonres_3p=nonres_3p, res_3p=res_3p,
                viol=viol, secs=round(time.time() - t0, 2))


# ------------------------------------------------------------------ driver
def candidates(limit, lo=9):
    return [n for n in range(lo, limit) if n % 4 == 1 and not is_prime(n) and not is_square(n)]


def line(r):
    out = ("n=%d=%s a=%d%s s=%d w=%d Om=%d chi=%s |R*|=%d |S|=%d |H|=%d loc=%s v2=%s "
           "|P3|=%d |P3+|=%d (pred %s) Jac(P3+)=%s Lam:%d vals x%s nonunitFrob=%d U0=%d outsideU0=%s "
           "outsidePass=%s fs=%s identBad=%d equivBad=%d anchors=%s%s"
           % (r['n'], "*".join("%d^%d" % (p, e) if e > 1 else "%d" % p for p, e in r['fac']), r['a'],
              "(prog)" if r['prog_base'] else "", r['s'], r['w'], r['Om'], r['chi'], r['Runits'], r['S'],
              r['H'], r['loc'], r['v2loc'], r['P3'], r['P3plus'], r['P3plus_pred'], r['jac3p'],
              r['lam_distinct'], r['lam_mult'], r['nonunit_frob'], r['u0_total'], r['outside_u0'],
              sum(r['outside_pass'].values()), len(r['fs']), r['ident_bad'], r['equiv_bad'],
              r['anchors'], " CHAIN-REJECTS" if r['chain_rejects'] else ""))
    for c in r['combos']:
        out += ("\n    D=%d%s qs=%s accepted=%d count_eq=%s prob=%.3e bound1=%.3e bound2=%.3e b2_eq=%s"
                % (c['D'], " partial" if c['partial'] else "", c['qs'], c['accepted'], c['count_eq'],
                   c['prob'], c['bound1'], c['bound2'], c['b2_eq']))
    if r['outside_pass']:
        out += "\n    outside_pass=%s" % r['outside_pass']
    out += "\n    viol=%s  (%.1fs)" % (r['viol'], r['secs'])
    return out


def run(tasks, procs, logname):
    t0 = time.time()
    results = []
    with Pool(procs) as pool:
        for r in pool.imap_unordered(analyze, tasks):
            results.append(r)
            print(line(r), flush=True)
    results.sort(key=lambda r: (r['n'], r['a']))
    with open(logname, "w") as fh:
        for r in results:
            fh.write(json.dumps(r) + "\n")
    summarize(results, time.time() - t0)
    return results


def summarize(results, wall):
    print("=" * 78)
    nv = sum(1 for r in results if r['viol'])
    print("pairs (n,a): %d   distinct n: %d   pairs with violations: %d   wall %.1fs   cpu %.1fs"
          % (len(results), len(set(r['n'] for r in results)), nv, wall, sum(r['secs'] for r in results)))
    print("elements z enumerated: %d   elements of H: %d   P3: %d   P3plus: %d"
          % (sum(r['n'] ** 2 - 1 for r in results), sum(r['H'] for r in results),
             sum(r['P3'] for r in results), sum(r['P3plus'] for r in results)))
    print("pairs with P3plus empty: %d   pairs with all v2(|H_i|)=s+1: %d"
          % (sum(1 for r in results if r['P3plus'] == 0), sum(1 for r in results if r['all_full'])))
    print("pairs where G in H: %d, G in P3plus: %d, Jacobi(N(G)) = -1: %d"
          % (sum(1 for r in results if r['G_in_H']), sum(1 for r in results if r['G_in_3p']),
             sum(1 for r in results if r['G_jac'] == -1)))
    print("(z,f) evaluations of the program formula on H: %d   identity failures: %d   equivalence failures: %d"
          % (sum(r['H'] * len(r['fs']) for r in results), sum(r['ident_bad'] for r in results),
             sum(r['equiv_bad'] for r in results)))
    print("z outside H passing the joint test for some f (by 'f,jac,frob'): %d"
          % sum(sum(r['outside_pass'].values()) for r in results))
    nc = sum(len(r['combos']) for r in results)
    print("anchor selections (D values) tested: %d   count bound attained with equality: %d   "
          "with partial anchors: %d   second bound attained: %d"
          % (nc, sum(1 for r in results for c in r['combos'] if c['count_eq']),
             sum(1 for r in results for c in r['combos'] if c['partial']),
             sum(1 for r in results for c in r['combos'] if c['b2_eq'])))
    worst = max(((c['prob'] / c['bound2'], r['n'], r['a'], c['D']) for r in results for c in r['combos']),
                default=None)
    print("largest prob/bound2 = %r" % (worst,))
    worst1 = max(((c['prob'] / c['bound1'], r['n'], r['a'], c['D']) for r in results for c in r['combos']),
                 default=None)
    print("largest prob/bound1 = %r" % (worst1,))
    for r in results:
        if r['viol']:
            print("VIOLATION n=%d a=%d: %s" % (r['n'], r['a'], r['viol']))


def pick_bases(n, k):
    adm, jm, enj = admissible_bases(n)
    if not adm:
        return []
    prof = {}
    for a in adm:
        an, rej = odd_anchors(n, a)
        prof.setdefault((tuple((q, v, j) for q, v, j, _ in an), rej), []).append(a)
    # first: least admissible base; then least base of every other anchor profile,
    # richest profiles first; then the largest admissible base
    chosen = [adm[0]]
    keys = sorted(prof, key=lambda t: (-len(t[0]), t[1]))
    for key in keys:
        a = prof[key][0]
        if a not in chosen:
            chosen.append(a)
    if adm[-1] not in chosen:
        chosen.append(adm[-1])
    return chosen[:k]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["list", "sweep", "big", "pair", "primes"])
    ap.add_argument("args", nargs="*")
    ap.add_argument("-j", "--procs", type=int, default=4)
    ap.add_argument("-b", "--bases", type=int, default=2)
    ap.add_argument("--stride", type=int, default=1,
                    help="cross-check the chain against direct powers for every stride-th z (0: never)")
    ap.add_argument("--log", default=None)
    o = ap.parse_args()
    if o.cmd == "list":
        limit = int(o.args[0])
        lo = int(o.args[1]) if len(o.args) > 1 else 9
        tot_n = tot_with = tot_pairs = tot_enj = 0
        for n in candidates(limit, lo):
            adm, jm, enj = admissible_bases(n)
            tot_n += 1
            tot_enj += enj
            if adm:
                tot_with += 1
                tot_pairs += len(adm)
                s = v2(n - 1)
                profs = Counter()
                for a in adm:
                    an, rej = odd_anchors(n, a)
                    profs[(tuple((q, v, j) for q, v, j, _ in an), rej)] += 1
                lp = least_prime_base(n)
                print("n=%d=%s s=%d u=%d admissible=%d (Jacobi -1: %d) least prime base %d %s profiles=%s"
                      % (n, factor(n), s, (n - 1) >> s, len(adm), jm, lp,
                         "admissible" if lp in adm else "NOT admissible", dict(profs)))
        print("candidates n: %d, with an admissible base: %d, pairs: %d, a with a^((n-1)/2)=-1 but Jacobi != -1: %d"
              % (tot_n, tot_with, tot_pairs, tot_enj))
    elif o.cmd == "sweep":
        limit = int(o.args[0])
        tasks = []
        for n in candidates(limit):
            adm, jm, enj = admissible_bases(n)
            tasks += [(n, a, o.stride) for a in adm]
        tasks.sort(key=lambda t: -t[0])
        run(tasks, o.procs, o.log or "sweep_%d.jsonl" % limit)
    elif o.cmd == "big":
        tasks = []
        for n in [int(t) for t in o.args[0].split(",")]:
            bs = pick_bases(n, o.bases)
            if not bs:
                print("n=%d=%s: no admissible base (no a with a^((n-1)/2) = -1)" % (n, factor(n)))
            tasks += [(n, a, o.stride) for a in bs]
        tasks.sort(key=lambda t: -t[0])
        run(tasks, o.procs, o.log or "big.jsonl")
    elif o.cmd == "pair":
        run([(int(o.args[0]), int(o.args[1]), o.stride)], 1, o.log or "pair.jsonl")
    elif o.cmd == "primes":
        limit = int(o.args[0])
        tasks = [(n, o.stride) for n in range(5, limit) if n % 4 == 1 and is_prime(n)]
        tasks.sort(key=lambda t: -t[0])
        t0 = time.time()
        results = []
        with Pool(o.procs) as pool:
            for r in pool.imap_unordered(analyze_prime, tasks):
                results.append(r)
        results.sort(key=lambda r: r['n'])
        with open(o.log or "primes_%d.jsonl" % limit, "w") as fh:
            for r in results:
                fh.write(json.dumps(r) + "\n")
                print("p=%d a=%d s=%d u=%d fs=%d nonres=%d nonres_3+=%d res_3+=%d viol=%s (%.1fs)"
                      % (r['n'], r['a'], r['s'], r['u'], len(r['fs']), r['nonres'], r['nonres_3p'],
                         r['res_3p'], r['viol'], r['secs']))
        print("=" * 78)
        print("primes: %d   z of non-residue norm: %d   satisfying 3+: %d   (z,f) formula evaluations: %d   "
              "primes with violations: %d   wall %.1fs cpu %.1fs"
              % (len(results), sum(r['nonres'] for r in results), sum(r['nonres_3p'] for r in results),
                 sum((r['n'] ** 2 - 1) * len(r['fs']) for r in results),
                 sum(1 for r in results if r['viol']), time.time() - t0, sum(r['secs'] for r in results)))


if __name__ == "__main__":
    main()
