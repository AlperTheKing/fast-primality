#!/usr/bin/env python3
"""Independent exhaustive check of PROOF.md Lemma 1 (scalar part) and Lemma 2.

Written by the reviewer before opening anything in ref/ or neon/.

For every odd composite n in the requested range (non-squares by default,
squares too with --squares) and every prime q | n-1, q^v || n-1:

  * ALL anchors g in [1,n-1] (g^(q^v) = 1 and gcd(g^(q^(v-1)) - 1, n) = 1) are
    listed by brute force over g.
  * existence is compared with  "v_q(p-1) >= v for every prime p | n".
  * for every anchor: exact order modulo every p^e (by stepping through the
    powers), q^v | p-1, and <g> mod p^e == q-Sylow subgroup of L_i (L_i and its
    Sylow subgroup found by brute force over the residues modulo p^e).
  * for every tested level 1 <= kappa <= v and every anchor: the subgroup
    <h>, h = g^(q^(v-kappa)), is listed, and the number of b in [1,n-1] with
    b^((n-1)/q^kappa) in <h> is counted by brute force over b.
  * for every non-empty set of anchored primes, every choice of levels and
    every choice of anchors (collapsed by the subgroup <h> they generate, since
    the predicate depends on g only through that set), the number of b accepted
    at all of them is counted.

Compared with:   count * d^(omega-1) == |L|          (claimed equality)
                 count * d^(Omega-1) <= n-1          (claimed bound)
                 every accepted b has b^(n-1) == 1
                 d | p-1 for every prime p | n
"""
import sys
import itertools
from math import gcd
from collections import Counter


def factor(n):
    f = {}
    d = 2
    while d * d <= n:
        while n % d == 0:
            f[d] = f.get(d, 0) + 1
            n //= d
        d += 1 if d == 2 else 2
    if n > 1:
        f[n] = f.get(n, 0) + 1
    return f


def vq(x, q):
    v = 0
    while x % q == 0:
        x //= q
        v += 1
    return v


def isqrt_exact(n):
    r = int(n ** 0.5)
    while r * r > n:
        r -= 1
    while (r + 1) * (r + 1) <= n:
        r += 1
    return r * r == n


class Stats:
    def __init__(self):
        self.n_count = 0
        self.nq_pairs = 0
        self.nq_anchored = 0
        self.nq_unanchored = 0
        self.anchors = 0
        self.single_cases = 0          # (n,q,kappa,anchor g)
        self.single_subgroups = 0      # (n,q,kappa,distinct <h>)
        self.combo_cases = 0           # (n, set of >=2 primes, levels, subgroup tuple)
        self.combo_anchor_tuples = 0   # same, counted with multiplicity of anchors
        self.viol = []
        self.max_tight = (0.0, None)   # max of count*d^(Omega-1)/(n-1)
        self.by_shape = Counter()      # (omega, Omega) -> number of anchored n
        self.multi_anchor_n = 0

    def bad(self, msg):
        self.viol.append(msg)
        print("VIOLATION:", msg, flush=True)


def check_n(n, st, max_combo_tuples=200000, verbose=False):
    fac = factor(n)
    primes = sorted(fac)
    omega = len(primes)
    Omega = sum(fac.values())
    if omega == 1 and Omega == 1:
        return  # prime
    pes = [p ** fac[p] for p in primes]
    st.n_count += 1

    # L by brute force, and the claimed order prod gcd(n-1, p_i-1)
    Lsize = sum(1 for b in range(1, n) if pow(b, n - 1, n) == 1)
    claimed = 1
    for p in primes:
        claimed *= gcd(n - 1, p - 1)
    if Lsize != claimed:
        st.bad(f"n={n}: |L|={Lsize} but prod gcd(n-1,p-1)={claimed}")

    # local groups L_i by brute force
    Li = []
    for p, pe in zip(primes, pes):
        li = [x for x in range(1, pe) if x % p and pow(x, n - 1, pe) == 1]
        if len(li) != gcd(n - 1, p - 1):
            st.bad(f"n={n}: |L_i| mod {pe} is {len(li)}, claimed {gcd(n-1,p-1)}")
        Li.append(li)

    anchored = {}   # q -> (v, anchors)
    for q in sorted(factor(n - 1)):
        v = vq(n - 1, q)
        Q = q ** v
        st.nq_pairs += 1
        anchors = [g for g in range(1, n)
                   if pow(g, Q, n) == 1 and gcd(pow(g, Q // q, n) - 1, n) == 1]
        expect = all(vq(p - 1, q) >= v for p in primes)
        if bool(anchors) != expect:
            st.bad(f"n={n} q={q} v={v}: anchors exist={bool(anchors)} but "
                   f"min v_q(p-1)>=v is {expect}")
        if not anchors:
            st.nq_unanchored += 1
            continue
        st.nq_anchored += 1
        st.anchors += len(anchors)
        if len(anchors) != ((Q // q) * (q - 1)) ** omega:
            st.bad(f"n={n} q={q} v={v}: {len(anchors)} anchors, expected "
                   f"{((Q//q)*(q-1))**omega}")
        # Lemma 1 for every anchor
        for i, (p, pe) in enumerate(zip(primes, pes)):
            if (p - 1) % Q:
                st.bad(f"n={n} q={q} v={v}: q^v does not divide p-1, p={p}")
            # q-Sylow subgroup of L_i by brute force
            big = Q
            while big < pe:
                big *= q
            syl = frozenset(x for x in Li[i] if pow(x, big, pe) == 1)
            if len(syl) != Q:
                st.bad(f"n={n} q={q} v={v}: q-Sylow of L_i mod {pe} has order "
                       f"{len(syl)}, claimed {Q}")
            for g in anchors:
                # exact order of g modulo p and modulo p^e, by stepping
                for mod in (p, pe):
                    x = g % mod
                    k = 1
                    while x != 1:
                        x = x * g % mod
                        k += 1
                        if k > mod:
                            break
                    if k != Q:
                        st.bad(f"n={n} q={q} v={v} g={g}: order mod {mod} is {k}")
                gen = set()
                x = 1
                for _ in range(Q):
                    gen.add(x)
                    x = x * g % pe
                if frozenset(gen) != syl:
                    st.bad(f"n={n} q={q} v={v} g={g}: <g> mod {pe} is not the "
                           f"q-Sylow subgroup of L_i")
        anchored[q] = (v, anchors)

    if not anchored:
        return
    st.by_shape[(omega, Omega)] += 1
    if len(anchored) > 1:
        st.multi_anchor_n += 1

    # power tables and subgroup lists per (q, kappa)
    pw = {}        # (q,kappa) -> list of b^((n-1)/q^kappa) mod n, index b
    subs = {}      # (q,kappa) -> dict frozenset(<h>) -> number of anchors giving it
    for q, (v, anchors) in anchored.items():
        for kappa in range(1, v + 1):
            e = (n - 1) // q ** kappa
            tab = [0] * n
            for b in range(1, n):
                tab[b] = pow(b, e, n)
            pw[(q, kappa)] = tab
            groups = Counter()
            for g in anchors:
                h = pow(g, q ** (v - kappa), n)
                S = []
                x = 1
                for _ in range(q ** kappa):
                    S.append(x)
                    x = x * h % n
                if x != 1:
                    st.bad(f"n={n} q={q} kappa={kappa} g={g}: h^(q^kappa) != 1")
                fs = frozenset(S)
                if len(fs) != q ** kappa:
                    st.bad(f"n={n} q={q} kappa={kappa} g={g}: |<h>| = {len(fs)}")
                # exact local order q^kappa
                for p, pe in zip(primes, pes):
                    if pow(h, q ** (kappa - 1), p) == 1:
                        st.bad(f"n={n} q={q} kappa={kappa} g={g}: h has smaller "
                               f"order mod {p}")
                groups[fs] += 1
            subs[(q, kappa)] = groups

    qlist = sorted(anchored)
    for rsize in range(1, len(qlist) + 1):
        for qsub in itertools.combinations(qlist, rsize):
            for levels in itertools.product(*[range(1, anchored[q][0] + 1) for q in qsub]):
                keys = list(zip(qsub, levels))
                d = 1
                for q, kappa in keys:
                    d *= q ** kappa
                for p in primes:
                    if (p - 1) % d:
                        st.bad(f"n={n} d={d}: d does not divide p-1, p={p}")
                # classify every b by its tuple of power values
                tabs = [pw[k] for k in keys]
                cls = Counter(zip(*[t[1:] for t in tabs]))
                # sanity: total number of b classified
                assert sum(cls.values()) == n - 1
                grouplists = [list(subs[k].items()) for k in keys]
                ntuples = 1
                for gl in grouplists:
                    ntuples *= len(gl)
                if ntuples > max_combo_tuples:
                    st.bad(f"n={n} keys={keys}: {ntuples} subgroup tuples exceeds cap; "
                           f"NOT CHECKED")
                    continue
                for choice in itertools.product(*grouplists):
                    count = 0
                    mult = 1
                    for (_, m) in choice:
                        mult *= m
                    for vals in itertools.product(*[fs for (fs, _) in choice]):
                        count += cls.get(vals, 0)
                    # accepted b must lie in L: check on the classes directly
                    if rsize == 1:
                        st.single_subgroups += 1
                        st.single_cases += mult
                    else:
                        st.combo_cases += 1
                        st.combo_anchor_tuples += mult
                    if count * d ** (omega - 1) != Lsize:
                        st.bad(f"n={n} fac={fac} keys={keys}: accepted={count}, "
                               f"d^(1-omega)|L| = {Lsize}/{d**(omega-1)}")
                    if count * d ** (Omega - 1) > n - 1:
                        st.bad(f"n={n} fac={fac} keys={keys}: accepted={count} > "
                               f"(n-1)/d^(Omega-1)")
                    tight = count * d ** (Omega - 1) / (n - 1)
                    if tight > st.max_tight[0]:
                        st.max_tight = (tight, (n, dict(fac), keys, count))
                # acceptance at ONE anchored prime implies b^(n-1)=1: every
                # value x in any tested subgroup satisfies x^(q^kappa)=1, so a b
                # whose power is x has b^(n-1)=1.  Checked directly as well:
                if rsize == 1:
                    (q, kappa) = keys[0]
                    tab = tabs[0]
                    allvals = set()
                    for fs in subs[keys[0]]:
                        allvals |= fs
                    for b in range(1, n):
                        if tab[b] in allvals and pow(b, n - 1, n) != 1:
                            st.bad(f"n={n} q={q} kappa={kappa} b={b}: accepted "
                                   f"but b^(n-1) != 1")
    if verbose:
        print(f"n={n} fac={fac} anchored={ {q: (v, len(a)) for q, (v, a) in anchored.items()} }",
              flush=True)


def report(st, title):
    print(f"== {title}")
    print(f"composite n examined          : {st.n_count}")
    print(f"(n,q) pairs, q | n-1          : {st.nq_pairs}")
    print(f"  with at least one anchor    : {st.nq_anchored}")
    print(f"  with no anchor (confirmed)  : {st.nq_unanchored}")
    print(f"anchors enumerated            : {st.anchors}")
    print(f"single-prime cases (n,q,kappa,g)        : {st.single_cases}")
    print(f"  distinct (n,q,kappa,<h>)              : {st.single_subgroups}")
    print(f"multi-prime cases (distinct subgroup tuples): {st.combo_cases}")
    print(f"  counted with anchor multiplicity      : {st.combo_anchor_tuples}")
    print(f"n with >=2 anchored primes    : {st.multi_anchor_n}")
    print(f"anchored n by (omega,Omega)   : {dict(sorted(st.by_shape.items()))}")
    print(f"max accepted*d^(Omega-1)/(n-1): {st.max_tight[0]:.6f} at {st.max_tight[1]}")
    print(f"violations                    : {len(st.viol)}")
    sys.stdout.flush()


def main():
    args = sys.argv[1:]
    squares = False
    if "--squares" in args:
        squares = True
        args.remove("--squares")
    verbose = False
    if "-v" in args:
        verbose = True
        args.remove("-v")
    if args and args[0] == "range":
        lo, hi = int(args[1]), int(args[2])
        st = Stats()
        for n in range(lo | 1, hi + 1, 2):
            if n < 9:
                continue
            if not squares and isqrt_exact(n):
                continue
            check_n(n, st, verbose=verbose)
        report(st, f"all odd composite n in [{lo},{hi}]"
                   + (" including squares" if squares else " (non-squares)"))
    elif args and args[0] == "list":
        st = Stats()
        for s in args[1:]:
            check_n(int(s), st, verbose=verbose)
        report(st, "listed n")
    elif args and args[0] == "file":
        st = Stats()
        for line in open(args[1]):
            line = line.split("#")[0].strip()
            if line:
                check_n(int(line.split()[0]), st, verbose=verbose)
        report(st, f"n from {args[1]}")
    else:
        print("usage: enum_lemma2.py range LO HI [--squares] | list n... | file F")
        sys.exit(2)
    sys.exit(1 if st.viol else 0)


if __name__ == "__main__":
    main()
