#!/usr/bin/env python3
"""Part 4: ring_accept (with joint_member, the lifted conditions, the torus conditions)
and scalar_accept of a4v2.c on chosen witnesses, in the state prepared by a4_decide
itself (harness_hook), against the definition of the rounds (ringref.py).

small    odd composite non-squares n in a range with every base a <= AMAX for which
         (a/n) = -1 and a^((n-1)/2) = -1 mod n, in three option sets.  Witnesses: every
         nonzero element of R for n <= 130; otherwise every element of H (or a sample of it
         when |H| is large) from local generators by CRT, the powers of X, random elements;
         scalar round: every base (n <= 3000) or elements of L and random bases.
primes   primes n = 1 mod 4 and 3 mod 4 of one, two and three words with prescribed
         prime powers in n-1 and n+1 (anchors of full and partial order on both sides,
         linear tables and baby steps, condition 3+ for s = v2(n-1) from 2 to 16).
         Random witnesses: the program must accept every z whose norm has symbol -1.
large    composites of one to three words from families with many liars for the fixed
         chain: p(2p-1), p(k(p-1)+1), r(2r-1)(4r-3).  Witnesses in H built from the
         factorization: powers of X times elements with trivial labels (accepted), times
         an element of prime-power order at ONE prime (labels off the diagonal), times
         elements of the q-Sylow subgroups (all label combinations at a partial anchor),
         random elements of H and of R.

usage: test_ring.py small|hunt|primes|large|all [quick|full|san] [jobs]
"""
import itertools, random, subprocess, sys, time
from concurrent.futures import ProcessPoolExecutor
from common import *
from ringref import *

BASE = ["--no-trial", "--no-fallback", "-B", "64", "-k", "12"]
COUNT_MAX = int(os.environ.get("COUNT_MAX", "400"))
ORIGINAL = os.path.join(HERE, "..", "..", "target", "a4v2")  # the author's build of the unmodified source


def new_stats():
    return dict(plans=0, zq=0, z_contract=0, z_accept=0, z_reject=0, bq=0, b_accept=0, b_reject=0, learnt_roots=0, plan_problems=0,
                reasons={}, feats={})


def add_stats(a, b):
    for k, v in b.items():
        if isinstance(v, dict):
            for kk, vv in v.items():
                a[k][kk] = a[k].get(kk, 0) + vv
        else:
            a[k] += v


def features(P):
    f = []
    rec = P.rec
    if P.J2:
        f.append("J2 (condition 3+)")
        f.append("J2 with s = %2d, %d-word modulus" % (P.s, int(rec["k"])))
    if any(X.gap == 0 and X.kap < X.v for X in P.sa + P.ta):
        f.append("anchor at a truncated level")
    if any(X.gap for X in P.sa):
        f.append("partial scalar anchor")
    if any(X.gap for X in P.ta):
        f.append("partial torus anchor")
    if P.ta:
        f.append("torus anchors")
    if P.q_learn:
        f.append("learning")
    if any(X.q > 48 for X in P.sa):
        f.append("scalar baby-step anchor")
    if any(X.q > 48 for X in P.ta):
        f.append("torus baby-step anchor")
    if any(X.q != 2 and X.gap == 0 for X in P.sa):
        f.append("full odd scalar anchor")
    f.append("%d-word modulus" % int(rec["k"]))
    return f


def check_block(P, zq, zans, bq, bans, st, bad, label, root=None):
    n, R = P.n, P.R
    for z, line in zip(zq, zans):
        tok = line.split(None, 5)
        jac, later, first, lo, croot = (int(x) for x in tok[:5])
        why = tok[5] if len(tok) > 5 else "-"
        ref = P.ring(z)
        got = "ok" if later else WHY.get(why, "?" + why)
        st["zq"] += 1
        jref = jacobi(R.norm(z), n)
        if jref == -1:
            st["z_contract"] += 1
            st["z_accept" if ref == "ok" else "z_reject"] += 1
            key = ref
        else:
            key = "(norm symbol %+d) %s" % (jref, ref)
        st["reasons"][key] = st["reasons"].get(key, 0) + 1
        if ref == "ok" and jref == -1:
            for side, l in P.heights:
                key = "ok, %s partial anchor at height %s" % (side, "0" if l == 0 else ">= 1")
                st["reasons"][key] = st["reasons"].get(key, 0) + 1
        prob = None
        if jac != jref:
            prob = "Jacobi symbol of the norm"
        elif got != ref:
            prob = "ring round: program %s, definition %s" % (got, ref)
        elif P.q_learn and ref not in ("nonunit",) and first != later:
            prob = "first ring round (with learning) differs from a later one"
        elif P.q_learn and ref == "ok":
            cls, gamma = P.learnt(z)
            if cls != lo or croot != gamma:
                prob = "learning: program class %d root %d, definition class %d root %d" % (lo, croot, cls, gamma)
        if prob:
            bad.append(dict(what=prob, n=n, a=P.a, c=P.c, z=z, plan=label, line=line, in_contract=jref == -1))
    cz = sum(1 for line in zans if line.split(None, 2)[0] == "-1" and line.split(None, 2)[1] == "1")
    cb = sum(1 for line in bans if line == "1")
    for b, line in zip(bq, bans):
        ref = P.scalar(b, root)
        st["bq"] += 1
        if ref:
            for side, l in P.heights:
                key = "scalar round ok, partial anchor at height %s" % ("0" if l == 0 else ">= 1")
                st["reasons"][key] = st["reasons"].get(key, 0) + 1
        st["b_accept" if ref else "b_reject"] += 1
        if int(line) != ref:
            bad.append(dict(what="scalar round: program %s, definition %d" % (line, ref), n=n, a=P.a, b=b, plan=label, root=root))
    return cz, cb


def zlines(zq):
    return ["Z %d %d" % z for z in zq]


def blines(bq):
    return ["B %d" % b for b in bq]


def plan_label(opts, rec):
    return "%s :: sa=%s ta=%s J2=%s q=%s D=%s" % (" ".join(str(o) for o in opts), rec["sa"], rec["ta"], rec["J2"], rec["q"], rec["D"])


def run_plans(binary, items, st, bad):
    """items: (opts, n, PlanRef, zq, bq).  Runs the witnesses, then the scalar rounds with learnt roots."""
    res = run_blocks(binary, [(opts, n, zlines(zq) + blines(bq)) for opts, n, P, zq, bq in items])
    again = []
    for (opts, n, P, zq, bq), (rec, sa, ta, j2, ans, head) in zip(items, res):
        assert rec is not None and head == P.head, (head, P.head)
        label = plan_label(opts, rec)
        st["plans"] += 1
        for f in features(P):
            st["feats"][f] = st["feats"].get(f, 0) + 1
        if P.problems:
            st["plan_problems"] += 1
            bad.append(dict(what="plan: " + "; ".join(P.problems), n=n, a=P.a, plan=label))
        P.counts = check_block(P, zq, ans[:len(zq)], bq, ans[len(zq):], st, bad, label)
        P.accepted = len(set(z for z, line in zip(zq, ans[:len(zq)]) if line.startswith("-1 1 ")))
        if P.q_learn and P.fewer > 0 and bq:
            roots = []
            for z, line in zip(zq, ans[:len(zq)]):
                tok = line.split(None, 5)
                if int(tok[3]) == 1 and int(tok[4]) not in roots:
                    roots.append(int(tok[4]))
            for g in roots[:2]:
                again.append((opts, n, P, g, bq, label))
    if again:
        res = run_blocks(binary, [(opts, n, ["LR %d" % g] + blines(bq) + ["LU"]) for opts, n, P, g, bq, label in again])
        for (opts, n, P, g, bq, label), (rec, sa, ta, j2, ans, head) in zip(again, res):
            assert ans[0] == "LR ok" and ans[-1] == "LU ok"
            st["learnt_roots"] += 1
            check_block(P, [], [], bq, ans[1:-1], st, bad, label + " + learnt root", root=g)


def probe(binary, cases):
    """cases: (opts, n) -> list of PlanRef or None"""
    res = run_blocks(binary, [(opts, n, []) for opts, n in cases])
    out = []
    for (opts, n), (rec, sa, ta, j2, ans, head) in zip(cases, res):
        if rec is None:
            out.append(None)
            continue
        P = PlanRef(rec, sa, ta, j2, opts)
        P.head = head
        out.append(P)
    return out


# ---------------------------------------------------------------- small composites

def small_candidates(lo, hi, amax):
    out = []
    for n in range(lo | 1, hi, 2):
        if is_prime(n):
            # tiny primes as well: every unit with norm symbol -1 must be accepted
            if 5 <= n < 130:
                out.extend((n, a) for a in range(2, 8) if jacobi(a, n) == -1)
            continue
        if isqrt(n) ** 2 == n:
            continue
        fac = factor(n)
        s = vq(n - 1, 2)
        if any(vq(p - 1, 2) < s for p, _ in fac):
            continue  # a^((n-1)/2) = -1 mod p needs 2^s | p - 1
        for a in range(2, min(n, amax + 1)):
            if jacobi(a, n) == -1 and pow(a, (n - 1) // 2, n) == n - 1:
                out.append((n, a))
    return out


def small_witnesses(P, rng, hcap):
    n, c, R = P.n, P.c, P.R
    fac = factor(n)
    zq = []
    info = "sample"
    if n <= 130:
        zq = [(x0, x1) for x0 in range(n) for x1 in range(n) if (x0, x1) != (0, 0)]
        info = "all of R"
    else:
        zq = [R.pow((0, 1), j) for j in range(1, 41)]
        zq += [(rng.randrange(n), rng.randrange(n)) for _ in range(120)]
        if all(e == 1 for _, e in fac):
            primes = [p for p, _ in fac]
            crt = CRT(primes)
            gens = [local_H(n, c, p, rng) for p in primes]
            total = 1
            for _, d in gens:
                total *= d
            if total <= hcap:
                tuples = itertools.product(*[range(d) for _, d in gens])
                info = "all of H"
            else:
                tuples = [tuple(rng.randrange(d) for _, d in gens) for _ in range(hcap)]
                info = "sample of H"
            loc = [Ring(p, c) for p in primes]
            tabs = []
            for (w, d), L in zip(gens, loc):
                if d <= 20000:
                    row, cur = [], (1, 0)
                    for _ in range(d):
                        row.append(cur)
                        cur = L.mul(cur, w)
                    tabs.append(row)
                else:
                    tabs.append(None)
            for t in tuples:
                parts = [tab[e] if tab is not None else L.pow(w, e) for e, tab, L, (w, d) in zip(t, tabs, loc, gens)]
                zq.append(crt.elt(parts))
    if n <= 3000:
        bq = list(range(1, n))
    else:
        bq = [rng.randrange(1, n) for _ in range(150)] + [pow(P.a, i, n) for i in range(1, 60)]
        if all(e == 1 for _, e in fac):
            primes = [p for p, _ in fac]
            crt = CRT(primes)
            for _ in range(700):
                bq.append(crt([pow(rng.randrange(1, p), (p - 1) // gcd(n - 1, p - 1), p) for p in primes]))
    return zq, bq, info


def small_job(task):
    cands, mode, seed, binary = task
    rng = random.Random(seed)
    st, bad = new_stats(), []
    optsets = [lambda a: BASE + ["--force-dyadic", "-a", a], lambda a: ["--no-trial", "--no-fallback", "-k", "24", "-a", a],
               lambda a: BASE + ["-J", "-a", a]]
    cases = [(f(a), n) for n, a in cands for f in optsets]
    plans = probe(binary, cases)
    seen, items = set(), []
    noplan = 0
    infos = {}
    for (opts, n), P in zip(cases, plans):
        if P is None:
            noplan += 1
            continue
        rec = P.rec
        sig = (n, P.a, rec["sa"], rec["ta"], rec["J2"], rec["q"], rec["em"], rec["ep"], rec["t"] if P.ta else "", rec["chain"])
        if sig in seen:
            continue
        seen.add(sig)
        zq, bq, info = small_witnesses(P, rng, 400 if mode == "quick" else 1500)
        infos[info] = infos.get(info, 0) + 1
        P.info = info
        items.append((opts, n, P, zq, bq))
    if items:
        run_plans(binary, items, st, bad)
    # the harness against the unmodified program: `a4v2 count` puts every element of R and
    # every base through the same code and prints the numbers of accepted ones
    # ... and when all of H was asked (n <= COUNT_MAX): the program must accept as many elements of R
    # as the harness saw accepted in H, i.e. nothing outside H
    for opts, n, P, zq, bq in items:
        if not (P.info == "all of R" or (P.info == "all of H" and n <= COUNT_MAX)):
            continue
        out = subprocess.run([ORIGINAL] + [str(o) for o in opts] + ["count", str(n)], capture_output=True, text=True)
        rec = parse("X " + out.stdout.strip()) if out.returncode == 0 else {}
        key = P.info + ": counts compared with target/a4v2 count"
        infos[key] = infos.get(key, 0) + 1
        if rec.get("racc2") != str(P.accepted) or rec.get("sacc") != str(P.counts[1]) or rec.get("racc") != rec.get("racc2") or \
                rec.get("sa") != P.rec["sa"] or rec.get("ta") != P.rec["ta"] or rec.get("D") != P.rec["D"]:
            bad.append(dict(what="harness and target/a4v2 count differ: harness racc=%d sacc=%d, program %s" % (P.accepted, P.counts[1], out.stdout.strip()[:300]),
                            n=n, a=P.a, plan=plan_label(opts, P.rec)))
    return st, bad, dict(cases=len(cases), noplan=noplan, infos=infos)


# ---------------------------------------------------------------- composites with a torus anchor of partial order

def hunt_candidates(lo, hi, amax):
    """(n, a): composite n with q^2 | n+1 for a small odd q, a base that passes the scalar
    chain, q | p - chi(p) for every prime p of n, and a torus side with many solutions of
    u^(n+1) = 1 -- the inputs on which the fixed torus element can give an anchor of
    partial order.  The fixed ring element t + X is then varied with -t."""
    out = []
    for n in range(lo | 1, hi, 2):
        qs = [q for q in (3, 5, 7, 11, 13) if (n + 1) % (q * q) == 0]
        if not qs or is_prime(n) or isqrt(n) ** 2 == n:
            continue
        fac = factor(n)
        s = vq(n - 1, 2)
        if any(vq(p - 1, 2) < s for p, _ in fac):
            continue
        dens = 1.0
        for p, _ in fac:
            dens *= gcd((n - 1) // 2, p - 1) / (p - 1)
        if dens * amax < 0.5:
            continue
        for a in range(2, min(n, amax + 1)):
            if jacobi(a, n) != -1 or pow(a, (n - 1) // 2, n) != n - 1:
                continue
            c = -1 if n % 4 == 3 else 2 if n % 8 == 5 else a
            xs = [chi(c, p) for p, _ in fac]
            if 0 in xs or not any(all((p - x) % q == 0 for (p, _), x in zip(fac, xs)) for q in qs):
                continue
            d2 = 1.0
            for (p, _), x in zip(fac, xs):
                d2 *= gcd(n + 1, p - x) / (p - x)
            if d2 >= 0.02:
                out.append((n, a))
    return out


def hunt_job(task):
    cands, mode, seed, binary = task
    rng = random.Random(seed)
    st, bad = new_stats(), []
    cases = [(BASE + ["-J", "-a", a, "-t", t], n) for n, a in cands for t in range(1, 97)]
    cases += [(BASE + ["-J", "--no-ladder", "-a", a, "-t", t], n) for n, a in cands for t in range(1, 9)]
    plans = probe(binary, cases)
    seen, items, noplan = set(), [], 0
    infos = {}
    for (opts, n), P in zip(cases, plans):
        if P is None:
            noplan += 1
            continue
        if not any(X.gap for X in P.ta):
            continue
        sig = (n, P.a, P.rec["sa"], P.rec["ta"], tuple(X.h for X in P.ta))
        if sig in seen:
            continue
        seen.add(sig)
        zq, bq, info = small_witnesses(P, rng, 3000)
        infos[info] = infos.get(info, 0) + 1
        items.append((opts, n, P, zq, bq[:400]))
    if items:
        run_plans(binary, items, st, bad)
    return st, bad, dict(cases=len(cases), noplan=noplan, infos=infos)


# ---------------------------------------------------------------- primes

PRIME_TEMPLATES = [
    # (bits, s, odd part required in n-1, part required in n+1 (odd; 2-part free), options)
    (40, 2, 3 ** 2 * 5, 7 ** 2, ["-k", "64"]),
    (50, 3, 3 ** 3 * 7, 5 ** 2 * 11, ["-k", "64", "--force-dyadic"]),
    (62, 4, 3 ** 2 * 5 ** 2, 7 * 11, ["-k", "96", "--force-dyadic"]),
    (64, 5, 3 ** 4, 5 ** 2, ["-k", "64", "-J", "--no-fallback"]),
    (64, 2, 7 ** 2 * 3, 5 ** 3, ["-k", "64", "-S", "--no-fallback"]),
    (70, 2, 3 ** 2 * 53, 5 ** 2, ["-k", "96", "--no-fallback"]),
    (80, 3, 5 ** 2 * 7, 3 ** 3 * 11, ["-k", "128", "-J", "--no-fallback"]),
    (90, 6, 3 ** 3 * 5, 7 ** 2, ["-k", "128", "--force-dyadic", "--no-fallback"]),
    (100, 8, 3 ** 2 * 7 ** 2, 5 ** 2 * 13, ["-k", "128", "--no-fallback"]),
    (110, 12, 3 ** 2 * 5, 7 ** 2 * 11, ["-k", "128", "--force-dyadic", "--no-fallback"]),
    (120, 16, 3 ** 3, 5 ** 2 * 7, ["-k", "128", "--force-dyadic", "--no-fallback"]),
    (125, 17, 3 ** 2 * 5, 7 ** 2, ["-k", "128", "--force-dyadic", "--no-fallback"]),
    (128, 2, 3 ** 2 * 1021, 5 ** 2 * 59, ["-k", "128", "-J", "--no-fallback"]),
    (128, 4, 3 ** 5 * 5 ** 3, 7 ** 3, ["-k", "128", "-J", "--no-fallback"]),
    (127, 1, 3 ** 2 * 5 ** 2, 7 ** 2 * 11, ["-k", "128", "-J", "--no-fallback"]),      # n = 3 mod 4: torus 2-anchor
    (96, 1, 5 ** 2 * 7, 3 ** 3 * 2 ** 5, ["-k", "128", "-J", "--no-fallback"]),
    (64, 1, 3 ** 2 * 7, 5 ** 2 * 2 ** 9, ["-k", "64", "-J", "--no-fallback"]),
    (61, 1, 3 ** 3, 5 ** 2 * 7 ** 2, ["-k", "64", "-P", "-J", "--no-fallback"]),
    (140, 3, 3 ** 2 * 5 ** 2, 7 ** 2, ["-k", "128", "-J", "--no-fallback"]),
    (150, 5, 3 ** 3 * 7, 5 ** 2 * 11 ** 2, ["-k", "128", "--force-dyadic", "--no-fallback"]),
    (190, 2, 3 ** 2 * 5 ** 2 * 7, 11 ** 2 * 13, ["-k", "128", "-P", "-J", "--no-fallback"]),
    (192, 10, 3 ** 2 * 7 ** 2, 5 ** 3, ["-k", "128", "--force-dyadic", "--no-fallback"]),
    (256, 3, 3 ** 2 * 5 * 7, 11 * 13, ["-k", "128"]),
    (128, 3, 37 ** 4, 41 ** 4, ["-k", "128", "-J", "--no-fallback"]),                 # levels truncated at 37^3 and 41^3
    (160, 70, 3 ** 2, 5 ** 2, ["-k", "128", "-J", "--no-fallback"]),                  # 2^70 | n-1: level 16 of 70
    (130, 1, 3 ** 2, 2 ** 40 * 7, ["-k", "128", "-J", "--no-fallback"]),              # 2^40 | n+1: torus level 16 of 40
    # plans with scalar rounds, so that a root can be learnt from the first ring round
    (64, 3, 3 * 5 * 7 * 11, 1, ["-k", "128", "-S", "--no-dyadic", "--no-fallback"]),
    (100, 1, 3 * 5 * 7 * 13, 1, ["-k", "128", "-S", "--no-fallback"]),
    (128, 2, 3 * 5 * 11 * 13 * 17, 1, ["-k", "192", "-S", "--no-dyadic", "--no-fallback"]),
    (190, 4, 3 ** 2 * 5 * 7 * 11 * 19, 1, ["-k", "256", "-S", "--no-dyadic", "--no-fallback"]),
]


def template_prime(bits, s, minus, plus, rng):
    """prime n of the given size with 2^s exactly dividing n-1, minus | n-1, plus | n+1"""
    plus_odd = plus
    while plus_odd % 2 == 0:
        plus_odd //= 2
    two_plus = plus // plus_odd
    if s >= 2:
        mods, res = [2 ** (s + 1), minus, plus_odd], [1 + 2 ** s, 1, plus_odd - 1]
    elif two_plus == 1:
        mods, res = [4, minus, plus_odd], [3, 1, plus_odd - 1]
    else:
        assert s == 1 and two_plus >= 4
        mods, res = [2 * two_plus, minus, plus_odd], [two_plus - 1, 1, plus_odd - 1]
    crt = CRT(mods)
    r0 = crt(res)
    lo, hi = 1 << (bits - 1), 1 << bits
    while True:
        n = r0 + crt.N * rng.randrange(lo // crt.N, hi // crt.N)
        if lo <= n < hi and is_prime(n):
            return n


def prime_job(task):
    tmpl, count, nz, seed, binary = task
    bits, s, minus, plus, opts = tmpl
    rng = random.Random(seed)
    st, bad = new_stats(), []
    cases = []
    for _ in range(count):
        n = template_prime(bits, s, minus, plus, rng)
        cases.append((opts, n))
    plans = probe(binary, cases)
    # anchors of partial order first
    order = sorted(range(len(cases)), key=lambda i: 0 if plans[i] is None else
                   -("~" in plans[i].rec["sa"]) - 2 * ("~" in plans[i].rec["ta"]) - 4 * (plans[i].rec["q"] != "0"))
    items = []
    for i in order[:max(2, count // 3)]:
        P = plans[i]
        if P is None:
            continue
        n = P.n
        zq = [(rng.randrange(n), rng.randrange(n)) for _ in range(nz)] + [(0, 1), (1, 1), (rng.randrange(n), 0), (0, rng.randrange(1, n))]
        bq = [rng.randrange(1, n) for _ in range(nz // 3)]
        items.append((cases[i][0], n, P, zq, bq))
    if items:
        run_plans(binary, items, st, bad)
    # for a prime every unit with norm symbol -1 must be accepted: counted separately
    return st, bad, dict(cases=len(cases), noplan=sum(P is None for P in plans), infos={})


# ---------------------------------------------------------------- large composites

def family_moduli(mode, rng):
    """(name, primes) with many liars for the fixed scalar chain"""
    out = []
    specs = [
        # (family, bits of the smallest prime, s = v2(p-1), required odd divisor of p-1)
        ("p(2p-1)", 30, 2, 3 ** 2 * 5), ("p(2p-1)", 31, 3, 3 * 7), ("p(2p-1)", 34, 2, 3 ** 2 * 7), ("p(2p-1)", 36, 4, 3 ** 3 * 5),
        ("p(2p-1)", 40, 3, 5 ** 2 * 7), ("p(2p-1)", 44, 6, 3 ** 2 * 53), ("p(2p-1)", 45, 9, 3 * 5), ("p(2p-1)", 45, 16, 3),
        ("p(2p-1)", 45, 17, 3), ("p(2p-1)", 60, 5, 3 ** 2 * 5 * 7), ("p(2p-1)", 63, 2, 3 ** 4 * 5 ** 2),
        ("p(4(p-1)+1)", 38, 3, 3 ** 2 * 5), ("p(6(p-1)+1)", 40, 2, 3 ** 2 * 7), ("p(10(p-1)+1)", 41, 4, 5 * 7),
        ("p(2p-1)", 45, 20, 3), ("p(2p-1)", 45, 3, 17 ** 5), ("p(2p-1)", 33, 2, 5 * 7), ("p(2p-1)", 32, 2, 3 ** 2),
        ("r(2r-1)(4r-3)", 20, 2, 3), ("r(2r-1)(4r-3)", 28, 2, 3 * 5), ("r(2r-1)(4r-3)", 30, 3, 3 ** 2), ("r(2r-1)(4r-3)", 40, 2, 3 * 5),
        ("r(2r-1)(4r-3)", 44, 4, 3 * 7), ("r(2r-1)(4r-3)", 45, 3, 3 ** 2 * 5), ("r(2r-1)(4r-3)", 45, 5, 3), ("r(2r-1)(4r-3)", 44, 8, 5),
    ]
    if mode == "quick":
        specs = specs[::4]
    for fam, bits, s, odd in specs:
        M = 2 ** s * odd
        for _ in range(200000):
            m = rng.randrange((1 << (bits - 1)) // M, (1 << bits) // M)
            if m % 2 == 0:
                continue
            p = 1 + M * m
            if not is_prime(p):
                continue
            if fam == "p(2p-1)":
                primes = [p, 2 * p - 1]
            elif fam.startswith("p("):
                k = int(fam[2:fam.index("(", 2)])
                primes = [p, k * (p - 1) + 1]
            else:
                primes = [p, 2 * p - 1, 4 * p - 3]
            if not all(is_prime(x) for x in primes):
                continue
            n = 1
            for x in primes:
                n *= x
            # n = 5 mod 8: the ring constant is 2, and condition 3+ needs the base 2 as well
            if s == 2 and pow(2, (n - 1) // 2, n) != n - 1:
                continue
            out.append((fam, primes))
            break
    return out


def family_witnesses(P, primes, rng, nq):
    n, c, R, a = P.n, P.c, P.R, P.a
    crt = CRT(primes)
    w = len(primes)
    loc = [Ring(p, c) for p in primes]
    orders = [H_order(n, c, p) for p in primes]
    ells = [2] + sorted(set([X.q for X in P.sa if X.q != 2] + [X.q for X in P.ta if X.q != 2]))
    M = 1
    for l in ells:
        M *= l ** vq(n * n - 1, l)
    X1 = (0, 1)
    one = [(1, 0)] * w

    def anyH():
        return crt.elt([random_H(n, c, p, rng) for p in primes])

    def kernel():
        return R.pow(anyH(), M)

    def sylow(i, l):
        """a random element of the l-Sylow subgroup of H at the prime i"""
        return random_H(n, c, primes[i], rng, orders[i] // l ** vq(orders[i], l))

    zq = []
    for _ in range(nq):
        zq.append(R.pow(X1, 2 * rng.randrange(n) + 1))
    for _ in range(max(2, nq // 4)):
        zq.append(R.pow(X1, 2 * rng.randrange(1, n)))
    base = []
    for _ in range(3 * nq):
        z = R.mul(R.pow(X1, 2 * rng.randrange(n) + 1), kernel())
        base.append(z)
        zq.append(z)
    for l in ells:
        for _ in range(2 * nq):
            z = rng.choice(base)
            i = rng.randrange(w)
            parts = list(one)
            parts[i] = sylow(i, l)
            zq.append(R.mul(z, crt.elt(parts)))
            zq.append(R.mul(z, crt.elt([sylow(k, l) for k in range(w)])))
        # an element of order exactly l at one prime, if there is one
        for _ in range(nq):
            z = rng.choice(base)
            i = rng.randrange(w)
            e = vq(orders[i], l)
            if e == 0:
                continue
            parts = list(one)
            parts[i] = loc[i].pow(sylow(i, l), l ** rng.randrange(e))
            zq.append(R.mul(z, crt.elt(parts)))
    # every combination of labels at an anchor of partial order (or a sample)
    for X in P.sa + P.ta:
        if not X.gap:
            continue
        l = X.q
        for _ in range(12 * nq):
            z = rng.choice(base)
            zq.append(R.mul(z, crt.elt([sylow(k, l) for k in range(w)])))
    # signs: -1 at every proper non-empty subset of the primes (the labels of condition 3 do
    # not change, those of 3+ leave the diagonal), and -z
    for z in base[:2 * nq]:
        for signs in itertools.product((1, -1), repeat=w):
            if len(set(signs)) == 2 or signs[0] == -1:
                zq.append(R.mul(z, crt.elt([(sg % p, 0) for sg, p in zip(signs, primes)])))
    for _ in range(2 * nq):
        zq.append(anyH())
    for _ in range(nq):
        zq.append((rng.randrange(n), rng.randrange(n)))
    i = rng.randrange(w)
    parts = [(rng.randrange(1, p), rng.randrange(p)) for p in primes]
    parts[i] = (0, 0)
    zq.append(crt.elt(parts))
    # scalar round: powers of a, elements with trivial labels, perturbations at one prime, L, random
    bq = [pow(a, rng.randrange(n), n) for _ in range(nq)]
    Ms = 1
    for X in P.sa:
        Ms *= X.q ** vq(n - 1, X.q)
    Lgen = lambda k: pow(rng.randrange(1, primes[k]), (primes[k] - 1) // gcd(n - 1, primes[k] - 1), primes[k])
    for _ in range(3 * nq):
        b = pow(a, rng.randrange(n), n) * pow(crt([Lgen(k) for k in range(w)]), Ms, n) % n
        bq.append(b)
        for X in P.sa:
            i = rng.randrange(w)
            d = gcd(n - 1, primes[i] - 1)
            parts = [1] * w
            parts[i] = pow(Lgen(i), d // X.q ** vq(d, X.q), primes[i])
            bq.append(b * crt(parts) % n)
            if X.gap:
                for _ in range(6):
                    bq.append(b * crt([pow(Lgen(k), gcd(n - 1, primes[k] - 1) // X.q ** vq(gcd(n - 1, primes[k] - 1), X.q), primes[k])
                                       for k in range(w)]) % n)
    for _ in range(nq):
        bq.append(crt([Lgen(k) for k in range(w)]))
        bq.append(rng.randrange(1, n))
    return zq, bq


def large_job(task):
    fam, primes, mode, seed, binary = task
    rng = random.Random(seed)
    st, bad = new_stats(), []
    n = 1
    for p in primes:
        n *= p
    bases = [a for a in range(2, 4096) if jacobi(a, n) == -1 and pow(a, (n - 1) // 2, n) == n - 1]
    cases = [(["--no-fallback", "--force-dyadic", "-k", "128", "-a", a], n) for a in bases]
    plans = probe(binary, cases)
    # one plan per distinct anchor set, anchors of partial order and many anchors first
    best = {}
    for (opts, _), P in zip(cases, plans):
        if P is not None:
            best.setdefault(P.rec["sa"], (opts, P))
    keys = sorted(best, key=lambda k: (-("~" in k), -k.count(".")))
    keep = keys[:3 if mode == "quick" else 6]
    # n = 5 mod 8: only the base 2 can use condition 3+; keep that plan in any case
    keep += [k for k in keys if "+J2" in k and k not in keep][:2]
    items = []
    nq = 6 if mode == "quick" else 14
    extra_cases = []
    for k in keep:
        opts, P = best[k]
        zq, bq = family_witnesses(P, primes, rng, nq)
        items.append((opts, n, P, zq, bq))
        # the same base without --force-dyadic and with the default target: other plans (learning, no 3+)
        extra_cases.append((["--no-fallback", "-k", "64", "-a", P.a], n))
        extra_cases.append((["--no-fallback", "--no-dyadic", "--no-lift", "-k", "128", "-a", P.a], n))
    for (opts, _), P in zip(extra_cases, probe(binary, extra_cases)):
        if P is not None and all(P.head != it[2].head for it in items):
            zq, bq = family_witnesses(P, primes, rng, max(3, nq // 2))
            items.append((opts, n, P, zq, bq))
    if items:
        run_plans(binary, items, st, bad)
    return st, bad, dict(cases=len(cases) + len(extra_cases), noplan=sum(P is None for P in plans), infos={fam + ", %d bits" % n.bit_length(): len(items)},
                         bases=len(bases))


# ---------------------------------------------------------------- driver

def report(name, results, t0):
    st, bad, cases, noplan, infos = new_stats(), [], 0, 0, {}
    for s, b, extra in results:
        add_stats(st, s)
        bad.extend(b)
        cases += extra["cases"]
        noplan += extra["noplan"]
        for k, v in extra["infos"].items():
            infos[k] = infos.get(k, 0) + v
    print("test_ring %s: %.1f s" % (name, time.time() - t0))
    print("  decisions run through a4_decide: %d; random rounds not reached: %d; plans tested: %d" % (cases, noplan, st["plans"]))
    for k in sorted(st["feats"]):
        print("    plans with %-34s %5d" % (k, st["feats"][k]))
    for k in sorted(infos):
        print("    %-40s %5d" % (k, infos[k]))
    print("  ring witnesses: %d, of which %d units with norm symbol -1 (definition accepts %d, rejects %d)" %
          (st["zq"], st["z_contract"], st["z_accept"], st["z_reject"]))
    for k in sorted(st["reasons"]):
        print("    definition: %-36s %8d" % (k, st["reasons"][k]))
    print("  scalar bases: %d (definition accepts %d, rejects %d); scalar rounds with a learnt root: %d plans" %
          (st["bq"], st["b_accept"], st["b_reject"], st["learnt_roots"]))
    print("  plans whose tables differ from the definitions: %d" % st["plan_problems"])
    print("  disagreements: %d" % len(bad))
    for b in bad[:25]:
        print("  MISMATCH", b)
    return len(bad)


def main():
    which = sys.argv[1] if len(sys.argv) > 1 else "all"
    mode = sys.argv[2] if len(sys.argv) > 2 else "quick"
    jobs = int(sys.argv[3]) if len(sys.argv) > 3 else 4
    binary = HOOK_SAN if mode.startswith("san") else HOOK
    size = "quick" if mode == "san" else "full" if mode == "sanfull" else mode
    nbad = 0
    with ProcessPoolExecutor(max_workers=jobs) as ex:
        if which in ("small", "all"):
            t0 = time.time()
            hi, amax = (2500, 60) if size == "quick" else (int(os.environ.get("NMAX", "120000")), int(os.environ.get("AMAX", "400")))
            cands = small_candidates(9, hi, amax)
            m = max(1, len(cands) // 40)
            chunks = [cands[i::m] for i in range(m)]
            print("small: %d (n, a) with (a/n) = -1 and a^((n-1)/2) = -1, n < %d, a <= %d" % (len(cands), hi, amax))
            res = list(ex.map(small_job, [(ch, size, 9000 + i, binary) for i, ch in enumerate(chunks)], chunksize=1))
            nbad += report("small composites", res, t0)
        if which in ("hunt", "all"):
            t0 = time.time()
            hi, amax = (20000, 60) if size == "quick" else (int(os.environ.get("HMAX", "3000000")), 300)
            cands = hunt_candidates(9, hi, amax)
            m = max(1, len(cands) // 10)
            print("hunt: %d (n, a) below %d that can carry a torus anchor of partial order" % (len(cands), hi))
            res = list(ex.map(hunt_job, [(cands[i::m], size, 300 + i, binary) for i in range(m)], chunksize=1)) if cands else []
            nbad += report("composites with a torus anchor of partial order (fixed element varied with -t)", res, t0)
        if which in ("primes", "all"):
            t0 = time.time()
            count, nz = (4, 40) if size == "quick" else (12, 150)
            res = list(ex.map(prime_job, [(t, count, nz, 500 + i, binary) for i, t in enumerate(PRIME_TEMPLATES)], chunksize=1))
            nbad += report("primes", res, t0)
        if which in ("large", "all"):
            t0 = time.time()
            mods = family_moduli(size, random.Random(4242))
            res = list(ex.map(large_job, [(fam, primes, size, 700 + i, binary) for i, (fam, primes) in enumerate(mods)], chunksize=1))
            nbad += report("large composites", res, t0)
    return 1 if nbad else 0


if __name__ == "__main__":
    sys.exit(main())
