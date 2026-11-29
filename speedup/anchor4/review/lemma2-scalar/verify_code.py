#!/usr/bin/env python3
"""Reviewer's check of the scalar-round code path of a4.c against the predicate of
PROOF.md Lemma 2, through ./harness (unmodified a4.c, coins and call sites redirected).

  suite A1  real state, primes: every b in [1,n-1] must be accepted
  suite A2  real state, composites that survive the fixed chain: accepted set must equal
            {b : b^((n-1)/q^kap) in <h_q> for all anchors in use}, and its size must be
            dm^(1-omega)|L|
  suite B1  synthetic state (real anchor_build / scalar_round on reviewer-chosen
            anchors), all small composites, exhaustive in b
  suite B2  synthetic state, composites with anchors at primes > 48 (baby-step
            giant-step path), exhaustive in b
  suite B3  synthetic state, larger and multi-limb composites, structured coins

Usage: verify_code.py A1 NMAX [k mode bound] | A2 NMAX mode [k] | B1 NMAX | B2 | B3 [seed]
"""
import sys
import random
import subprocess
import itertools
import os
from math import gcd

sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__))
HARNESS = os.environ.get("HARNESS", os.path.join(HERE, "harness"))
MASK = (1 << 64) - 1
K = 0x9E3779B97F4A7C15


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


def is_prime_small(n):
    if n < 2:
        return False
    if n % 2 == 0:
        return n == 2
    d = 3
    while d * d <= n:
        if n % d == 0:
            return False
        d += 2
    return True


def is_probable_prime(n, rounds=24, rng=random.Random(12345)):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for _ in range(rounds):
        a = rng.randrange(2, n - 1)
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def run_harness(requests):
    """requests: list of strings.  Returns the list of parsed results (same order)."""
    p = subprocess.run([HARNESS, "selftest"], input="\n".join(requests) + "\n",
                       capture_output=True, text=True)
    if p.returncode != 0:
        raise RuntimeError(f"harness failed rc={p.returncode}: {p.stderr[:500]}")
    res = []
    cur = None
    for line in p.stdout.splitlines():
        tag, _, rest = line.partition(" ")
        if tag == "R":
            parts = rest.split()
            cur = {"n": int(parts[0]), "anchors": [], "raw": rest}
            for kv in parts[1:]:
                if "=" in kv:
                    k, v = kv.split("=", 1)
                    cur[k] = v
            # 'why' may contain spaces
            if " why=" in rest:
                cur["why"] = rest.split(" why=", 1)[1].split(" a=")[0]
            res.append(cur)
        elif tag == "H":
            q, v, kap, T, h = rest.split()
            cur["anchors"].append((int(q), int(v), int(kap), int(T), int(h)))
        elif tag == "X":
            for kv in rest.split():
                k, v = kv.split("=")
                cur[k] = int(v)
        elif tag == "L":
            cur["L"] = None if rest.strip() == "-" else [int(x) for x in rest.split()]
        elif tag == "M":
            cur["M"] = rest.strip()
        else:
            raise RuntimeError("unexpected harness output: " + line[:200])
    if len(res) != len(requests):
        raise RuntimeError(f"{len(requests)} requests but {len(res)} results")
    return res


class Checker:
    def __init__(self):
        self.bad = []
        self.cases = 0
        self.rounds = 0

    def fail(self, msg):
        self.bad.append(msg)
        print("MISMATCH:", msg, flush=True)

    def anchor_sets(self, n, anchors, strict=True):
        """validate the dumped anchors and return the list of (q, kap, set(<h>))."""
        out = []
        for (q, v, kap, T, h) in anchors:
            if strict:
                if v != vq(n - 1, q):
                    self.fail(f"n={n} q={q}: v={v} but v_q(n-1)={vq(n-1,q)}")
                if not (1 <= kap <= v):
                    self.fail(f"n={n} q={q}: kap={kap} outside 1..{v}")
            Q = q ** kap
            if pow(h, Q, n) != 1 or gcd(pow(h, Q // q, n) - 1, n) != 1:
                self.fail(f"n={n} q={q} kap={kap}: h={h} is not of exact local order q^kap")
            S = set()
            x = 1
            for _ in range(Q):
                S.add(x)
                x = x * h % n
            out.append((q, kap, S))
        return out

    def expected_exhaustive(self, n, sets):
        acc = []
        tabs = []
        for (q, kap, S) in sets:
            tabs.append(((n - 1) // q ** kap, S))
        for b in range(1, n):
            ok = True
            for e, S in tabs:
                if pow(b, e, n) not in S:
                    ok = False
                    break
            if ok:
                acc.append(b)
        return acc

    def compare_exhaustive(self, r, sets, label):
        n = r["n"]
        acc = self.expected_exhaustive(n, sets)
        self.cases += 1
        self.rounds += n - 1
        s = sum(acc) & MASK
        x = 0
        for b in acc:
            x ^= (b * K) & MASK
        if r["total"] != n - 1:
            self.fail(f"{label}: harness tested {r['total']} coins, expected {n-1}")
        if (r["count"], r["sum"], r["xor"]) != (len(acc), s, x):
            extra = ""
            if r.get("L") is not None:
                got = set(r["L"])
                exp = set(acc)
                extra = (f" accepted-but-should-not={sorted(got - exp)[:10]}"
                         f" rejected-but-should-accept={sorted(exp - got)[:10]}")
            self.fail(f"{label}: code accepts {r['count']} coins, predicate accepts {len(acc)}" + extra)
        elif r.get("L") is not None and r["L"] != acc:
            self.fail(f"{label}: accepted lists differ")
        return acc

    def compare_listed(self, r, sets, bs, label):
        n = r["n"]
        bits = []
        for b in bs:
            ok = all(pow(b, (n - 1) // q ** kap, n) in S for (q, kap, S) in sets)
            bits.append("1" if ok else "0")
        exp = "".join(bits)
        self.cases += 1
        self.rounds += len(bs)
        if r.get("M") != exp:
            diff = [i for i in range(len(bs)) if r["M"][i] != exp[i]] if r.get("M") and len(r["M"]) == len(exp) else "length"
            self.fail(f"{label}: verdicts differ at coins {diff if diff == 'length' else [bs[i] for i in diff[:5]]}")
        return exp


def lemma2_numbers(n):
    fac = factor(n)
    omega = len(fac)
    Omega = sum(fac.values())
    L = 1
    for p in fac:
        L *= gcd(n - 1, p - 1)
    return fac, omega, Omega, L


# ------------------------------------------------------------------ suite A1
def suite_A1(nmax, k, mode, bound):
    ck = Checker()
    primes = [p for p in range(3, nmax + 1, 2) if is_prime_small(p)]
    reqs = [f"A {p} {k} {mode} {bound} 0" for p in primes]
    res = run_harness(reqs)
    nohook = {}
    hooked = 0
    bsgs = 0
    multi = 0
    for p, r in zip(primes, res):
        if r["hook"] != "1":
            nohook[r.get("why", "?")] = nohook.get(r.get("why", "?"), 0) + 1
            if r.get("verdict") == "composite":
                ck.fail(f"prime {p} rejected: {r['raw']}")
            continue
        hooked += 1
        ck.cases += 1
        ck.rounds += p - 1
        ck.anchor_sets(p, r["anchors"])
        if any(a[0] > 48 for a in r["anchors"]):
            bsgs += 1
        if any(a[2] > 1 for a in r["anchors"]):
            multi += 1
        if r["count"] != p - 1 or r["total"] != p - 1:
            ck.fail(f"prime {p} k={k} mode={mode} bound={bound}: scalar round accepts "
                    f"{r['count']} of {r['total']} coins; anchors={r['anchors']}")
    print(f"A1 nmax={nmax} k={k} mode={mode} bound={bound}: primes={len(primes)} "
          f"reached-rounds={hooked} (with q>48 anchor: {bsgs}, with kap>1: {multi}) "
          f"not-reached={nohook} scalar rounds run={ck.rounds} mismatches={len(ck.bad)}")
    return ck


# ------------------------------------------------------------------ suite A2
def suite_A2(nmax, mode, k):
    ck = Checker()
    # scan: which composites reach the rounds?  (one coin each, cheap)
    comps = []
    sieve = bytearray([1]) * (nmax + 1)
    for i in range(2, int(nmax ** 0.5) + 1):
        if sieve[i]:
            sieve[i * i::i] = bytearray(len(sieve[i * i::i]))
    for n in range(9, nmax + 1, 2):
        if not sieve[n]:
            comps.append(n)
    survivors = []
    why = {}
    CH = 200000
    for i in range(0, len(comps), CH):
        chunk = comps[i:i + CH]
        res = run_harness([f"A {n} {k} {mode} 0 1 1" for n in chunk])
        for n, r in zip(chunk, res):
            if r["hook"] == "1":
                survivors.append(n)
            else:
                w = r.get("why", "?")
                why[w] = why.get(w, 0) + 1
    print(f"A2 nmax={nmax} mode={mode} k={k}: composites scanned={len(comps)} "
          f"reach the random rounds={len(survivors)}; other outcomes={why}", flush=True)
    if not survivors:
        return ck
    res = run_harness([f"A {n} {k} {mode} 0 0" for n in survivors])
    shapes = {}
    for n, r in zip(survivors, res):
        sets = ck.anchor_sets(n, r["anchors"])
        acc = ck.compare_exhaustive(r, sets, f"A2 n={n} anchors={[(a[0], a[2]) for a in r['anchors']]}")
        fac, omega, Omega, L = lemma2_numbers(n)
        d = 1
        for (q, kap, S) in sets:
            d *= q ** kap
        if d != int(r["dm"]):
            ck.fail(f"A2 n={n}: dm={r['dm']} but product of tested orders={d}")
        if len(acc) * d ** (omega - 1) != L:
            ck.fail(f"A2 n={n}: Lemma 2 equality fails on the program's anchors: "
                    f"accepted={len(acc)} d={d} omega={omega} |L|={L}")
        if len(acc) * d ** (Omega - 1) > n - 1:
            ck.fail(f"A2 n={n}: Lemma 2 bound fails: accepted={len(acc)} d={d} Omega={Omega}")
        shapes[(omega, Omega)] = shapes.get((omega, Omega), 0) + 1
    print(f"A2 nmax={nmax} mode={mode}: exhaustive on {len(survivors)} composites, "
          f"shapes={dict(sorted(shapes.items()))}, scalar rounds run={ck.rounds}, "
          f"mismatches={len(ck.bad)}")
    print("   survivors:", survivors[:60], "..." if len(survivors) > 60 else "")
    return ck


# ------------------------------------------------------------------ anchors by brute force
def all_anchors(n, q, v):
    Q = q ** v
    return [g for g in range(1, n) if pow(g, Q, n) == 1 and gcd(pow(g, Q // q, n) - 1, n) == 1]


def anchored_primes(n, fac):
    out = {}
    for q in sorted(factor(n - 1)):
        v = vq(n - 1, q)
        if all(vq(p - 1, q) >= v for p in fac):
            out[q] = v
    return out


def suite_B1(nmax, seed=1):
    rng = random.Random(seed)
    ck = Checker()
    reqs = []
    meta = []
    for n in range(9, nmax + 1, 2):
        fac = factor(n)
        if len(fac) == 1 and sum(fac.values()) == 1:
            continue
        r = int(n ** 0.5)
        if r * r == n:
            continue
        anch = anchored_primes(n, fac)
        if not anch:
            continue
        lists = {q: all_anchors(n, q, v) for q, v in anch.items()}
        # single prime: every level, representatives of every distinct <h> and extremes
        for q, v in anch.items():
            for kap in range(1, v + 1):
                seen = {}
                for g in lists[q]:
                    h = pow(g, q ** (v - kap), n)
                    key = frozenset(pow(h, j, n) for j in range(q ** kap))
                    seen.setdefault(key, []).append(g)
                for key, gs in seen.items():
                    pick = {gs[0], gs[-1], rng.choice(gs)}
                    for g in pick:
                        uses = rng.choice([1, 2, 13, 52])
                        reqs.append(f"B {n} {uses} 1 {q} {v} {kap} {g} 0")
                        meta.append((n, [(q, v, kap, g)]))
        # several primes at once
        qs = sorted(anch)
        if len(qs) >= 2:
            for _ in range(6):
                size = rng.randint(2, len(qs))
                sub = sorted(rng.sample(qs, size))
                rng.shuffle(sub) if rng.random() < 0.3 else None
                spec = []
                for q in sub:
                    v = anch[q]
                    spec.append((q, v, rng.randint(1, v), rng.choice(lists[q])))
                uses = rng.choice([1, 13, 52])
                reqs.append(f"B {n} {uses} {len(spec)} " + " ".join(f"{q} {v} {kap} {g}" for q, v, kap, g in spec) + " 0")
                meta.append((n, spec))
    print(f"B1 nmax={nmax}: {len(reqs)} requests", flush=True)
    res = run_harness(reqs)
    for (n, spec), r in zip(meta, res):
        # the anchors dumped by the code must be h = g^(q^(v-kap))
        for (q, v, kap, g), (q2, v2, kap2, T, h) in zip(spec, r["anchors"]):
            if (q, v, kap) != (q2, v2, kap2) or h != pow(g, q ** (v - kap), n):
                ck.fail(f"B1 n={n}: anchor table h mismatch for {(q, v, kap, g)}: {(q2, v2, kap2, h)}")
        sets = ck.anchor_sets(n, r["anchors"])
        acc = ck.compare_exhaustive(r, sets, f"B1 n={n} spec={spec}")
        fac, omega, Omega, L = lemma2_numbers(n)
        d = 1
        for (q, v, kap, g) in spec:
            d *= q ** kap
        if len(acc) * d ** (omega - 1) != L or len(acc) * d ** (Omega - 1) > n - 1:
            ck.fail(f"B1 n={n} spec={spec}: Lemma 2 numbers fail: accepted={len(acc)} d={d} |L|={L}")
    print(f"B1 nmax={nmax}: cases={ck.cases} scalar rounds run={ck.rounds} mismatches={len(ck.bad)}")
    return ck


def primes_cong1(mod, count, start=3, limit=10 ** 7):
    out = []
    p = mod + 1
    while len(out) < count and p < limit:
        if p >= start and is_prime_small(p):
            out.append(p)
        p += mod
    return out


def suite_B2(seed=2, nlimit=260000):
    """composites whose anchored primes include q > 48 (BSGS path); exhaustive in b."""
    rng = random.Random(seed)
    ck = Checker()
    reqs = []
    meta = []
    for q in [53, 59, 61, 67, 71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131,
              151, 191, 211, 251, 257, 307, 401, 509, 521, 601, 701, 809, 907, 1009, 1031]:
        ps = primes_cong1(2 * q, 8)
        cands = []
        for size in (2, 3):
            for combo in itertools.combinations_with_replacement(ps[:6], size):
                n = 1
                for p in combo:
                    n *= p
                if n > nlimit or len(set(combo)) == 1 and size % 2 == 0:
                    continue
                r = int(n ** 0.5)
                if r * r == n:
                    continue
                fac = factor(n)
                anch = anchored_primes(n, fac)
                if q in anch:
                    cands.append((n, fac, anch))
        cands.sort()
        for (n, fac, anch) in cands[:3]:
            v = anch[q]
            gs = all_anchors(n, q, v)
            # distinct subgroups at the top level
            seen = {}
            for g in gs:
                key = frozenset(pow(g, j, n) for j in range(q ** v)) if q ** v <= 3000 else g
                seen.setdefault(key, []).append(g)
            keys = list(seen)
            rng.shuffle(keys)
            for key in keys[:4]:
                g = rng.choice(seen[key])
                for uses in (1, 5, 52):
                    for kap in range(1, v + 1):
                        reqs.append(f"B {n} {uses} 1 {q} {v} {kap} {g} 0")
                        meta.append((n, [(q, v, kap, g)]))
                # together with every other anchored prime
                spec = [(q, v, rng.randint(1, v), g)]
                for q2, v2 in anch.items():
                    if q2 != q:
                        spec.append((q2, v2, rng.randint(1, v2), rng.choice(all_anchors(n, q2, v2))))
                if len(spec) > 1:
                    rng.shuffle(spec)
                    uses = rng.choice([1, 20, 52])
                    reqs.append(f"B {n} {uses} {len(spec)} " + " ".join(f"{a} {b} {c} {d}" for a, b, c, d in spec) + " 0")
                    meta.append((n, spec))
    print(f"B2: {len(reqs)} requests", flush=True)
    res = run_harness(reqs)
    Ts = set()
    for (n, spec), r in zip(meta, res):
        for (q, v, kap, g), (q2, v2, kap2, T, h) in zip(spec, r["anchors"]):
            if (q, v, kap) != (q2, v2, kap2) or h != pow(g, q ** (v - kap), n):
                ck.fail(f"B2 n={n}: anchor table h mismatch for {(q, v, kap, g)}")
            if q > 48:
                Ts.add((q, T))
        sets = ck.anchor_sets(n, r["anchors"])
        acc = ck.compare_exhaustive(r, sets, f"B2 n={n} spec={spec}")
        fac, omega, Omega, L = lemma2_numbers(n)
        d = 1
        for (q, v, kap, g) in spec:
            d *= q ** kap
        if len(acc) * d ** (omega - 1) != L or len(acc) * d ** (Omega - 1) > n - 1:
            ck.fail(f"B2 n={n} spec={spec}: Lemma 2 numbers fail: accepted={len(acc)} d={d} |L|={L}")
    print(f"B2: cases={ck.cases} scalar rounds run={ck.rounds} distinct (q,T)={len(Ts)} mismatches={len(ck.bad)}")
    return ck


# ------------------------------------------------------------------ suite B3
def crt(residues, moduli):
    x, M = 0, 1
    for r, m in zip(residues, moduli):
        inv = pow(M, -1, m)
        x = x + M * ((r - x) * inv % m)
        M *= m
    return x % M


def find_prime_1mod(M, bits, rng):
    """random prime p = 1 + M*t of about `bits` bits"""
    step = M if M % 2 == 0 else 2 * M       # p must be odd
    while True:
        t = rng.getrandbits(max(2, bits - step.bit_length())) + 1   # any parity
        p = 1 + step * t
        if is_probable_prime(p):
            return p


def element_of_order(p, pe, q, v, rng):
    """element of exact order q^v modulo pe (p-part trivial)"""
    phi = pe // p * (p - 1)
    while True:
        x = rng.randrange(2, pe)
        if x % p == 0:
            continue
        y = pow(x, phi // q ** vq(phi, q), pe)       # in the q-Sylow subgroup
        # reduce to order exactly q^v
        o = 0
        z = y
        while z != 1:
            z = pow(z, q, pe)
            o += 1
        if o >= v:
            return pow(y, q ** (o - v), pe)


def suite_B3(seed=3, ncases=60):
    rng = random.Random(seed)
    ck = Checker()
    reqs = []
    meta = []
    plans = [
        # (list of (q, target kap), number of prime factors, bits per prime, repeated?)
        ([(2, 3), (3, 2)], 2, 20, False),
        ([(53, 2)], 2, 16, False),
        ([(53, 2), (2, 1)], 2, 30, False),
        ([(59, 3)], 2, 24, False),
        ([(2, 16)], 2, 24, False),
        ([(2, 16), (3, 12)], 2, 48, False),
        ([(3, 12), (5, 8), (7, 7)], 2, 80, False),
        ([(2, 5), (61, 1), (1009, 1), (65537, 1)], 2, 70, False),
        ([(1048573, 1)], 2, 40, False),
        ([(2, 2), (1021, 2)], 3, 40, False),
        ([(2, 4), (3, 3), (5, 2), (7, 1), (11, 1), (13, 1), (17, 1), (19, 1), (23, 1), (29, 1), (31, 1),
          (37, 1), (41, 1), (43, 1), (47, 1), (53, 1), (59, 1), (61, 1), (67, 1)], 2, 140, False),
        ([(2, 3), (101, 3)], 2, 100, True),
        ([(2, 1), (3, 1), (999983, 1)], 4, 36, False),
        ([(2, 6), (257, 2)], 2, 200, False),
        ([(2, 1), (524287, 1), (8191, 1), (127, 2)], 3, 90, False),
        # the maximum number of anchors (48): component tree of depth 6
        ([(p, 1) for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79,
                           83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167,
                           173, 179, 181, 191, 193, 197, 199, 211, 223)], 2, 340, False),
    ]
    only = os.environ.get("B3_ONLY")
    if only is not None:
        plans = [plans[int(only)]]
    for it in range(ncases):
        qk, nf, bits, rep = plans[it % len(plans)]
        # full levels v: for some primes v > kap (tested level below the full power)
        spec_q = []
        M = 1
        for (q, kap) in qk:
            extra = rng.choice([0, 0, 1, 2]) if q ** (kap + 2) < 2 ** 40 else 0
            v = kap + extra
            spec_q.append((q, v, kap))
            M *= q ** v
        # primes p = 1 mod M; n-1 must have v_q exactly v: retry until so
        for attempt in range(200):
            ps = [find_prime_1mod(M, max(bits, M.bit_length() + 8), rng) for _ in range(nf)]
            if len(set(ps)) < nf:
                continue
            es = [1] * nf
            if rep:
                es[0] = 2
            n = 1
            for p, e in zip(ps, es):
                n *= p ** e
            if all(vq(n - 1, q) == v for (q, v, kap) in spec_q):
                break
        else:
            print(f"B3: no modulus found for plan {qk} nf={nf}", flush=True)
            continue
        pes = [p ** e for p, e in zip(ps, es)]
        # anchors: independent local elements of exact order q^v, glued by CRT
        spec = []
        for (q, v, kap) in spec_q:
            g = crt([element_of_order(p, pe, q, v, rng) for p, pe in zip(ps, pes)], pes)
            assert pow(g, q ** v, n) == 1 and gcd(pow(g, q ** (v - 1), n) - 1, n) == 1
            spec.append((q, v, kap, g))
        d = 1
        for (q, v, kap, g) in spec:
            d *= q ** kap
        # coins
        def rand_L():
            comps = []
            for p, pe in zip(ps, pes):
                phi = pe // p * (p - 1)
                x = rng.randrange(1, pe)
                while x % p == 0:
                    x = rng.randrange(1, pe)
                comps.append(pow(x, phi // gcd(n - 1, p - 1), pe))
            return crt(comps, pes)
        bs = []
        for _ in range(40):
            # accepted by construction: x^d * prod g^j
            b = pow(rand_L(), d, n)
            for (q, v, kap, g) in spec:
                b = b * pow(g, rng.randrange(q ** v), n) % n
            bs.append(b)
            # near misses: multiply by an element that is g^j at one prime and 1 elsewhere
            (q, v, kap, g) = rng.choice(spec)
            lvl = rng.randrange(0, v)
            j = q ** lvl * rng.randrange(1, q)
            i = rng.randrange(nf)
            c = crt([pow(g, j, pe) if t == i else 1 for t, pe in enumerate(pes)], pes)
            bs.append(b * c % n)
            # same in the other direction with a small exponent
            c2 = crt([pow(g, rng.randrange(1, q ** v), pe) if t != i else 1 for t, pe in enumerate(pes)], pes)
            bs.append(b * c2 % n)
        for _ in range(10):
            bs.append(rand_L())
            bs.append(rng.randrange(1, n))
        bs += [1, n - 1]
        # non-units and elements of L that are not q-th-power consistent
        bs.append(ps[0])
        bs.append((n // ps[0]) % n)
        bs = [b for b in bs if 0 < b < n]
        uses = rng.choice([1, 2, 5, 13, 52])
        order = list(spec)
        if rng.random() < 0.5:
            rng.shuffle(order)
        reqs.append(f"B {n} {uses} {len(order)} " + " ".join(f"{a} {b} {c} {g}" for a, b, c, g in order)
                    + f" {len(bs)} " + " ".join(map(str, bs)))
        meta.append((n, order, bs, ps, es))
    print(f"B3: {len(reqs)} requests", flush=True)
    res = run_harness(reqs)
    acc_total = rej_total = 0
    sizes = set()
    for (n, spec, bs, ps, es), r in zip(meta, res):
        for (q, v, kap, g), (q2, v2, kap2, T, h) in zip(spec, r["anchors"]):
            if (q, v, kap) != (q2, v2, kap2) or h != pow(g, q ** (v - kap), n):
                ck.fail(f"B3 n={n}: anchor table h mismatch for {(q, v, kap)}")
        sets = ck.anchor_sets(n, r["anchors"])
        exp = ck.compare_listed(r, sets, bs, f"B3 n={n} ({n.bit_length()} bits) spec={[(a, b, c) for a, b, c, g in spec]}")
        acc_total += exp.count("1")
        rej_total += exp.count("0")
        sizes.add((n.bit_length() + 63) // 64)
    print(f"B3: cases={ck.cases} coins={ck.rounds} (predicate accepts {acc_total}, rejects {rej_total}) "
          f"limb sizes={sorted(sizes)} mismatches={len(ck.bad)}")
    return ck


# ------------------------------------------------------------------ suite A3
def jacobi(a, n):
    a %= n
    r = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                r = -r
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            r = -r
        a %= n
    return r if n == 1 else 0


SMALLP = [p for p in range(2, 4096) if is_prime_small(p)]


def passes_fixed_scalar_chain(n, bound):
    """reviewer's model of the fixed scalar chain (PROOF.md step 3); returns
    (a, {q: (v, g_q)}) when n would reach the plan, else None."""
    a = next((p for p in SMALLP if jacobi(p, n) == -1), None)
    if a is None:
        return None
    if pow(a, (n - 1) // 2, n) != n - 1:
        return None
    anchors = {2: (vq(n - 1, 2), pow(a, (n - 1) // 2 ** vq(n - 1, 2), n))}
    hits = 1
    p = 3
    while p <= bound and hits < 48:
        if is_prime_small(p) and (n - 1) % p == 0:
            hits += 1
            v = vq(n - 1, p)
            g = pow(a, (n - 1) // p ** v, n)
            x = pow(g, p ** (v - 1), n)
            if x != 1:
                if gcd(x - 1, n) != 1:
                    return None
                anchors[p] = (v, g)
        p += 2
    return a, anchors


def suite_A3(seed=4, want=40, k=128):
    """real state on multi-limb composites that survive the fixed scalar chain
    (two primes p1, p2 = 1 + t (p1 - 1)); structured coins."""
    rng = random.Random(seed)
    ck = Checker()
    found = []
    tries = 0
    smooth_parts = [2 ** 3 * 3 ** 2 * 5, 2 ** 5 * 7 * 53, 2 * 3 ** 5 * 59 ** 2, 2 ** 18, 2 ** 2 * 3 * 1009,
                    2 * 3 * 5 * 7 * 11 * 13, 2 ** 4 * 101 ** 2, 2 * 3 ** 14, 2 ** 2 * 61 * 67 * 71]
    while len(found) < want and tries < 400000:
        tries += 1
        M = rng.choice(smooth_parts)
        bits = rng.choice([40, 56, 70, 100])
        p1 = find_prime_1mod(M, max(bits, M.bit_length() + 6), rng)
        t = rng.choice([2, 2, 3, 4, 5, 6, 8, 10, 12])
        p2 = 1 + t * (p1 - 1)
        if not is_probable_prime(p2):
            continue
        n = p1 * p2
        bound = max(2048, min(1048576, n.bit_length() ** 2 // 48))
        res = passes_fixed_scalar_chain(n, bound)
        if res is None:
            continue
        found.append((n, p1, p2, res))
    print(f"A3: {len(found)} composite survivors of the fixed scalar chain found in {tries} tries "
          f"({min(f[0].bit_length() for f in found)}..{max(f[0].bit_length() for f in found)} bits)", flush=True)
    # pass 1: anchors as built by a4_decide
    res1 = run_harness([f"A {n} {k} 1 0 1 1" for (n, p1, p2, res) in found])
    reqs = []
    meta = []
    nohook = 0
    for (n, p1, p2, (a, anchors)), r in zip(found, res1):
        if r["hook"] != "1":
            nohook += 1
            if r.get("why", "").startswith("miller-rabin") or r.get("fallback") == "1":
                continue
            ck.fail(f"A3 n={n}: reviewer's model says the fixed chain passes, program says {r['raw'][:200]}")
            continue
        if int(r["a"]) != a:
            ck.fail(f"A3 n={n}: base a={r['a']} differs from the least Jacobi-negative prime {a}")
        sets = ck.anchor_sets(n, r["anchors"])
        spec = []
        for (q, v, kap, T, h) in r["anchors"]:
            if q not in anchors:
                ck.fail(f"A3 n={n}: program uses an anchor at q={q} that the model did not keep")
                continue
            v2, g = anchors[q]
            if v2 != v or pow(g, q ** (v - kap), n) != h:
                ck.fail(f"A3 n={n} q={q}: table h differs from a^((n-1)/q^kap)")
            spec.append((q, v, kap, g))
        d = 1
        for (q, v, kap, g) in spec:
            d *= q ** kap
        if d != int(r["dm"]):
            ck.fail(f"A3 n={n}: dm={r['dm']} but product of tested orders is {d}")
        ps = [p1, p2]

        def rand_L():
            comps = []
            for p in ps:
                x = rng.randrange(1, p)
                comps.append(pow(x, (p - 1) // gcd(n - 1, p - 1), p))
            return crt(comps, ps)
        bs = []
        for _ in range(30):
            b = pow(rand_L(), d, n)
            for (q, v, kap, g) in spec:
                b = b * pow(g, rng.randrange(q ** v), n) % n
            bs.append(b)
            (q, v, kap, g) = rng.choice(spec)
            j = q ** rng.randrange(0, v) * rng.randrange(1, q)
            i = rng.randrange(2)
            c = crt([pow(g, j, p) if t == i else 1 for t, p in enumerate(ps)], ps)
            bs.append(b * c % n)
        for _ in range(10):
            bs.append(rand_L())
            bs.append(rng.randrange(1, n))
        bs += [1, n - 1, p1, p2]
        reqs.append(f"A {n} {k} 1 0 {len(bs)} " + " ".join(map(str, bs)))
        meta.append((n, sets, bs, spec))
    res2 = run_harness(reqs) if reqs else []
    acc = rej = 0
    limbs = set()
    for (n, sets, bs, spec), r in zip(meta, res2):
        exp = ck.compare_listed(r, sets, bs, f"A3 n={n} ({n.bit_length()} bits) anchors={[(q, kap) for q, v, kap, g in spec]}")
        acc += exp.count("1")
        rej += exp.count("0")
        limbs.add((n.bit_length() + 63) // 64)
    print(f"A3: survivors={len(found)} reached the rounds={len(meta)} (Miller-Rabin fallback: {nohook}) "
          f"coins={ck.rounds} predicate accepts {acc} rejects {rej} limb sizes={sorted(limbs)} mismatches={len(ck.bad)}")
    return ck


def main():
    a = sys.argv[1:]
    if not a:
        print(__doc__)
        sys.exit(2)
    if a[0] == "A1":
        nmax = int(a[1])
        k = int(a[2]) if len(a) > 2 else 128
        mode = int(a[3]) if len(a) > 3 else 1
        bound = int(a[4]) if len(a) > 4 else 0
        ck = suite_A1(nmax, k, mode, bound)
    elif a[0] == "A2":
        ck = suite_A2(int(a[1]), int(a[2]), int(a[3]) if len(a) > 3 else 40)
    elif a[0] == "A3":
        ck = suite_A3(int(a[1]) if len(a) > 1 else 4, int(a[2]) if len(a) > 2 else 40)
    elif a[0] == "B1":
        ck = suite_B1(int(a[1]))
    elif a[0] == "B2":
        ck = suite_B2()
    elif a[0] == "B3":
        ck = suite_B3(int(a[1]) if len(a) > 1 else 3, int(a[2]) if len(a) > 2 else 60)
    else:
        print(__doc__)
        sys.exit(2)
    sys.exit(1 if ck.bad else 0)


if __name__ == "__main__":
    main()
