#!/usr/bin/env python3
"""
The C ring round of a4.c against conditions 1-5 of PROOF.md step 5 / Lemma 3, element by
element, through the instrumented build a4h (harness.c: a4.c unmodified, the OS random
source interposed).

For one n and one option set:
  * a4h prints the plan (anchors in use, levels, h, dm, dp, D, E, R, r, exponent);
  * this script checks the plan against the text: the anchors are anchors (exact local
    order at every prime power of n, full level included), D follows the kappa* rule,
    E follows the two branches;
  * it builds H independently (cyclic local groups, every element verified by
    z^n = conj z), feeds every element of H (or a sample) and random other elements to
    the C ring_round, and compares the verdict and the rejecting step with the lemma;
  * when all of H was fed: exact Pr[C round accepts] versus F D^(1-omega), D^(1-Omega),
    and, with the scalar round enumerated as well, the whole test versus 2^-exponent.

Usage: check_harness.py FILE [maxn]     FILE: lines "n optset optset ..." (find_reaching.py)
       check_harness.py -n N opts...    one run, verbose
"""
import sys, os, math, random, subprocess, tempfile
from fractions import Fraction

sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__))
A4H = os.path.join(HERE, "a4h")


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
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


def rho(n):
    if n % 2 == 0:
        return 2
    rng = random.Random(n)
    while True:
        c = rng.randrange(1, n)
        f = lambda x: (x * x + c) % n
        x = y = rng.randrange(n)
        d = 1
        while d == 1:
            x = f(x)
            y = f(f(y))
            d = math.gcd(abs(x - y), n)
        if d != n:
            return d


def factor(n):
    out = {}

    def rec(m):
        if m == 1:
            return
        if is_prime(m):
            out[m] = out.get(m, 0) + 1
            return
        for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
            if m % p == 0:
                out[p] = out.get(p, 0) + 1
                rec(m // p)
                return
        d = rho(m)
        rec(d)
        rec(m // d)

    rec(n)
    return sorted(out.items())


def jacobi(a, n):
    a %= n
    t = 1
    while a:
        while a % 2 == 0:
            a //= 2
            if n % 8 in (3, 5):
                t = -t
        a, n = n, a
        if a % 4 == 3 and n % 4 == 3:
            t = -t
        a %= n
    return t if n == 1 else 0


def legendre(a, p):
    a %= p
    return 0 if a == 0 else (1 if pow(a, (p - 1) // 2, p) == 1 else -1)


class Ring:
    def __init__(self, n, c):
        self.n, self.c = n, c % n

    def mul(self, a, b):
        n = self.n
        return ((a[0] * b[0] + self.c * a[1] * b[1]) % n, (a[0] * b[1] + a[1] * b[0]) % n)

    def pow(self, a, e):
        r = (1, 0)
        while e:
            if e & 1:
                r = self.mul(r, a)
            a = self.mul(a, a)
            e >>= 1
        return r

    def conj(self, a):
        return (a[0], (-a[1]) % self.n)

    def norm(self, a):
        return (a[0] * a[0] - self.c * a[1] * a[1]) % self.n


def sqrt_mod_p(a, p):
    a %= p
    if p % 4 == 3:
        return pow(a, (p + 1) // 4, p)
    # Tonelli-Shanks
    q, s = p - 1, 0
    while q % 2 == 0:
        q //= 2
        s += 1
    z = 2
    while legendre(z, p) != -1:
        z += 1
    m, cc, t, r = s, pow(z, q, p), pow(a, q, p), pow(a, (q + 1) // 2, p)
    while t != 1:
        i, t2 = 0, t
        while t2 != 1:
            t2 = t2 * t2 % p
            i += 1
        b = pow(cc, 1 << (m - i - 1), p)
        m, cc, t, r = i, b * b % p, t * b * b % p, r * b % p
    return r


def local_H_generator(p, e, c, n, rng):
    """generator of the cyclic group H_i in R_i = (Z/p^e)[X]/(X^2-c) and its order"""
    m = p ** e
    Rm = Ring(m, c)
    chi = legendre(c, p)
    if chi == -1:
        h = math.gcd(abs(n - p), p * p - 1)
        expo = p ** (2 * (e - 1)) * ((p * p - 1) // h)
        hf = [q for q, _ in factor(h)]
        while True:
            w = (rng.randrange(m), rng.randrange(m))
            if math.gcd(Rm.norm(w), p) != 1:
                continue
            z = Rm.pow(w, expo)
            if all(Rm.pow(z, h // q) != (1, 0) for q in hf):
                return z, h, Rm
    else:
        h = math.gcd(n * n - 1, p - 1)
        s = sqrt_mod_p(c, p)
        # Hensel lift of s^2 = c
        mod = p
        while mod < m:
            mod = min(mod * mod, m)
            s = (s - (s * s - c) * pow(2 * s, -1, mod)) % mod
        assert (s * s - c) % m == 0
        hf = [q for q, _ in factor(h)]
        expo = p ** (e - 1) * ((p - 1) // h)
        while True:
            g = rng.randrange(1, m)
            if g % p == 0:
                continue
            z1 = pow(g, expo, m)
            if all(pow(z1, h // q, m) != 1 for q in hf):
                break
        z2 = pow(z1, n, m)
        inv2 = pow(2, -1, m)
        z = ((z1 + z2) * inv2 % m, (z1 - z2) * inv2 * pow(s, -1, m) % m)
        return z, h, Rm


def build_H(n, c, fac, rng, cap):
    """all of H (list) if |H| <= cap, else a uniform sample of `cap` elements; returns (H, |H|, complete)"""
    gens = []
    size = 1
    for p, e in fac:
        z, h, Rm = local_H_generator(p, e, c, n, rng)
        gens.append((z, h, Rm, p ** e))
        size *= h
    basis = [(n // m) * pow(n // m, -1, m) % n for _, _, _, m in gens]
    R = Ring(n, c)

    def glob(parts):
        return (sum(z[0] * b for z, b in zip(parts, basis)) % n, sum(z[1] * b for z, b in zip(parts, basis)) % n)

    if size <= cap:
        lists = []
        for z, h, Rm, m in gens:
            cur = (1, 0)
            li = []
            for _ in range(h):
                li.append(cur)
                cur = Rm.mul(cur, z)
            assert cur == (1, 0)
            lists.append(li)
        import itertools
        H = [glob(parts) for parts in itertools.product(*lists)]
        complete = True
    else:
        H = []
        for _ in range(cap):
            H.append(glob([Rm.pow(z, rng.randrange(h)) for z, h, Rm, m in gens]))
        complete = False
    for z in (H if len(H) <= 20000 else rng.sample(H, 20000)):
        assert R.pow(z, n) == R.conj(z), "constructed element is not in H"
    return H, size, complete


_BSGS = {}


def bsgs_log(y, h, Q, mul, one):
    """j in [0, Q) with h^j = y, or None; h of order Q (tables cached per (h, Q, one))"""
    key = (h, Q, one)
    ent = _BSGS.get(key)
    if ent is None:
        if len(_BSGS) > 64:
            _BSGS.clear()
        T = math.isqrt(Q) + 1
        table = {}
        cur = one
        for i in range(T):
            table.setdefault(cur, i)
            cur = mul(cur, h)
        e = (Q - T) % Q
        giant, b = one, h
        while e:
            if e & 1:
                giant = mul(giant, b)
            b = mul(b, b)
            e >>= 1
        ent = _BSGS[key] = (T, table, giant)
    T, table, giant = ent
    g = y
    for i in range(T + 1):
        j = table.get(g)
        if j is not None:
            return (i * T + j) % Q
        g = mul(g, giant)
    return None


def run_harness(n, opts, lines):
    with tempfile.NamedTemporaryFile("w", suffix=".in", dir=HERE, delete=False) as f:
        f.write("\n".join(lines) + "\n")
        path = f.name
    try:
        env = dict(os.environ, A4H_IN=path)
        p = subprocess.run([A4H, "-v", "--no-trial"] + opts + [str(n)], capture_output=True, text=True, env=env)
    finally:
        os.unlink(path)
    return p.stdout.splitlines()


def parse_kv(line):
    d = {}
    for tok in line.split()[1:]:
        k, v = tok.split("=", 1)
        d[k] = int(v)
    return d


def check(n, opts, verbose=False, hcap=60000, rng=None, full_ring_max=900, alls_max=3_000_000, runner=None, synthetic=False, nother=3000):
    rng = rng or random.Random(n)
    problems = []
    info = {}
    fac = factor(n)
    om, Om = len(fac), sum(e for _, e in fac)
    prime = (om == 1 and Om == 1)
    if runner is None:
        runner = lambda lines: run_harness(n, opts, lines)
    # first call: plan only
    out = runner([])
    if not out or not out[0].startswith("PLAN"):
        return None, problems, {"status": out[0][:60] if out else "no output"}
    plan = parse_kv(out[0])
    SA = [parse_kv(l) for l in out if l.startswith("SA ")]
    TA = [parse_kv(l) for l in out if l.startswith("TA ")]
    c = plan["c"]
    R = Ring(n, c)
    info.update(plan=plan, SA=SA, TA=TA, fac=fac)
    chi = [legendre(c, p) for p, _ in fac]
    pe = [p ** e for p, e in fac]
    if jacobi(c, n) != -1:
        problems.append("(c/n) != -1")
    # ---- plan against the text
    if plan["ns"] != len(SA) or plan["nt"] != len(TA):
        problems.append("anchor counts")
    if math.prod(a["Q"] for a in SA) != plan["dm"] or math.prod(a["Q"] for a in TA) != plan["dp"]:
        problems.append("dm/dp are not the products of the tested orders")
    for a in SA:
        q, v, kap, Q, h = a["q"], a["v"], a["kap"], a["Q"], a["h"]
        if Q != q ** kap or not (1 <= kap <= v) or (n - 1) % q ** v or (n - 1) % q ** (v + 1) == 0:
            problems.append(f"scalar anchor {q}: level/valuation wrong")
        for (p, e), m in zip(fac, pe):
            if pow(h, Q, m) != 1 or pow(h, Q // q, m) == 1:
                problems.append(f"scalar anchor {q}: h has not exact order {Q} mod {m}")
            if (p - 1) % q ** v:
                problems.append(f"scalar anchor {q}: q^v does not divide p-1 for p={p} (no full-level anchor can exist)")
    for a in TA:
        q, v, kap, Q, h = a["q"], a["v"], a["kap"], a["Q"], (a["h0"], a["h1"])
        if Q != q ** kap or not (1 <= kap <= v) or (n + 1) % q ** v or (n + 1) % q ** (v + 1) == 0:
            problems.append(f"torus anchor {q}: level/valuation wrong")
        if R.norm(h) != 1:
            problems.append(f"torus anchor {q}: norm != 1")
        for ((p, e), m), x in zip(zip(fac, pe), chi):
            Rm = Ring(m, c)
            hm = (h[0] % m, h[1] % m)
            if Rm.pow(hm, Q) != (1, 0) or Rm.pow(hm, Q // q) == (1, 0):
                problems.append(f"torus anchor {q}: h has not exact order {Q} mod {m}")
            if (p - x) % q ** v:
                problems.append(f"torus anchor {q}: q^v does not divide p-chi for p={p}")
    if not any(a["q"] == 2 for a in SA):
        problems.append("no scalar anchor at 2 in use: condition 3 is not tested")
    t2 = [a for a in TA if a["q"] == 2]
    D = math.prod(a["Q"] for a in SA if a["q"] != 2) * math.prod(a["Q"] for a in TA if a["q"] != 2)
    D *= t2[0]["Q"] if t2 else [a["Q"] for a in SA if a["q"] == 2][0]
    info["Drule"] = D
    if not synthetic and D != plan["D"]:
        problems.append(f"D = {plan['D']} but the kappa* rule gives {D}")
    Eexp = n // (plan["dm"] * plan["dp"]) if TA else (n - 1) // plan["dm"]
    if Eexp != plan["E"]:
        problems.append(f"E = {plan['E']} expected {Eexp}")
    for p, _ in fac:
        if not prime and (p * p - 1) % D:
            problems.append(f"D does not divide p^2-1 (p={p})")

    # ---- the lemma's predicate
    smul = lambda a, b: a * b % n

    def expected(z):
        nz = R.norm(z)
        j = jacobi(nz, n)
        if j == 1:
            return "J"
        if j == 0:
            return "N"
        if R.pow(z, n) != R.conj(z):
            return "F"
        for a in SA:
            y = pow(nz, (n - 1) // a["Q"], n)
            lg = bsgs_log(y, a["h"], a["Q"], smul, 1)
            if lg is None or (a["q"] == 2 and lg % 2 == 0):
                return "S"
        if TA:
            zb = R.conj(z)
            inv = pow(nz, -1, n)
            w = R.mul(zb, zb)
            u = (w[0] * inv % n, w[1] * inv % n)
            for a in TA:
                y = R.pow(u, (n + 1) // a["Q"])
                lg = bsgs_log(y, (a["h0"], a["h1"]), a["Q"], R.mul, (1, 0))
                if lg is None or (a["q"] == 2 and lg % 2 == 0):
                    return "T"
        return "A"

    units = math.prod(p ** (2 * (e - 1)) * (p - 1) * (p - x) for (p, e), x in zip(fac, chi))
    S_size = units // 2 + (n * n - 1 - units)
    info["S"] = S_size
    acc_exact = None
    if n <= full_ring_max:
        # the whole ring through the C code
        out = runner(["ALLR"])
        zs = {}
        summ = None
        for l in out:
            if l.startswith("Z "):
                _, a, b, r = l.split()
                zs[(int(a), int(b))] = r
            elif l.startswith("ALLR"):
                summ = parse_kv(l)
        exp_counts = dict(A=0, J=0, N=0, F=0, S=0, T=0)
        for x1 in range(n):
            for x0 in range(n):
                if x0 == 0 and x1 == 0:
                    continue
                ex = expected((x0, x1))
                exp_counts[ex] += 1
                got = zs.get((x0, x1))
                if ex in "AST":
                    if got != ex:
                        problems.append(f"z={x0}+{x1}X: C says {got or 'F/N/J'}, lemma says {ex}")
                elif got is not None:
                    problems.append(f"z={x0}+{x1}X: C says {got}, lemma says {ex}")
        for kx in "AJNFST":
            if summ[kx] != exp_counts[kx]:
                problems.append(f"whole ring: count {kx} C={summ[kx]} lemma={exp_counts[kx]}")
        if summ["other"]:
            problems.append("unknown rejection reason")
        if exp_counts["J"] + exp_counts["A"] + exp_counts["F"] + exp_counts["S"] + exp_counts["T"] != units \
                or n * n - 1 - units != exp_counts["N"]:
            problems.append("unit count formula")
        if S_size != n * n - 1 - exp_counts["J"]:
            problems.append("sample space size formula")
        acc_exact = summ["A"]
        info["mode"] = "whole ring"
        info["tested"] = n * n - 1
        Hsize = None
        if not prime:
            Hsize = math.prod(math.gcd(abs(n - p), p * p - 1) if x == -1 else math.gcd(n * n - 1, p - 1)
                              for (p, e), x in zip(fac, chi))
    else:
        if prime:
            # every sampled element must be accepted
            vec = []
            while len(vec) < 3000:
                z = (rng.randrange(n), rng.randrange(n))
                if z != (0, 0):
                    vec.append(z)
            Hsize = None
            complete = False
        else:
            H, Hsize, complete = build_H(n, c, fac, rng, hcap)
            vec = list(H)
            hs = set(H) if complete else None
            extra = 0
            while extra < nother:
                z = (rng.randrange(n), rng.randrange(n))
                if z != (0, 0) and (hs is None or z not in hs):
                    vec.append(z)
                    extra += 1
        out = runner([f"R {z[0]} {z[1]}" for z in vec])
        res = [l.split() for l in out if l.startswith("R ")]
        if len(res) != len(vec):
            problems.append(f"harness returned {len(res)} results for {len(vec)} vectors")
        counts = {}
        for z, r in zip(vec, res):
            ex = expected(z)
            got = r[3]
            counts[got] = counts.get(got, 0) + 1
            if (int(r[1]), int(r[2])) != z:
                problems.append("vector echo mismatch")
            if got != ex:
                problems.append(f"z={z[0]}+{z[1]}X: C says {got}, lemma says {ex}")
        info["mode"] = "all of H + 3000 others" if (not prime and complete) else ("random z" if prime else "sample of H + 3000 others")
        info["tested"] = len(vec)
        info["counts"] = counts
        if not prime and complete:
            # elements outside H never pass condition 1, so the accepted ones are all in the fed list
            acc_exact = sum(1 for z, r in zip(vec[:len(H)], res) if r[3] == "A")
    info["H"] = Hsize
    if prime:
        bad = [l for l in out if (l.startswith("R ") and l.split()[3] not in "AJ") or
               (l.startswith("ALLR") and (parse_kv(l)["F"] or parse_kv(l)["S"] or parse_kv(l)["T"] or parse_kv(l)["N"]))]
        if bad:
            problems.append(f"PRIME REJECTED by the ring round: {bad[:3]}")
    # ---- exact probabilities against the claims
    if acc_exact is not None and not prime:
        pr = Fraction(acc_exact, S_size)
        F = Fraction(Hsize, units)
        b1 = F / D ** (om - 1)
        b2 = Fraction(1, D ** (Om - 1))
        info.update(pr_ring=pr, F=F, b1=b1, b2=b2, acc=acc_exact)
        if pr > b1:
            problems.append(f"RING BOUND 1 VIOLATED: Pr={float(pr):.3e} > F D^(1-om)={float(b1):.3e}")
        if pr > b2:
            problems.append(f"RING BOUND 2 VIOLATED: Pr={float(pr):.3e} > D^(1-Om)={float(b2):.3e}")
        if acc_exact not in (0, Hsize // (2 * D ** (om - 1))) or (acc_exact and Hsize % (2 * D ** (om - 1))):
            problems.append(f"accepted count {acc_exact} is neither 0 nor |H| D^(1-om)/2 = {Hsize}/{2 * D ** (om - 1)}")
        if n <= alls_max and not synthetic:
            out = runner(["ALLS"])
            got = {int(l.split()[1]) for l in out if l.startswith("B ")}
            summ = [parse_kv(l) for l in out if l.startswith("ALLS")][0]
            # Lemma 2 predicate
            Ls = [b for b in range(1, n) if pow(b, n - 1, n) == 1]
            exp = set()
            for b in Ls:
                ok = True
                for a in SA:
                    if bsgs_log(pow(b, (n - 1) // a["Q"], n), a["h"], a["Q"], smul, 1) is None:
                        ok = False
                        break
                if ok:
                    exp.add(b)
            if exp != got or summ["A"] != len(got):
                problems.append(f"scalar round: C accepts {len(got)} bases, Lemma 2 predicate {len(exp)}")
            prs = Fraction(len(got), n - 1)
            d = plan["dm"]
            info["pr_scalar"] = prs
            if prs > Fraction(1, d ** (Om - 1)):
                problems.append(f"SCALAR BOUND VIOLATED: {float(prs):.3e} > d^(1-Om)")
            total = pr ** plan["R"] * prs ** plan["r"]
            info["pr_total"] = total
            if total > Fraction(1, 2 ** plan["exponent"]):
                problems.append(f"CERTIFIED EXPONENT VIOLATED: Pr[accept]={float(total):.4e} > 2^-{plan['exponent']}")
    return info, problems, {"status": "ok"}


def main():
    if sys.argv[1] == "-n":
        n = int(sys.argv[2])
        info, problems, st = check(n, sys.argv[3:], verbose=True)
        print(st)
        if info:
            for k, v in info.items():
                print(" ", k, "=", (float(v) if isinstance(v, Fraction) else v))
        print("PROBLEMS:", problems)
        return
    maxn = int(sys.argv[2]) if len(sys.argv) > 2 else 10 ** 30
    nprob = 0
    nrun = 0
    for line in open(sys.argv[1]):
        tok = line.split()
        if not tok:
            continue
        n = int(tok[0])
        if n > maxn:
            continue
        for optset in tok[1:]:
            mode, k = optset.split("/k")
            opts = ([] if mode == "A" else [mode]) + ["-k", k]
            info, problems, st = check(n, opts)
            if info is None:
                print(f"n={n} {optset}: no plan ({st['status']})")
                continue
            nrun += 1
            nprob += len(problems)
            p = info["plan"]
            extra = ""
            if "pr_ring" in info:
                extra = f" acc={info['acc']} Pr_ring={float(info['pr_ring']):.3e} b1={float(info['b1']):.3e} b2={float(info['b2']):.3e}"
            if "pr_total" in info:
                tot = info["pr_total"]
                extra += f" Pr_scalar={float(info['pr_scalar']):.3e} log2Pr_total={(math.log2(tot) if tot else float('-inf')):.2f} vs -{p['exponent']}"
            print(f"n={n} {optset} fac={info['fac']} chain={p['chain']} sa={[(a['q'], a['kap']) for a in info['SA']]} "
                  f"ta={[(a['q'], a['kap']) for a in info['TA']]} D={p['D']} R={p['R']} r={p['r']} e={p['exponent']} "
                  f"|H|={info['H']} {info['mode']} tested={info['tested']}{extra} problems={len(problems)}", flush=True)
            for pr in problems[:8]:
                print("   PROBLEM:", pr, flush=True)
    print(f"TOTAL runs={nrun} problems={nprob}")


if __name__ == "__main__":
    main()
