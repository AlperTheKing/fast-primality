#!/usr/bin/env python3
"""
validate_plans.py -- Step B: validate what `a4 -v` reports against a4_indep.py.

usage: validate_plans.py INPUTFILE [--k K] [--modes default,S,J] [--extra "--no-trial ..."]
                         [--limit N] [--no-sim] [--out FILE]

INPUTFILE lines:  <tag> <class P|C|?> <n>

For every input and mode the C line is parsed and these checks are made
  (0) bits = bit length
  (1) a, c, t are the values of step 2 (section 3)
  (2) every q^kappa in sa / ta: q prime, q^kappa | n-1 / n+1, kappa <= v_q, q a kept anchor
      of the fixed chain the program says it ran
  (3) dm = prod sa, dp = prod ta, D = ring credit of step 4 (kappa* rule)
  (4) K <= E <= floor(e(D, ring, dm, scalar, bits)) (Theorem, exact); fallback exponents (6.3)
  (5) class P must be 'prime' or 'probable-prime'; class C must be 'composite'
  (6) composite verdicts: the stage named by why= is the stage at which a4_indep.py rejects
  (7) accepted inputs of class P: one ring round and one scalar round of a4_indep.py with
      the reported plan and fresh coins must accept (unless --no-sim)

Things marked [a4.c] below were learned from reading a4.c AFTER Step A (hit-list cap of 48,
bound formula, level rule); they are used only for the informational checks.
"""
import sys, re, subprocess, random, math, time, json, collections, os
import a4_indep as A

sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__))
A4 = os.path.join(HERE, os.environ.get("A4BIN", "a4_2116"))

LINE_RE = re.compile(
    r"^(?P<verdict>prime|probable-prime|composite)(?: error<=2\^-(?P<E>-?\d+)| seeded-coins-no-certified-bound plan-exponent=(?P<E2>-?\d+))?"
    r" bits=(?P<bits>\d+) a=(?P<a>\d+) c=(?P<c>-?\d+) chain=(?P<chain>\S+) t=(?P<t>\d+)"
    r" sa=(?P<sa>\S+) ta=(?P<ta>\S+) dm=(?P<dm>\S+) dp=(?P<dp>\S+) D=(?P<D>\S+)"
    r" ring=(?P<ring>-?\d+) scalar=(?P<scalar>-?\d+) fallback=(?P<fallback>\d+)"
    r" mul=(?P<mul>\d+) sqr=(?P<sqr>\d+) redc=(?P<redc>\d+) dlp=(?P<dlp>\d+)"
    r" time_ns=(?P<time_ns>\S+) why=(?P<why>.*)$")


def parse_line(line):
    m = LINE_RE.match(line.rstrip("\n"))
    if not m:
        return None
    d = m.groupdict()
    for key in ("bits", "a", "c", "t", "ring", "scalar", "fallback", "mul", "sqr", "redc", "dlp"):
        d[key] = int(d[key])
    if d["E"] is None and d.get("E2") is not None:
        d["E"] = d["E2"]
    d["E"] = int(d["E"]) if d["E"] is not None else None
    d["raw"] = line.rstrip("\n")
    return d


def parse_anchor_list(s):
    """'2^2.11^1.137^1' -> [(2,2),(11,1),(137,1)];  '-' -> []"""
    if s == "-":
        return []
    out = []
    for tok in s.split("."):
        q, k = tok.split("^")
        out.append((int(q), int(k)))
    return out


def run_c(nums, opts, k=None):
    cmd = [A4, "-v"]
    if k is not None:
        cmd += ["-k", str(k)]
    cmd += list(opts)
    inp = "".join("%d\n" % n for n in nums)
    res = subprocess.run(cmd, input=inp, capture_output=True, text=True)
    lines = res.stdout.splitlines()
    return lines, res.returncode, res.stderr


# ---- [a4.c] facts used for the informational checks

def c_bound(bits):
    b = bits * bits / 48.0
    if b < 2048:
        b = 2048
    if b > 1048576:
        b = 1048576
    return int(b)


def c_hit_lists(n, bound, cap=48):
    """[a4.c] the lists of small primes of n-1 and n+1, in the program's order, capped."""
    hm, hp = [2], ([2] if n % 4 == 3 else [])
    for p in A.primes_upto(bound)[1:]:
        s = n % p
        if s == 1 and len(hm) < cap:
            hm.append(p)
        elif s == p - 1 and len(hp) < cap:
            hp.append(p)
    return hm, hp


def c_tested_level(q, v):
    cap = (1 << 16) if q == 2 else (1 << 20)
    Q, k = q, 1
    while k < v and Q * q <= cap:
        Q *= q
        k += 1
    return k


# ---- efficient round predicates for big n (same mathematics as a4_indep's reference ones)

def fast_ring_accept(n, c, minus, plus, z):
    ring = A.QuadRing(n, c)
    Nz = ring.norm(z)
    if A.jacobi(Nz, n) != -1:
        return False
    if ring.pow(z, n) != ring.conj(z):
        return False
    smul = lambda x, y: x * y % n
    d = 1
    for q, k, h in minus:
        d *= q ** k
    Y = pow(Nz, (n - 1) // d, n)
    for q, k, h in minus:
        y = pow(Y, d // q ** k, n)
        j = A.dlog_prime_power(y, h, q, k, smul, 1)
        if j is None or (q == 2 and j % 2 == 0):
            return False
    if plus:
        dp = 1
        for q, k, h in plus:
            dp *= q ** k
        U = ring.pow(ring.conj_over(z), (n + 1) // dp)
        for q, k, h in plus:
            y = ring.pow(U, dp // q ** k)
            j = A.dlog_prime_power(y, h, q, k, ring.mul, ring.one)
            if j is None or (q == 2 and j % 2 == 0):
                return False
    return True


def fast_scalar_accept(n, minus, b):
    smul = lambda x, y: x * y % n
    d = 1
    for q, k, h in minus:
        d *= q ** k
    Y = pow(b, (n - 1) // d, n)
    for q, k, h in minus:
        y = pow(Y, d // q ** k, n)
        if A.dlog_prime_power(y, h, q, k, smul, 1) is None:
            return False
    return True


class Checker:
    def __init__(self, K, simulate=True, seed=1):
        self.K = K
        self.simulate = simulate
        self.rnd = random.Random(seed)
        self.findings = []
        self.stats = collections.Counter()
        self.notes = collections.Counter()

    def bad(self, kind, tag, n, mode, msg, rec):
        self.findings.append({"kind": kind, "tag": tag, "n": str(n), "mode": mode, "K": self.K,
                              "msg": msg, "c_line": rec["raw"] if rec else None})
        self.stats["FAIL:" + kind] += 1

    # -- my own view of the chain the program says it ran, restricted to given prime lists
    def my_chain(self, n, a, c, t, chain, Qm_primes, Qp_primes):
        Qm = [(q, A.valuation(n - 1, q)) for q in Qm_primes]
        Qp = [(q, A.valuation(n + 1, q)) for q in Qp_primes]
        return A.fixed_chain(n, a, c, t, Qm, Qp, chain)

    def check(self, tag, cls, n, mode, rec, extra_opts=()):
        K = self.K
        st = self.stats
        st["lines"] += 1
        no_trial = "--no-trial" in extra_opts
        if rec is None:
            self.bad("parse", tag, n, mode, "unparsable output line", None)
            return
        bits = n.bit_length()
        # (0)
        if rec["bits"] != bits:
            self.bad("bits", tag, n, mode, "bits=%d, expected %d" % (rec["bits"], bits), rec)
        verdict, why = rec["verdict"], rec["why"]
        # (5)
        if cls == "P" and verdict == "composite":
            self.bad("prime-rejected", tag, n, mode, "a prime was reported composite", rec)
        if cls == "C" and verdict != "composite":
            self.bad("composite-accepted", tag, n, mode, "a composite was reported %s" % verdict, rec)
        st["verdict:" + verdict] += 1

        bound = c_bound(bits)
        # early exits
        if why in ("trial", "square", "even", "n < 2"):
            st["early:" + why] += 1
            if rec["a"] != 0:
                self.bad("params", tag, n, mode, "early exit but a != 0", rec)
            sc = A.screen(n, B=bound, trial=True)
            if why == "trial":
                if verdict == "prime" and cls == "C":
                    self.bad("trial", tag, n, mode, "trial division said prime for a composite", rec)
                if sc["status"] == "ok":
                    self.bad("trial", tag, n, mode, "why=trial but my screen passes n on", rec)
            if why == "square" and not A.is_square(n):
                self.bad("square", tag, n, mode, "why=square but n is not a square", rec)
            return

        # (1) parameters
        a_exp = A.least_nonresidue_prime(n, limit=4096)
        if a_exp is None:
            st["no-nonresidue"] += 1
            if why != "miller-rabin (no small non-residue)":
                self.bad("params", tag, n, mode, "no prime < 4096 with symbol -1, but why=%s" % why, rec)
            elif verdict == "probable-prime" and rec["E"] != A.mr_exponent(K):
                self.bad("exponent", tag, n, mode, "MR exponent %s != %d" % (rec["E"], A.mr_exponent(K)), rec)
            return
        c_exp = A.discriminant(n, a_exp)
        if rec["a"] != a_exp:
            self.bad("params", tag, n, mode, "a=%d, expected %d" % (rec["a"], a_exp), rec)
            return
        if rec["c"] != c_exp:
            self.bad("params", tag, n, mode, "c=%d, expected %d" % (rec["c"], c_exp), rec)
            return
        a, c = a_exp, c_exp
        t = rec["t"]
        t_exp = None
        if t != 0:
            t_exp = A.least_t(n, c, tmax=5000)
            if t != t_exp:
                self.bad("params", tag, n, mode, "t=%d, expected %s" % (t, t_exp), rec)
                return
            st["t-checked"] += 1
        else:
            if rec["chain"] != "scalar" or rec["ta"] != "-":
                self.bad("params", tag, n, mode, "t=0 but torus side in use", rec)
            st["t-zero"] += 1
        st["params-ok"] += 1

        hm, hp = c_hit_lists(n, bound)
        chain = rec["chain"]

        # fallback verdicts (section 6.3)
        if rec["fallback"] == 1:
            st["fallback"] += 1
            if why.startswith("sqft3"):
                texp = A.sqft3_rounds(K)
                if rec["ring"] != texp:
                    self.bad("exponent", tag, n, mode, "SQFT3 rounds %d != %d" % (rec["ring"], texp), rec)
                if verdict == "probable-prime":
                    if rec["E"] != A.sqft3_exponent(rec["ring"]) or rec["E"] < K:
                        self.bad("exponent", tag, n, mode, "SQFT3 exponent %s, expected %d (K=%d)" % (
                            rec["E"], A.sqft3_exponent(rec["ring"]), K), rec)
            elif why.startswith("miller-rabin"):
                if rec["scalar"] != (K + 1) // 2:
                    self.bad("exponent", tag, n, mode, "MR rounds %d != %d" % (rec["scalar"], (K + 1) // 2), rec)
                if verdict == "probable-prime" and rec["E"] != A.mr_exponent(K):
                    self.bad("exponent", tag, n, mode, "MR exponent %s != %d" % (rec["E"], A.mr_exponent(K)), rec)
            else:
                self.bad("fallback", tag, n, mode, "fallback=1 with unknown why", rec)
            return

        if verdict == "composite":
            self.check_composite_stage(tag, n, mode, rec, a, c, t, hm, hp)
            return

        if verdict != "probable-prime":
            self.bad("verdict", tag, n, mode, "unexpected verdict/why combination", rec)
            return

        # ---------------- accepted by the A4 rounds: the full plan is printed
        st["plans"] += 1
        try:
            sa = parse_anchor_list(rec["sa"])
            ta = parse_anchor_list(rec["ta"])
        except Exception:
            self.bad("plan-format", tag, n, mode, "cannot parse sa/ta", rec)
            return
        E, R, r = rec["E"], rec["ring"], rec["scalar"]
        ok_struct = True
        # (2) structure of the anchors
        for side, lst, m in (("sa", sa, n - 1), ("ta", ta, n + 1)):
            seen = set()
            for q, k in lst:
                if q in seen:
                    self.bad("anchor", tag, n, mode, "%s lists q=%d twice" % (side, q), rec); ok_struct = False
                seen.add(q)
                if not A.is_small_prime(q):
                    self.bad("anchor", tag, n, mode, "%s: q=%d is not prime" % (side, q), rec); ok_struct = False
                    continue
                if k < 1 or m % (q ** k) != 0:
                    self.bad("anchor", tag, n, mode, "%s: %d^%d does not divide n%s1" % (
                        side, q, k, "-" if side == "sa" else "+"), rec); ok_struct = False
                    continue
                if k > A.valuation(m, q):
                    self.bad("anchor", tag, n, mode, "%s: kappa > v_q at q=%d" % (side, q), rec); ok_struct = False
                if q > bound:
                    self.bad("anchor", tag, n, mode, "%s: q=%d above the screen bound %d" % (side, q, bound), rec)
                # informational [a4.c]
                if k != c_tested_level(q, A.valuation(m, q)):
                    self.notes["level differs from a4.c rule"] += 1
        if ta and chain == "scalar":
            self.bad("anchor", tag, n, mode, "torus anchors listed but chain=scalar", rec); ok_struct = False
        if ta and t == 0:
            ok_struct = False
        if 2 in dict(ta) and n % 4 != 3:
            self.bad("anchor", tag, n, mode, "2 in ta although n = 1 mod 4", rec); ok_struct = False
        if 2 not in dict(sa):
            self.bad("anchor", tag, n, mode, "2 is not among the scalar anchors in use", rec); ok_struct = False
        if not ok_struct:
            return
        # (2) kept anchors of the stated chain
        fc = self.my_chain(n, a, c, t if t else 1, chain, [q for q, _ in sa], [q for q, _ in ta])
        if fc["status"] != "ok":
            self.bad("anchor", tag, n, mode, "my %s chain rejects on the listed primes: %s" % (chain, fc["why"]), rec)
            return
        for q, k in sa:
            if q not in fc["minus"]:
                self.bad("anchor", tag, n, mode, "sa: q=%d is NOT a kept anchor of chain %s (x = 1)" % (q, chain), rec)
                return
        for q, k in ta:
            if q not in fc["plus"]:
                self.bad("anchor", tag, n, mode, "ta: q=%d is NOT a kept anchor of chain %s (x = 1)" % (q, chain), rec)
                return
        st["anchors-ok"] += 1
        st["anchors-total"] += len(sa) + len(ta)
        # informational [a4.c]: are all kept small anchors of the hit lists in use?
        if n.bit_length() <= 4096:
            fc_all = self.my_chain(n, a, c, t if t else 1, chain, hm, hp if chain != "scalar" else [])
            if fc_all["status"] == "ok":
                miss_m = [q for q in fc_all["minus"] if q not in dict(sa)]
                miss_p = [q for q in fc_all["plus"] if q not in dict(ta)]
                if any(q <= 48 for q in miss_m + miss_p):
                    self.notes["kept anchor <= 48 not in use"] += 1
                if miss_m or miss_p:
                    self.notes["some kept anchors (> 48) dropped by the planner"] += 1
            else:
                self.bad("anchor", tag, n, mode, "my chain on the full hit lists rejects: %s" % fc_all["why"], rec)
        # (3) products and ring credit
        lm, lp = dict(sa), dict(ta)
        d = 1
        for q, k in sa:
            d *= q ** k
        dprime = 1
        for q, k in ta:
            dprime *= q ** k
        D = A.ring_credit(lm, lp)
        okprod = True
        if rec["dm"] != str(d):
            self.bad("products", tag, n, mode, "dm=%s but prod(sa)=%d" % (rec["dm"], d), rec); okprod = False
        if rec["dp"] != str(dprime):
            self.bad("products", tag, n, mode, "dp=%s but prod(ta)=%d" % (rec["dp"], dprime), rec); okprod = False
        if rec["D"] != str(D):
            self.bad("products", tag, n, mode, "D=%s but ring credit=%d" % (rec["D"], D), rec); okprod = False
        if okprod:
            st["products-ok"] += 1
        # (4) exponent, from MY d and D (so a misprinted dm/D does not hide an exponent error)
        if R < 1 or r < 0:
            self.bad("exponent", tag, n, mode, "ring=%d scalar=%d" % (R, r), rec)
            return
        e_floor, binding = A.certified_exponent(D, R, d, r, bits)
        if E is None:
            self.bad("exponent", tag, n, mode, "no exponent printed", rec)
        else:
            if E < K:
                self.bad("exponent", tag, n, mode, "E=%d below the target K=%d" % (E, K), rec)
            if E > e_floor or not A.exponent_claim_holds(E, D, R, d, r, bits):
                self.bad("exponent", tag, n, mode, "E=%d exceeds the Theorem's e (floor %d, %s)" % (E, e_floor, binding), rec)
            elif E == e_floor:
                st["exponent-exact"] += 1
            else:
                st["exponent-below-floor"] += 1
            st["binding:" + binding] += 1
        # (7) my own rounds on the reported plan
        if self.simulate and cls == "P":
            ring = A.QuadRing(n, c)
            minus = [(q, k, pow(fc["minus"][q][1], q ** (fc["minus"][q][0] - k), n)) for q, k in sa]
            plus = [(q, k, ring.pow(fc["plus"][q][1], q ** (fc["plus"][q][0] - k))) for q, k in ta]
            z = A.draw_ring_coin(n, c, self.rnd)
            if not fast_ring_accept(n, c, minus, plus, z):
                self.bad("my-round", tag, n, mode, "my ring round rejects the prime with the reported plan (z=%s)" % (z,), rec)
            b = A.draw_scalar_coin(n, self.rnd)
            if not fast_scalar_accept(n, minus, b):
                self.bad("my-round", tag, n, mode, "my scalar round rejects the prime with the reported plan (b=%d)" % b, rec)
            st["simulated"] += 1

    # (6) composite verdicts: stage consistency
    def check_composite_stage(self, tag, n, mode, rec, a, c, t, hm, hp):
        st = self.stats
        why, chain = rec["why"], rec["chain"]
        st["why:" + why] += 1
        ring = A.QuadRing(n, c)
        Qm = [(q, A.valuation(n - 1, q)) for q in hm]
        Qp = [(q, A.valuation(n + 1, q)) for q in hp]
        Fm, Fp = A._prod_levels(Qm), A._prod_levels(Qp)

        def scalar_side(base_chain):
            if base_chain == "ring":
                w = pow((t * t - c) % n, (n - 1) // Fm, n)
            else:
                w = pow(a, (n - 1) // Fm, n)
            return A.scalar_anchors(n, w, Fm, Qm)

        def torus_side():
            z0 = (t % n, 1)
            try:
                u0 = ring.conj_over(z0)
            except ValueError:
                return ("reject", "z0 not a unit")
            return A.torus_anchors(n, ring, ring.pow(u0, (n + 1) // Fp), Fp, Qp)

        def frob_z0():
            z0 = (t % n, 1)
            return ring.pow(z0, n) == ring.conj(z0)

        if why == "factor from the fixed ring element":
            # some t' below the least good t has symbol 0 with a proper common factor
            tt, found = 1, False
            while tt < 4096:
                v = tt * tt - c
                j = A.jacobi(v, n)
                if j == 0 and v % n != 0 and 1 < math.gcd(v, n) < n:
                    found = True
                    break
                if j == -1:
                    break
                tt += 1
            if not found:
                self.bad("stage", tag, n, mode, "why=factor from the fixed ring element, not reproduced", rec)
            return
        if why == "fixed ring element fails Frobenius":
            if t == 0 or frob_z0():
                self.bad("stage", tag, n, mode, "C: z0 fails Frobenius; mine: z0^n == conj(z0)", rec)
            return
        if why in ("fixed base fails Fermat", "fixed base fails Euler",
                   "order of the fixed base differs among the prime factors"):
            if chain == "ring" and not frob_z0():
                self.bad("stage", tag, n, mode, "chain=ring printed but my Frobenius check of z0 fails", rec)
            res = scalar_side(chain)
            want = {"fixed base fails Fermat": "x^q != 1", "fixed base fails Euler": "x != -1",
                    "order of the fixed base differs among the prime factors": "gcd"}[why]
            if res[0] != "reject" or want not in res[1]:
                self.bad("stage", tag, n, mode, "C: %s; mine: %s" % (why, res[:2]), rec)
            return
        if why in ("fixed torus element fails u^(n+1) = 1", "fixed torus element fails Euler",
                   "order of the fixed torus element differs among the prime factors"):
            if chain not in ("ring", "scalar+torus") or t == 0:
                self.bad("stage", tag, n, mode, "torus failure reported with chain=%s t=%d" % (chain, t), rec)
                return
            res = scalar_side(chain)
            if res[0] != "ok":
                self.bad("stage", tag, n, mode, "C got to the torus anchors; my scalar side rejects: %s" % res[1], rec)
                return
            res = torus_side()
            want = {"fixed torus element fails u^(n+1) = 1": "x^q != 1", "fixed torus element fails Euler": "x != -1",
                    "order of the fixed torus element differs among the prime factors": "gcd"}[why]
            if res[0] != "reject" or want not in res[1]:
                self.bad("stage", tag, n, mode, "C: %s; mine: %s" % (why, res[:2]), rec)
            return
        if why.startswith("ring round") or why == "scalar round":
            # the fixed chain passed in C: it must pass in mine
            if chain == "ring" and not frob_z0():
                self.bad("stage", tag, n, mode, "C reached the rounds with chain=ring; my Frobenius check fails", rec)
                return
            res = scalar_side(chain)
            if res[0] != "ok":
                self.bad("stage", tag, n, mode, "C reached the rounds; my scalar side rejects: %s" % res[1], rec)
                return
            if chain in ("ring", "scalar+torus"):
                res = torus_side()
                if res[0] != "ok":
                    self.bad("stage", tag, n, mode, "C reached the rounds; my torus side rejects: %s" % res[1], rec)
                    return
            st["composite-reached-rounds"] += 1
            return
        if why == "fixed ring element is not a unit":
            self.bad("stage", tag, n, mode, "why=fixed ring element is not a unit (cannot happen when (N(z0)/n) = -1)", rec)
            return
        self.bad("stage", tag, n, mode, "unknown why=%r" % why, rec)


def load_inputs(path, limit=None):
    items = []
    with open(path) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            tag, cls, num = line.split()
            items.append((tag, cls, int(num)))
            if limit and len(items) >= limit:
                break
    return items


MODES = {"default": [], "S": ["-S"], "J": ["-J"]}


def main(argv):
    path = argv[0]
    K = 128
    modes = ["default", "S", "J"]
    extra = []
    limit = None
    simulate = True
    out = None
    i = 1
    while i < len(argv):
        if argv[i] == "--k":
            K = int(argv[i + 1]); i += 1
        elif argv[i] == "--modes":
            modes = argv[i + 1].split(","); i += 1
        elif argv[i] == "--extra":
            extra = argv[i + 1].split(); i += 1
        elif argv[i] == "--limit":
            limit = int(argv[i + 1]); i += 1
        elif argv[i] == "--no-sim":
            simulate = False
        elif argv[i] == "--out":
            out = argv[i + 1]; i += 1
        else:
            raise SystemExit("unknown option " + argv[i])
        i += 1
    items = load_inputs(path, limit)
    nums = [n for _, _, n in items]
    ck = Checker(K, simulate=simulate)
    t0 = time.time()
    raw = {}
    for mode in modes:
        lines, rc, err = run_c(nums, MODES[mode] + extra, k=K)
        if rc != 0 or len(lines) != len(nums):
            print("C program failed in mode %s: rc=%d, %d lines for %d inputs, stderr=%r" % (
                mode, rc, len(lines), len(nums), err[:300]))
            ck.findings.append({"kind": "crash", "mode": mode, "K": K, "msg": "rc=%d lines=%d/%d stderr=%s" % (
                rc, len(lines), len(nums), err[:300])})
            continue
        raw[mode] = lines
        for (tag, cls, n), line in zip(items, lines):
            ck.check(tag, cls, n, mode, parse_line(line), extra)
        print("mode %-8s done  (%.1fs)" % (mode, time.time() - t0), flush=True)
    print("\n== inputs: %d, K=%d, modes=%s, extra=%s" % (len(items), K, modes, extra))
    for key in sorted(ck.stats):
        print("  %-70s %d" % (key, ck.stats[key]))
    print("== notes")
    for key in sorted(ck.notes):
        print("  %-70s %d" % (key, ck.notes[key]))
    print("== findings: %d" % len(ck.findings))
    for f in ck.findings[:40]:
        print("  ", json.dumps(f)[:1500])
    if out:
        with open(out, "w") as fo:
            json.dump({"K": K, "modes": modes, "extra": extra, "inputs": len(items),
                       "stats": ck.stats, "notes": ck.notes, "findings": ck.findings}, fo, indent=1)
        with open(out.replace(".json", "") + ".clines.txt", "w") as fo:
            for mode in raw:
                for (tag, cls, n), line in zip(items, raw[mode]):
                    fo.write("%s %s %s | %s\n" % (mode, tag, cls, line))
    return 1 if ck.findings else 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
