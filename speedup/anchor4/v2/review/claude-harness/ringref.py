"""Reference for the random rounds of a4v2: the definitions of PROOF.md (steps 5, 6) and
PROOF-v2.md (Sections 5, 6, 7) evaluated in Python, for a plan reported by harness_hook.

The plan (which anchors are in use, their tested levels, whether condition 3+ is used,
which prime is to be learnt) is taken from the program: these are free choices.  What the
plan MEANS is recomputed here from n alone: the anchors as powers of the fixed base a (or
of N(t+X) after a ring chain) and of conj(t+X)/(t+X), the element G = a^((u-1)/2) X, the
projections.  Differences between the recomputed anchors and the tables the program
built are reported as plan problems.
"""
from common import *

WHY = {"-": "ok", "ring round: Frobenius": "frobenius", "ring round: scalar membership": "scalar",
       "coupled dyadic membership": "joint", "ring round: torus membership": "torus", "ring round: non-unit": "nonunit"}


def parse(line):
    toks = line.split()
    rec = {"_tag": toks[0]}
    for tok in toks[1:]:
        k, _, v = tok.partition("=")
        rec[k] = v
    return rec


def run_blocks(binary, blocks):
    """blocks: (options, n, query lines).  Returns (plan record or None, sa, ta, j2, answers, header)."""
    text = []
    for opts, n, qs in blocks:
        text.append("D " + " ".join(str(o) for o in opts) + " " + str(n))
        text.extend(qs)
        text.append("END")
    out = run_harness(binary, "\n".join(text) + "\n")
    pos, res = 0, []
    for opts, n, qs in blocks:
        head = out[pos]
        pos += 1
        if head.startswith("NOPLAN"):
            ans = out[pos:pos + len(qs)]
            pos += len(qs)
            res.append((None, [], [], None, ans, head))
        else:
            rec = parse(head)
            assert rec["_tag"] == "PLAN" and int(rec["n"]) == n, head
            sa = [parse(out[pos + i]) for i in range(int(rec["ns"]))]
            pos += len(sa)
            ta = [parse(out[pos + i]) for i in range(int(rec["nt"]))]
            pos += len(ta)
            j2 = None
            if rec["J2"] == "1":
                j2 = parse(out[pos])
                pos += 1
            ans = out[pos:pos + len(qs)]
            pos += len(qs)
            res.append((rec, sa, ta, j2, ans, head))
        assert out[pos] == "END", out[pos]
        pos += 1
    assert pos == len(out)
    return res


def tested_level(q, v):
    cap = 1 << 16 if q == 2 else 1 << 20
    k, Q = 1, q
    while k < v and Q * q <= cap:
        Q *= q
        k += 1
    return k


class Anchor:
    pass


DF_ROWS = ((2, 2, 1, 2, 3), (3, 1, 0, 4, 3), (3, 2, 0, 2, 3), (3, 3, 1, 2, 5), (4, 2, 1, 10, 9), (4, 3, 1, 2, 3), (4, 4, 1, 2, 15))


def certified(bits, D, R, d, r):
    """the exponent e of the Theorem of PROOF.md (Section 6, roundings of 6.1): Lemma 4 rows
    (Omega, omega, tau, alpha = num/den) and the row Omega >= 5"""
    best = None
    for Om, om, two, num, den in DF_ROWS:
        delta = max(0, num * (bits - 1) // den - two)
        e = R * delta + (D ** (R * (om - 1)) * d ** (r * (Om - 1))).bit_length() - 1
        best = e if best is None else min(best, e)
    return min(best, (D ** (4 * R) * d ** (4 * r)).bit_length() - 1)


class PlanRef:
    def __init__(self, rec, sa, ta, j2, opts=()):
        self.rec = rec
        n = self.n = int(rec["n"])
        a = self.a = int(rec["a"])
        c = self.c = int(rec["c"])
        self.t = int(rec["t"])
        self.chain = int(rec["chain"])
        self.J2 = rec["J2"] == "1"
        self.q_learn = int(rec["q"])
        self.fewer = int(rec["fewer"])
        self.em, self.ep = int(rec["em"]), int(rec["ep"])
        R = self.R = Ring(n, c)
        P = self.problems = []
        opts = [str(o) for o in opts]
        # step 2 of PROOF.md
        if c != (-1 if n % 4 == 3 else 2 if n % 8 == 5 else a):
            P.append("ring constant c")
        if jacobi(a, n) != -1:
            P.append("(a/n) is not -1")
        if "-a" not in opts:
            least = next(p for p in range(2, 4096) if is_prime(p) and jacobi(p, n) == -1)
            if least != a:
                P.append("a is not the least prime non-residue")
        if self.t:
            if jacobi(self.t * self.t - c, n) != -1:
                P.append("norm of the fixed ring element")
            if "-t" not in opts:
                lo = 2 if c == -1 else 1
                if any(jacobi(tt * tt - c, n) == -1 for tt in range(lo, self.t)):
                    P.append("t is not the least admissible one")
        beta = a if self.chain != 1 else (self.t * self.t - c) % n
        # scalar anchors
        self.sa, em = [], 1
        for A in sa:
            X = Anchor()
            q, v, kap, gap = (int(A[k]) for k in ("q", "v", "kap", "gap"))
            X.q, X.v, X.kap, X.gap = q, v, kap, gap
            vfull = vq(n - 1, q)
            g = pow(beta, (n - 1) // q ** vfull, n) if vfull else None
            if vfull == 0:
                P.append("scalar anchor at a prime that does not divide n-1")
                continue
            if gap == 0:
                # (changed after the review: for q^v above the cap the final program holds v = kap)
                if (v != vfull and v != kap) or kap != tested_level(q, vfull):
                    P.append("level of the full scalar anchor at %d" % q)
                h = pow(g, q ** (vfull - kap), n)
                proj = q ** kap
            else:
                if v + gap != vfull or kap != v or q == 2 or q ** vfull > (1 << 20):
                    P.append("fields of the partial scalar anchor at %d" % q)
                h = g
                proj = q ** vfull
            if int(A["h"]) != h:
                P.append("root of the scalar anchor at %d differs from the definition" % q)
            # exact order q^kap modulo every prime of n (Lemma 1 / 1')
            if pow(h, q ** kap, n) != 1 or gcd(pow(h, q ** (kap - 1), n) - 1, n) != 1:
                P.append("scalar anchor at %d is not an anchor" % q)
            if q == 2 and pow(h, 2 ** (kap - 1), n) != n - 1:
                P.append("2-anchor without -1")
            if int(A["projection"]) != proj or int(A["Q"]) != q ** kap:
                P.append("projection of the scalar anchor at %d" % q)
            em *= proj
            X.h, X.side, X._index = h, 0, None
            self.sa.append(X)
        if em != self.em:
            P.append("em is not the product of the projections")
        # torus anchors
        self.ta, ep = [], 1
        if ta:
            u0 = R.rot((self.t % n, 1))
        for A in ta:
            X = Anchor()
            q, v, kap, gap = (int(A[k]) for k in ("q", "v", "kap", "gap"))
            X.q, X.v, X.kap, X.gap = q, v, kap, gap
            vfull = vq(n + 1, q)
            if vfull == 0:
                P.append("torus anchor at a prime that does not divide n+1")
                continue
            g = R.pow(u0, (n + 1) // q ** vfull)
            if gap == 0:
                # (changed after the review: for q^v above the cap the final program holds v = kap)
                if (v != vfull and v != kap) or kap != tested_level(q, vfull):
                    P.append("level of the full torus anchor at %d" % q)
                h = R.pow(g, q ** (vfull - kap))
                proj = q ** kap
            else:
                if v + gap != vfull or kap != v or q == 2 or q ** vfull > (1 << 20):
                    P.append("fields of the partial torus anchor at %d" % q)
                h = g
                proj = q ** vfull
            if tuple(int(x) for x in A["h"].split(",")) != h:
                P.append("root of the torus anchor at %d differs from the definition" % q)
            top = R.pow(h, q ** (kap - 1))
            if R.pow(h, q ** kap) != (1, 0) or gcd(top[0] - 1, n) != 1:
                P.append("torus anchor at %d is not an anchor" % q)
            if q == 2 and top != (n - 1, 0):
                P.append("torus 2-anchor without -1")
            if int(A["projection"]) != proj or int(A["Q"]) != q ** kap:
                P.append("projection of the torus anchor at %d" % q)
            ep *= proj
            X.h, X.side, X._index = h, 1, None
            self.ta.append(X)
        if ep != self.ep:
            P.append("ep is not the product of the projections")
        # condition 3+ (Section 6)
        self.s = vq(n - 1, 2)
        if self.J2:
            s = self.s
            u = (n - 1) >> s
            hroot = pow(a, (u - 1) // 2, n)
            g2 = pow(a, u, n)
            if not (n % 4 == 1 and c == a and self.chain != 1 and not self.ta and self.sa and self.sa[0].q == 2 and
                    self.sa[0].kap == s and s <= 16 and self.q_learn == 0):
                P.append("condition 3+ used outside its hypotheses")
            G = (0, hroot)
            if R.sqr(G) != (g2, 0) or (self.sa and self.sa[0].h != g2):
                P.append("G^2 is not the 2-anchor")
            self.Godd = set()
            cur = G
            for _ in range(1 << s):
                self.Godd.add(cur)
                cur = (0, cur[1] * g2 % n)
            if cur != G or len(self.Godd) != 1 << s:
                P.append("G does not have order 2^(s+1)")
            if j2 is None or int(j2["inverse"]) * hroot % n != 1 or int(j2["odd"]) != self.em >> s or \
                    int(j2["odd_half"]) != (self.em >> s) >> 1:
                P.append("state of setup_joint_root")
            self.m = (n * n - 1) >> (s + 1)
        # credits (PROOF.md step 4, PROOF-v2.md Sections 5 and 6) and the printed exponent (Theorem, Section 7)
        dm = 1
        for X in self.sa:
            dm *= X.q ** X.kap
        dp = 1
        for X in self.ta:
            dp *= X.q ** X.kap
        D = 1
        for X in self.sa:
            if X.q != 2:
                D *= X.q ** X.kap
        for X in self.ta:
            if X.q != 2:
                D *= X.q ** X.kap
        two_plus = [X for X in self.ta if X.q == 2]
        two_minus = [X for X in self.sa if X.q == 2]
        if two_plus:
            D *= 2 ** two_plus[0].kap
        elif two_minus:
            D *= 2 ** two_minus[0].kap * (2 if self.J2 else 1)
        if not two_minus:
            P.append("the prime 2 is not in use on the scalar side")
        if dm != int(rec["dm"]) or dp != int(rec["dp"]) or D != int(rec["D"]):
            P.append("credits: dm, dp or D differ from the anchors in use")
        Rr, rr, bits = int(rec["ring"]), int(rec["scalar"]), int(rec["bits"])
        k = int(opts[opts.index("-k") + 1]) if "-k" in opts else 128
        e = certified(bits, D, Rr, dm, rr)
        if self.q_learn:
            e = min(e, certified(bits, D, Rr, dm * self.q_learn, self.fewer))
            if self.fewer > rr or certified(bits, D, Rr, dm * self.q_learn, self.fewer) < k:
                P.append("learning: number of scalar rounds with the learnt root")
        if bits != n.bit_length() or e != int(rec["exponent"]) or e < k or Rr < 1:
            P.append("printed exponent %s, Theorem gives %d (target %d)" % (rec["exponent"], e, k))
        # the long exponent of the round as the program set it
        E = int(rec["E"])
        if self.ta:
            want = n // (self.em * self.ep)
        else:
            want = (n - 1) // self.em
            if self.J2:
                want >>= 1
            if self.q_learn:
                if want % self.q_learn:
                    P.append("the learning prime does not divide the cofactor")
                want //= self.q_learn
        if E != want:
            P.append("long exponent E")
        if self.q_learn:
            q = self.q_learn
            if q == 2 or q > 47 or vq(n - 1, q) != 1 or any(X.q == q for X in self.sa) or self.ta or self.J2:
                P.append("learning prime outside the hypotheses of Section 7")

    def index(self, X):
        """all powers of the anchor h (brute force, built when first needed): element -> exponent"""
        if X._index is None:
            n, R, h = self.n, self.R, X.h
            X._index = {}
            cur = (1, 0) if X.side else 1
            for x in range(X.q ** X.kap):
                X._index.setdefault(cur, x)
                cur = R.mul(cur, h) if X.side else cur * h % n
        return X._index

    # ---- membership by definition
    def _scalar_ok(self, X, base, ring_round):
        n, q = self.n, X.q
        if X.gap == 0:
            x = self.index(X).get(pow(base, (n - 1) // q ** X.kap, n))
            return x is not None and not (ring_round and q == 2 and x % 2 == 0)
        y = pow(base, (n - 1) // q ** (X.v + X.gap), n)
        core = lifted_core(lambda t: pow(t, q, n), lambda t: t == 1, self.index(X).get, X.v, X.gap, y)
        ok = bool(lifted_verdict(core, q, 0))
        if ok:
            self.heights.append(("scalar", core[0]))
        return ok

    def _torus_ok(self, X, u):
        n, q, R = self.n, X.q, self.R
        if X.gap == 0:
            x = self.index(X).get(R.pow(u, (n + 1) // q ** X.kap))
            return x is not None and not (q == 2 and x % 2 == 0)
        y = R.pow(u, (n + 1) // q ** (X.v + X.gap))
        core = lifted_core(lambda t: R.pow(t, q), lambda t: t == (1, 0), self.index(X).get, X.v, X.gap, y)
        ok = bool(lifted_verdict(core, q, 0))
        if ok:
            self.heights.append(("torus", core[0]))
        return ok

    def ring(self, z):
        """the ring round for z: 'ok' or the first failing group of conditions, in the
        order Frobenius, scalar projections (conditions 2, 3), 3+, torus (4, 5)"""
        R, n = self.R, self.n
        self.heights = []  # (side, height l) of the accepted projections at anchors of partial order
        N = R.norm(z)
        if gcd(N, n) != 1:
            return "nonunit"
        if R.pow(z, n) != R.conj(z):
            return "frobenius"
        for X in self.sa:
            if not self._scalar_ok(X, N, True):
                return "scalar"
        if self.J2 and R.pow(z, self.m) not in self.Godd:
            return "joint"
        if self.ta:
            u = R.rot(z)
            for X in self.ta:
                if not self._torus_ok(X, u):
                    return "torus"
        return "ok"

    def learnt(self, z):
        """Section 7 after an accepted first round: (class, root)"""
        n, q = self.n, self.q_learn
        gamma = pow(self.R.norm(z), (n - 1) // q, n)
        if gamma == 1:
            return 0, gamma
        if pow(gamma, q, n) != 1 or gcd(gamma - 1, n) != 1:
            return -1, gamma
        return 1, gamma

    def scalar(self, b, root=None):
        """the scalar round for b (with the learnt root as one more anchor of order q)"""
        n = self.n
        self.heights = []
        for X in self.sa:
            if not self._scalar_ok(X, b, False):
                return 0
        if root is not None:
            q = self.q_learn
            y = pow(b, (n - 1) // q, n)
            if y not in set(pow(root, x, n) for x in range(q)):
                return 0
        return 1


# ---------------------------------------------------------------- elements of H

def local_H(n, c, p, rng):
    """a generator of H_p = {z in (F_p[X]/(X^2-c))^*: z^n = conj(z)} and its order"""
    x = chi(c, p)
    R = Ring(p, c)
    assert x != 0
    if x == -1:
        d = gcd(n - p, p * p - 1)
        fac = prime_divisors(d)
        while True:
            r = (rng.randrange(p), rng.randrange(p))
            if r == (0, 0):
                continue
            w = R.pow(r, (p * p - 1) // d)
            if all(R.pow(w, d // l) != (1, 0) for l in fac):
                break
    else:
        d = gcd(n * n - 1, p - 1)
        fac = prime_divisors(d)
        s = sqrt_mod(c, p)
        while True:
            z1 = pow(rng.randrange(1, p), (p - 1) // d, p)
            if all(pow(z1, d // l, p) != 1 for l in fac):
                break
        z2 = pow(z1, n, p)
        w = ((z1 + z2) * pow(2, -1, p) % p, (z1 - z2) * pow(2 * s, -1, p) % p)
    assert R.pow(w, n) == R.conj(w) and R.pow(w, d) == (1, 0)
    return w, d


def H_order(n, c, p):
    """|H_p| for a prime p exactly dividing n (PROOF.md, Lemma 4: the local counts)"""
    return gcd(n - p, p * p - 1) if chi(c, p) == -1 else gcd(n * n - 1, p - 1)


def random_H(n, c, p, rng, cofactor=1):
    """a uniform element of H_p raised to `cofactor` (no factorization of |H_p| needed)"""
    x = chi(c, p)
    R = Ring(p, c)
    assert x != 0
    if x == -1:
        d = gcd(n - p, p * p - 1)
        while True:
            r = (rng.randrange(p), rng.randrange(p))
            if r != (0, 0):
                break
        return R.pow(r, (p * p - 1) // d * cofactor)
    d = gcd(n * n - 1, p - 1)
    s = sqrt_mod(c, p)
    z1 = pow(rng.randrange(1, p), (p - 1) // d * cofactor, p)
    z2 = pow(z1, n, p)
    return ((z1 + z2) * pow(2, -1, p) % p, (z1 - z2) * pow(2 * s, -1, p) % p)
