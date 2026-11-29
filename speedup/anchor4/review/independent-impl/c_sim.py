#!/usr/bin/env python3
"""
c_sim.py -- line-exact prediction of `a4 -v --seeded --no-sqft3 ...`.

With --seeded the C program draws its coins from SplitMix64 (state 0x243F6A8885A308D3,
never reset between inputs).  This module replays that stream and decides every round
with the predicates of a4_indep.py (written from PROOF.md), for the plan predicted by
c_planner_port.py.  The result is the exact expected verdict, exponent, plan and why=
string of every output line, so the C program and the independent implementation are
compared coin by coin instead of statistically.

Written after Step A; the coin order and the why= strings were read from a4.c.
"""
import math
import a4_indep as A
import c_planner_port as P

M64 = (1 << 64) - 1


class SplitMix64:
    def __init__(self, s=0x243F6A8885A308D3):
        self.s = s

    def next(self):
        self.s = (self.s + 0x9E3779B97F4A7C15) & M64
        z = self.s
        z = ((z ^ (z >> 30)) * 0xBF58476D1CE4E5B9) & M64
        z = ((z ^ (z >> 27)) * 0x94D049BB133111EB) & M64
        return z ^ (z >> 31)


def c_uniform(rng, n, lo):
    """a4_uniform: uniform in [lo, n) by rejection on bit strings (low limb first)."""
    bl = n.bit_length()
    k = (bl + 63) // 64
    topbits = bl - 64 * (k - 1)
    mask_top = (1 << topbits) - 1
    while True:
        r = 0
        for i in range(k):
            x = rng.next()
            if i == k - 1:
                x &= mask_top
            r |= x << (64 * i)
        if r >= n:
            continue
        if lo and r == 0:
            continue
        return r


class RoundEngine:
    """The round predicates of a4_indep for one plan, with value sets cached."""

    SET_LIMIT = 1 << 13

    def __init__(self, n, c, plan):
        self.n, self.c, self.plan = n, c, plan
        self.ring = A.QuadRing(n, c)
        self.smul = lambda x, y: x * y % n
        self.m_ring, self.m_scal, self.p_ring = [], [], []
        for q, k, h in plan.minus:
            e = (n - 1) // q ** k
            if q ** k <= self.SET_LIMIT:
                allv, oddv, acc = set(), set(), 1 % n
                for j in range(q ** k):
                    allv.add(acc)
                    if j % 2 == 1:
                        oddv.add(acc)
                    acc = acc * h % n
                self.m_ring.append((e, q, k, h, oddv if q == 2 else allv))
                self.m_scal.append((e, q, k, h, allv))
            else:
                self.m_ring.append((e, q, k, h, None))
                self.m_scal.append((e, q, k, h, None))
        for q, k, h in plan.plus:
            e = (n + 1) // q ** k
            if q ** k <= self.SET_LIMIT:
                vals, acc = set(), self.ring.one
                for j in range(q ** k):
                    if q != 2 or j % 2 == 1:
                        vals.add(acc)
                    acc = self.ring.mul(acc, h)
                self.p_ring.append((e, q, k, h, vals))
            else:
                self.p_ring.append((e, q, k, h, None))

    def ring_stage(self, z):
        """None = round accepts; otherwise the name of the failing check."""
        n, ring = self.n, self.ring
        Nz = ring.norm(z)
        if ring.pow(z, n) != ring.conj(z):
            return "ring round: Frobenius"
        for e, q, k, h, vals in self.m_ring:
            y = pow(Nz, e, n)
            if vals is not None:
                if y not in vals:
                    return "ring round: scalar membership"
            else:
                j = A.dlog_prime_power(y, h, q, k, self.smul, 1 % n)
                if j is None or (q == 2 and j % 2 == 0):
                    return "ring round: scalar membership"
        if self.p_ring:
            try:
                wz = ring.conj_over(z)
            except ValueError:
                return "ring round: non-unit"
            for e, q, k, h, vals in self.p_ring:
                y = ring.pow(wz, e)
                if vals is not None:
                    if y not in vals:
                        return "ring round: torus membership"
                else:
                    j = A.dlog_prime_power(y, h, q, k, ring.mul, ring.one)
                    if j is None or (q == 2 and j % 2 == 0):
                        return "ring round: torus membership"
        return None

    def scalar_stage(self, b):
        n = self.n
        for e, q, k, h, vals in self.m_scal:
            y = pow(b, e, n)
            if vals is not None:
                if y not in vals:
                    return "scalar round"
            elif A.dlog_prime_power(y, h, q, k, self.smul, 1 % n) is None:
                return "scalar round"
        return None


def mr_c(rng, n, rounds):
    """a4.c's mr_rounds with coins from the seeded stream."""
    m = n - 1
    s = 0
    while m % 2 == 0:
        m //= 2
        s += 1
    for _ in range(rounds):
        b = c_uniform(rng, n, 1)
        x = pow(b, m, n)
        if x == 1 or x == n - 1:
            continue
        ok = False
        for _j in range(1, s):
            x = x * x % n
            if x == n - 1:
                ok = True
                break
            if x == 1:
                break
        if not ok:
            return False
    return True


class Simulator:
    def __init__(self, K, mode, no_trial=True, bound=None):
        self.K, self.mode, self.no_trial, self.bound = K, mode, no_trial, bound
        self.rng = SplitMix64()
        self.cache = {}

    def prepare(self, n):
        if n not in self.cache:
            cp = P.c_plan(n, self.K, self.mode, no_sqft3=True, bound=self.bound, no_trial=self.no_trial)
            eng = None
            if cp["stage"] == "rounds":
                eng = RoundEngine(n, cp["c"], P.plan_object(n, cp))
            if len(self.cache) > 200000:
                self.cache.clear()
            self.cache[n] = (cp, eng)
        return self.cache[n]

    def decide(self, n):
        """Expected (verdict, E, why, fallback, ring, scalar, cp) for the next input n."""
        K = self.K
        if n < 2:
            return ("composite", None, "n < 2", 0, 0, 0, None)
        if n == 2:
            return ("prime", None, "trial", 0, 0, 0, None)
        if n % 2 == 0:
            return ("composite", None, "even", 0, 0, 0, None)
        cp, eng = self.prepare(n)
        st = cp["stage"]
        if st == "trial-prime":
            return ("prime", None, "trial", 0, 0, 0, cp)
        if st == "trial-composite":
            return ("composite", None, "trial", 0, 0, 0, cp)
        if st == "square":
            return ("composite", None, "square", 0, 0, 0, cp)
        if st == "mr-noresidue":
            rr = (K + 1) // 2
            ok = mr_c(self.rng, n, rr)
            fb = 0 if P.VERSION == "2030" else 1
            return ("probable-prime" if ok else "composite", 2 * rr, "miller-rabin (no small non-residue)", fb, 0, rr if fb else 0, cp)
        if st == "fallback":
            rr = (K + 1) // 2
            ok = mr_c(self.rng, n, rr)
            return ("probable-prime" if ok else "composite", 2 * rr, "miller-rabin (anchors too small)", 1, 0, rr, cp)
        if st == "reject":
            return ("composite", None, cp["why"], 0, 0, 0, cp)
        # the random rounds
        c = cp["c"]
        R, r = cp["R"], cp["r"]
        for _ in range(R):
            while True:
                x = c_uniform(self.rng, n, 0)
                y = c_uniform(self.rng, n, 0)
                if x == 0 and y == 0:
                    continue
                j = A.jacobi((x * x - c * y * y) % n, n)
                if j != 1:
                    break
            if j == 0:
                return ("composite", None, "ring round: non-unit", 0, R, r, cp)
            why = eng.ring_stage((x, y))
            if why is not None:
                return ("composite", None, why, 0, R, r, cp)
        for _ in range(r):
            b = c_uniform(self.rng, n, 1)
            why = eng.scalar_stage(b)
            if why is not None:
                return ("composite", None, why, 0, R, r, cp)
        return ("probable-prime", cp["E"], "-", 0, R, r, cp)


def expected_fields(res):
    """the fields of the C line that the simulator predicts, as a comparable tuple"""
    verdict, E, why, fallback, R, r, cp = res
    return (verdict, E if verdict == "probable-prime" else None, why, fallback)
