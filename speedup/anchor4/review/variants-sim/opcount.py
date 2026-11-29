#!/usr/bin/env python3
"""Operation counts of a4.c as a function of the plan, derived from the source.

Three kinds of counted operations:
   ms  modular multiplications of residues   (mmul with distinct operands, counter cnt_mul)
   sq  modular squarings of residues         (mmul with equal operands, counter cnt_sqr)
   mr  multiplications inside ring operations (r_sqr = 2, r_mul = 3; also counter cnt_mul)
and the uncounted O(k^2) helpers: Jacobi symbols of full-size numbers and modular inverses.

Counts that depend on the coins (digits of the discrete logarithms, number of samples) are
expectations.  validate_ops.py compares mul = ms + mr and sqr = sq per phase with the counters
of the instrumented binary.
"""
import math
from functools import lru_cache

A4_LINEAR_MAX = 48


def bl(x):
    return x.bit_length()


def pc(x):
    return bin(x).count("1")


def window_width(bits):
    if bits <= 128:
        return 4
    if bits <= 400:
        return 5
    if bits <= 1200:
        return 6
    if bits <= 3500:
        return 7
    return 8


class Ops:
    """ms, sq, mr: see the module text.  jac, inv: full-size Jacobi symbols and inverses.
    rf: products with the fixed element t + X (r_mul_fixed); sm: products of a residue with the
    small base in the fixed scalar chain (mod_dbl for base 2, mod_mul_small otherwise).  The last
    two cost no counted multiplication; they are kept as regressors of the time model."""
    FIELDS = ("ms", "sq", "mr", "jac", "inv", "rf", "sm")
    __slots__ = FIELDS

    def __init__(self, ms=0.0, sq=0.0, mr=0.0, jac=0.0, inv=0.0, rf=0.0, sm=0.0):
        self.ms, self.sq, self.mr, self.jac, self.inv, self.rf, self.sm = ms, sq, mr, jac, inv, rf, sm

    def __iadd__(self, o):
        for f in Ops.FIELDS:
            setattr(self, f, getattr(self, f) + getattr(o, f))
        return self

    def __add__(self, o):
        r = Ops(*[getattr(self, f) for f in Ops.FIELDS])
        r += o
        return r

    def scaled(self, k):
        return Ops(*[getattr(self, f) * k for f in Ops.FIELDS])

    @property
    def mul(self):
        return self.ms + self.mr

    def __repr__(self):
        return "Ops(" + ", ".join(f"{f}={getattr(self, f):.1f}" for f in Ops.FIELDS) + ")"


# ---- elementary powers

def pow_u64(e):
    """m_pow_u64: residues."""
    if e == 0:
        return Ops()
    return Ops(ms=pc(e) - 1, sq=bl(e) - 1)


def rpow_bin(e):
    """r_pow_u64 / r_pow_bin: ring elements."""
    if e == 0:
        return Ops()
    return Ops(mr=2 * (bl(e) - 1) + 3 * (pc(e) - 1))


def rpow_fixed(e):
    """r_pow_fixed: squarings only (the product with t + X costs no multiplication)."""
    if e == 0:
        return Ops()
    return Ops(mr=2 * (bl(e) - 1), rf=pc(e) - 1)


def _window_scan(e, w):
    """(squaring steps, table products) of the left-to-right sliding window on exponent e."""
    L = bl(e)
    if w > L:
        w = L
    bit = L - 1
    started = False
    sqs = muls = 0
    while bit >= 0:
        if not (e >> bit) & 1:
            sqs += 1          # only reached after the start (top bit is one)
            bit -= 1
            continue
        lo = max(bit - w + 1, 0)
        while not (e >> lo) & 1:
            lo += 1
        if started:
            sqs += bit - lo + 1
            muls += 1
        else:
            started = True
        bit = lo - 1
    return sqs, muls, w


def pow_window(e):
    """m_pow_window (scalar round, Miller-Rabin): table + scan."""
    if e == 0:
        return Ops()
    w = window_width(bl(e))
    sqs, muls, w = _window_scan(e, w)
    count = 1 << (w - 1)
    o = Ops(ms=muls, sq=sqs)
    if count > 1:
        o.sq += 1
        o.ms += count - 1
    return o


def rpow_window(e):
    """ring round: table of odd powers + r_pow_window."""
    if e == 0:
        return Ops()
    w = window_width(bl(e))
    sqs, muls, w = _window_scan(e, w)
    ntab = 1 << (w - 1)
    o = Ops(mr=2 * sqs + 3 * muls)
    if ntab > 1:
        o.mr += 2 + 3 * (ntab - 1)
    return o


def miller_rabin(n):
    """One round of mr_rounds on a prime n (expected): to_form + window power of (n-1)/2^s."""
    m = n - 1
    s = (m & -m).bit_length() - 1
    m >>= s
    o = pow_window(m)
    o.ms += 1                      # to_form
    # x = b^m is +-1 with probability 2/2^s; otherwise expected extra squarings < 2: negligible for
    # s = 1, counted as the mean number of squarings until -1 appears
    if s > 1:
        # order of x is 2^j, j uniform-ish: j = 0 or 1 -> no squaring; j >= 2 -> j - 1 squarings
        exp_sq = sum((j - 1) * (2 ** (j - 1)) for j in range(2, s + 1)) / (2 ** s)
        o.sq += exp_sq
    return o


# ---- component trees

def _tree_depths(n):
    """number of internal nodes above each leaf of the index tree used by s_components"""
    depth = [0] * n

    def rec(lo, hi):
        if hi - lo <= 1:
            return
        for j in range(lo, hi):
            depth[j] += 1
        mid = (lo + hi) // 2
        rec(lo, mid)
        rec(mid, hi)
    rec(0, n)
    return depth


def components(exps, ring):
    """s_components / t_components for the exponent list exps."""
    o = Ops()
    for e, d in zip(exps, _tree_depths(len(exps))):
        if d:
            o += (rpow_bin(e) if ring else pow_u64(e)).scaled(d)
    return o


# ---- discrete logarithms

def baby_T(q, uses, kap):
    if q <= A4_LINEAR_MAX:
        return q
    T = int(math.sqrt(0.5 * q * uses * kap)) + 1
    return min(T, q)


@lru_cache(maxsize=None)
def _digit_stats(q, T):
    """for c uniform in [0, q): E[floor(c/T)], E[sq of pow c], E[ms of pow c], P[c != 0]"""
    giant = sum(c // T for c in range(q)) / q if q > A4_LINEAR_MAX else 0.0
    if q <= 4096:
        esq = sum(bl(c) - 1 for c in range(1, q)) / q
        ems = sum(pc(c) - 1 for c in range(1, q)) / q
    else:
        # closed forms are not needed: sample the range evenly
        step = max(1, q // 4096)
        cs = range(1, q, step)
        esq = sum(bl(c) - 1 for c in cs) / len(cs) * (1 - 1 / q)
        ems = sum(pc(c) - 1 for c in cs) / len(cs) * (1 - 1 / q)
    return giant, esq, ems, 1 - 1 / q


def anchor_tables(q, v, kap, uses, ring):
    """anchor_build: (Ops, baby steps T)."""
    Q = q ** kap
    T = baby_T(q, uses, kap)
    o = Ops()
    powq = rpow_bin(q) if ring else pow_u64(q)
    o += powq.scaled(v - kap)                 # h
    if not ring:
        o += pow_u64(Q - 1)                   # hinv[0]
    o += powq.scaled(kap - 1)                 # hinv[1..]
    o += powq.scaled(kap - 1)                 # h1
    if ring:
        o.mr += 3 * (T - 1)
    else:
        o.ms += T - 1
    if q > A4_LINEAR_MAX:
        o += rpow_bin(T) if ring else pow_u64(q - T)
    return o, T


def member(q, kap, T, ring, primitive=False):
    """s_member / t_member, expected counts for a uniform element of the cyclic group of order q^kap
    (with primitive: the lowest digit is uniform among the nonzero ones, q = 2 only).
    Returns (Ops without giant steps, expected giant-step multiplications)."""
    giant, esq, ems, pnz = _digit_stats(q, T)
    o = Ops()
    g = 0.0
    powq = rpow_bin(q) if ring else pow_u64(q)
    for i in range(kap):
        o += powq.scaled(kap - 1 - i)
        g += giant
        if primitive and i == 0 and q == 2:
            # digit is 1: power by 1 costs nothing, one product
            if ring:
                o.mr += 3
            else:
                o.ms += 1
            continue
        if ring:
            # r_pow_u64(hinv, c): 2 (bl-1) + 3 (pc-1), then r_mul
            o.mr += 2 * esq + 3 * ems + 3 * pnz
        else:
            o.sq += esq
            o.ms += ems + pnz
    return o, g * (3 if ring else 1)


# ---- phases

def chain_scalar(n, F):
    e = (n - 1) // F
    return Ops(sq=bl(e) - 1, sm=pc(e))


def chain_ring(n, F, Fp):
    t1 = F * Fp
    E0, rho = divmod(n, t1)
    o = rpow_fixed(E0)
    o += rpow_bin(Fp)
    o += rpow_fixed((rho - 1) // F)
    o.mr += 3
    o += rpow_bin(F)
    o += rpow_fixed((rho + 1) // Fp)
    o.mr += 3
    o += rpow_bin(F)
    o.rf += 1
    o.ms += 1                      # to_form of t
    o.sq += 4                      # two norms
    o.inv += 1
    o.ms += 1 + 2                  # to_form of the inverse, r_scal
    o.mr += 2                      # conj(B)^2
    return o


def chain_torus(n, Fp):
    o = rpow_fixed((n + 1) // Fp)
    o.sq += 2
    o.inv += 1
    o.ms += 1 + 2
    o.mr += 2
    return o


def anchors_scalar(hm, usem_kept):
    """components of w and the order checks (phase scomp)"""
    o = components([q ** v for q, v in hm], False)
    for (q, v), kept in zip(hm, usem_kept):
        o += pow_u64(q).scaled(v)
        if q != 2 and kept:
            o.ms += 1
    o.jac += 1                     # gcd(prod(x - 1), n): a full-size gcd, charged like a Jacobi symbol
    return o


def anchors_torus(hp, usep_kept):
    o = components([q ** v for q, v in hp], True)
    for (q, v), kept in zip(hp, usep_kept):
        o += rpow_bin(q).scaled(v)
        if q != 2 and kept:
            o.ms += 1
    o.jac += 1
    return o


def membership(anchors, uses, ring, primitive2):
    """scalar_membership / torus part of a ring round for one element.
    anchors: list of (q, v, kap) in use.  Returns (Ops, giant-step multiplications)."""
    if not anchors:
        return Ops(), 0.0
    o = components([q ** kap for q, _v, kap in anchors], ring)
    g = 0.0
    for q, _v, kap in anchors:
        T = baby_T(q, uses, kap)
        mo, mg = member(q, kap, T, ring, primitive2 and q == 2)
        o += mo
        g += mg
    return o, g


def tables(sa, ta, R, r, rT=0):
    """membership tables of all anchors in use: (Ops, baby steps scalar, baby steps torus)."""
    o = Ops()
    bs = bt = 0
    for q, v, kap in sa:
        t, T = anchor_tables(q, v, kap, R + r, False)
        o += t
        bs += T - 1
    for q, v, kap in ta:
        t, T = anchor_tables(q, v, kap, R + rT, True)
        o += t
        bt += T - 1
    return o, bs, bt


def ring_round(n, sa, ta, dm, dp, R, r, rT=0):
    """one ring round (expected).  Returns (Ops, giant-step mults scalar, giant-step mults torus)."""
    o = Ops()
    # sampling: two tries expected, each 2 to_form + norm + Jacobi symbol
    o.ms += 4
    o.sq += 4
    o.jac += 2
    if not ta:
        E = (n - 1) // dm
        o += rpow_window(E)
    else:
        t1 = dm * dp
        E, rho = divmod(n, t1)
        o += rpow_window(E)
        o += rpow_bin(dp)
        o += rpow_bin((rho - 1) // dm)
        o.mr += 3
        o += rpow_bin(dm)
        o += rpow_bin((rho + 1) // dp)
        o.mr += 3
    o += rpow_bin(dm)              # Frobenius check A^dm
    o.mr += 3
    o.sq += 2                      # norm of A
    so, sg = membership(sa, R + r, False, True)
    o += so
    tg = 0.0
    if ta:
        o.sq += 2
        o.inv += 1
        o.ms += 1 + 2
        o.mr += 2
        to, tg = membership(ta, R + rT, True, True)
        o += to
    return o, sg, tg


def scalar_round(n, sa, dm, R, r):
    o = pow_window((n - 1) // dm)
    o.ms += 1
    so, sg = membership(sa, R + r, False, False)
    o += so
    return o, sg


def torus_round_extra(ta, R, rT):
    """V3 (hypothetical): membership part of a torus-only round, on top of its long power."""
    to, tg = membership(ta, R + rT, True, False)
    return to, tg
