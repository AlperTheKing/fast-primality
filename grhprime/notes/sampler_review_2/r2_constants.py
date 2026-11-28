#!/usr/bin/env python3
"""
Referee 2, script 1: independent recomputation of every constant of
notes/sampler_bound_A.md and notes/sampler_bound_B.md, and of both tables for T = 2^64.

Written from the statements in the two notes only (formulas retyped by hand); no code of the
two check scripts is imported or copied.  mpmath, 50 digits.  Integrals are evaluated by
direct quadrature in the variable t = log u (not through li), and then compared with the
closed forms of the notes.

Run:  python3 r2_constants.py        (about 1 to 3 minutes on a loaded machine)
"""
import sys, time
import mpmath as mp

mp.mp.dps = 50
t0 = time.time()
FAIL = []

def chk(name, cond):
    print("      [%s] %s" % ("ok" if cond else "FAIL", name))
    if not cond:
        FAIL.append(name)

def f(x, n=12):
    return mp.nstr(x, n)

log, sqrt, pi = mp.log, mp.sqrt, mp.pi
l2 = log(2)

def mzz(s):
    """-zeta'(s)/zeta(s), three ways"""
    a = -mp.zeta(s, derivative=1) / mp.zeta(s)
    b = -mp.diff(lambda x: mp.log(mp.zeta(x)), s)
    return a, b

def mzz_primes(s, X=2000000):
    """sum_p log p/(p^s-1) for p <= X plus the tail  int_X^oo x^{-s} dx  (PNT), few digits only"""
    import numpy as np
    sv = np.ones(X + 1, dtype=bool); sv[:2] = False
    for i in range(2, int(X ** 0.5) + 1):
        if sv[i]:
            sv[i * i::i] = False
    p = np.nonzero(sv)[0].astype(np.float64)
    ss = float(s)
    return float(np.sum(np.log(p) / (p ** ss - 1.0))) + X ** (1 - ss) / (ss - 1)

print("=" * 100)
print("PART 1. constants of derivation A")
s0 = (1 + sqrt(3)) / 2
ell0, ell0b = mzz(s0)
ell, ellb = mzz(mp.mpf(2))
print("   sigma_0 = %s   (note: 1.3660254038)" % f(s0, 15))
print("   ell_0 = -zeta'/zeta(sigma_0) = %s  (2nd method %s; prime sum %0.5f)   (note: 2.2172075405)"
      % (f(ell0, 15), f(ell0b, 15), mzz_primes(s0)))
print("   ell   = -zeta'/zeta(2)       = %s  (2nd method %s; prime sum %0.7f)   (note: 0.5699609931)"
      % (f(ell, 15), f(ellb, 15), mzz_primes(2)))
chk("ell_0 two methods agree", abs(ell0 - ell0b) < mp.mpf(10) ** -30)
chk("ell_0 = 2.2172075405 (10 digits)", abs(ell0 - mp.mpf("2.2172075405")) < 1e-10)
chk("ell = 0.5699609931 (10 digits)", abs(ell - mp.mpf("0.5699609931")) < 1e-10)
psi_e = mp.digamma(s0 / 2)
psi_o = mp.digamma((s0 + 1) / 2)
print("   digamma(sigma_0/2) = %s (note -1.2691165)   digamma((sigma_0+1)/2) = %s (note -0.3107852)   log pi = %s"
      % (f(psi_e, 10), f(psi_o, 10), f(log(pi), 10)))
c0 = (2 / sqrt(3)) * (-log(pi) / 2 + psi_e / 2 + ell0)
c1 = (2 / sqrt(3)) * (-log(pi) / 2 + psi_o / 2 + ell0)
print("   c_0 = %s (note 1.1665759)   c_1 = %s (note 1.7198688; Lemma uses 1.7199)" % (f(c0, 10), f(c1, 10)))
chk("c_0 <= 1.1665759 + 1e-7 and c_1 <= 1.7198688 + 1e-7 <= 1.7199",
    c0 < mp.mpf("1.1665760") and c1 < mp.mpf("1.7198689") and c1 < mp.mpf("1.7199"))
# kernel comparison of Proposition 7:  1/|rho(rho+1)| <= 1/(3/4+g^2) : sup of ratio
import numpy as np
gg = np.linspace(0, 200, 2000001)
ratio = (0.75 + gg ** 2) / np.sqrt((0.25 + gg ** 2) * (2.25 + gg ** 2))
print("   sup_gamma (3/4+g^2)/|rho(rho+1)| on a grid = %.12f  (claimed <= 1, equality at 0)" % ratio.max())
chk("kernel comparison of Prop. 7", ratio.max() <= 1 + 1e-15)
# density constants quoted in A (remark ii) and B (remark after Cor 5.3)
dens2 = mp.quad(lambda g: 1 / sqrt((mp.mpf(1) / 4 + g * g) * (mp.mpf(9) / 4 + g * g)), [0, 1, 10, 100, mp.inf]) / pi
dens3 = mp.quad(lambda g: 1 / sqrt((mp.mpf(1) / 4 + g * g) * (mp.mpf(9) / 4 + g * g) * (mp.mpf(25) / 4 + g * g)),
                [0, 1, 10, 100, mp.inf]) / pi
print("   (1/2pi) int dg/|rho(rho+1)| = %s (A: 0.5366 = 1/(2 AGM(1/2,3/2)) = %s)   (1/2pi) int dg/|rho(rho+1)(rho+2)| = %s (B: 0.17599)"
      % (f(dens2, 8), f(1 / (2 * mp.agm(mp.mpf(1) / 2, mp.mpf(3) / 2)), 8), f(dens3, 8)))
# boundary constants of 4.7
PhiC2_C = 2 * sqrt(2) + 3
PhiC2_0 = 3 * l2 + 1 + ell
dPhiC2_C = mp.mpf(3) / 2 * sqrt(2) + 2
dPhiC2_0 = l2 + 2 + ell
bC = 3 * (PhiC2_C / (2 * l2 ** 2) + dPhiC2_C / l2)
b0 = 3 * (PhiC2_0 / (2 * l2 ** 2) + dPhiC2_0 / l2)
print("   boundary at u=2: coefficient of C T^2 = %s (note 36.03409)   constant = %s (note 25.51664)   -3 log log 2 = %s (note 1.09954)"
      % (f(bC, 10), f(b0, 10), f(-3 * log(log(2)), 10)))
chk("36.03409 and 25.51664 are upper roundings", bC < mp.mpf("36.03409") and b0 < mp.mpf("25.51664"))
# -g'(2) < 3T^2/(2 log^2 2): coefficients
print("   -g'(2) = 3T^2/(2 log^2 2) + (%s) T + (%s)   (note: -6.953 T - 1.867)"
      % (f(6 / l2 - 15 / (2 * l2 ** 2), 6), f(-15 / l2 + 19 / (2 * l2 ** 2), 6)))
# the two small terms for T >= 2^16
Tm = mp.mpf(2) ** 16; Lm = log(Tm)
e1 = (6 / Lm) * (Tm ** mp.mpf(1.5) + 2 * Tm) / Tm ** 2
e2 = (Tm + (6 / Lm) * (Tm * Lm + (1 + ell) * Tm + l2)) / Tm ** 2
print("   at T=2^16: (6/L)(T^1.5+2T)/T^2 = %s (note <= 0.00213);  [T+(6/L)(TL+(1+ell)T+log2)]/T^2 = %s (note <= 0.00013); both decrease in T"
      % (f(e1, 6), f(e2, 6)))
chk("36.04 >= 36.03409+0.00213 and 26.62 >= 25.51664+0.00013+1.09954",
    bC + e1 <= mp.mpf("36.04") and b0 + e2 - 3 * log(log(2)) <= mp.mpf("26.62"))

def A_quantities(T, verbose=True):
    """I(T), Z0(T), I0(T) by direct quadrature in t = log u, and by the li closed forms of the note"""
    T = mp.mpf(T); L = log(T)
    W = lambda u: 3 * (T - u) ** 2 - 3 * (T - u) + 1
    def cuts(lo, hi):
        pts = [lo]
        k = mp.ceil(lo + mp.mpf("0.001"))
        while k < hi:
            pts.append(k); k += 1
        pts.append(hi)
        return pts
    I_q = mp.quad(lambda t: mp.exp(t / 2) * W(mp.exp(t)) / t, cuts(log(2), L))
    I0_q = mp.quad(lambda t: W(mp.exp(t)) / t, cuts(log(2), L))
    Z0_q = mp.quad(lambda t: (mp.exp(t) / t - 1) * (6 * (T - mp.exp(t)) - 3) * mp.exp(t), cuts(log(17), log(T - 1)))
    Ei = mp.ei
    li_d = lambda y, x: Ei(log(y)) - Ei(log(x))      # li(y)-li(x)
    I_c = (3 * li_d(T ** mp.mpf(2.5), mp.mpf(2) ** mp.mpf(2.5)) - (6 * T - 3) * li_d(T ** mp.mpf(1.5), mp.mpf(2) ** mp.mpf(1.5))
           + (3 * T * T - 3 * T + 1) * li_d(sqrt(T), sqrt(2)))
    Z0_c = (6 * T - 3) * li_d((T - 1) ** 2, 289) - 6 * li_d((T - 1) ** 3, 4913) - 3 * (T - 17) * (T - 18)
    return dict(T=T, L=L, I=I_q, I_closed=I_c, Z0=Z0_q, Z0_closed=Z0_c, I0=I0_q)

def A_delta(Q, logq, omega, cq=None):
    T, L = Q["T"], Q["L"]
    P = (mp.mpf("1.25506") * sqrt(T) + mp.mpf("3.76518") * T ** (mp.mpf(1) / 3) * log(L)) / L
    M = mp.mpf(3) / 4 * Q["I"] + mp.mpf("36.05") * T * T
    R = T * T * (3 * P + 3 * log(L) + mp.mpf("29.7"))
    C = (logq / sqrt(3) + mp.mpf("1.7199")) if cq is None else cq
    return (C * M + R + 3 * omega * T * T) / (Q["Z0"] - 3 * omega * T * T)

print("=" * 100)
print("PART 2. derivation A at T = 2^64")
QA = A_quantities(mp.mpf(2) ** 64)
T = QA["T"]; L = QA["L"]
print("   L = %s (note 44.3614195558)" % f(L, 13))
print("   I(T):  quadrature %s   closed form (Ei) %s   rel.diff %s   (note 1.135953230e47)"
      % (f(QA["I"], 12), f(QA["I_closed"], 12), f(abs(QA["I"] / QA["I_closed"] - 1), 3)))
print("   Z0(T): quadrature %s   closed form (Ei) %s   rel.diff %s   (note 1.442361670e56)"
      % (f(QA["Z0"], 12), f(QA["Z0_closed"], 12), f(abs(QA["Z0"] / QA["Z0_closed"] - 1), 3)))
iI = QA["I"] * L / T ** mp.mpf(2.5); iZ = QA["Z0"] * L / T ** 3
print("   I L/T^2.5 = %s (note 3.4479946211)    Z0 L/T^3 = %s (note 1.0193432241)" % (f(iI, 11), f(iZ, 11)))
chk("I and Z0 agree with the note to 9 digits", abs(iI - mp.mpf("3.4479946211")) < 2e-9 and abs(iZ - mp.mpf("1.0193432241")) < 2e-9)
chk("quadrature and closed forms agree to 1e-25", abs(QA["I"] / QA["I_closed"] - 1) < 1e-25 and abs(QA["Z0"] / QA["Z0_closed"] - 1) < 1e-25)
PL = mp.mpf("1.25506") + mp.mpf("3.76518") * T ** (-mp.mpf(1) / 6) * log(L)
print("   P(T) L/sqrt T = %s (note 1.2638444)" % f(PL, 9))
k1 = mp.mpf(3) / 4 * iI + mp.mpf("36.05") * L / sqrt(T)
k2 = 3 * PL + (3 * log(L) + mp.mpf("29.7")) * L / sqrt(T)
print("   M L/T^2.5 = %s (note 2.5859963)    R L/T^2.5 = %s (note 3.7915335)    L/sqrt T = %s (note 1.0329e-8)"
      % (f(k1, 9), f(k2, 9), f(L / sqrt(T), 5)))
aA = (k1 / sqrt(3) + 3 * L / (sqrt(T) * log(3))) / iZ
cA = (mp.mpf("1.7199") * k1 + k2) / iZ
print("   a = %s (note 1.4646938)    c = %s (note 8.0828404)" % (f(aA, 9), f(cA, 9)))
chk("a <= 1.4646939 < 1.465 and c <= 8.0828405 < 8.1", aA < mp.mpf("1.4646939") and cA < mp.mpf("8.0828405"))
print("   composition of c: c_1 part %s (note 4.36), prime-power part %s (note 3.72)"
      % (f(mp.mpf("1.7199") * k1 / iZ, 5), f(3 * PL / iZ, 5)))
# Corollary A for every q >= 3
lq_max = mp.mpf("2.94e9")
shrink = 3 * (lq_max / log(3)) * L / (iZ * T)
print("   3 omega L/(1.0193 T) at log q = 2.94e9: %s (note 1.9e-8);  (2^32-8.1)/1.465 = %s (note: bound > 1 for log q > 2.932e9)"
      % (f(shrink, 4), f((mp.mpf(2) ** 32 - mp.mpf("8.1")) / mp.mpf("1.465"), 10)))
chk("Corollary A: (a log q + c)/(1-shrink) <= 1.465 log q + 8.1 for log q <= 2.94e9",
    aA / (1 - shrink) < mp.mpf("1.465") and cA / (1 - shrink) < mp.mpf("8.1"))
chk("Corollary A: for log q > 2.94e9 the right side exceeds 1", (mp.mpf("1.465") * lq_max + mp.mpf("8.1")) / 2 ** 32 > 1)
print("   table (omega = floor(log q/log 3)):")
print("      %-10s %-16s %-22s %-22s %s" % ("log2 q", "log q", "delta Lemma A (mine)", "(1.465 log q+8.1)/2^32", "note: Lemma A / Corollary"))
noteA = {1024: ("2.439360e-7", "2.439906e-7"), 4096: ("9.700982e-7", "9.703046e-7"), 16384: ("3.874747e-6", "3.875561e-6"),
         65536: ("1.549334e-5", "1.549659e-5"), 131072: ("3.098480e-5", "3.099128e-5"), 2 ** 20: ("2.478653e-4", "2.479171e-4"),
         2 ** 24: ("3.965816e-3", "3.966645e-3")}
okA = True
for b in (1024, 4096, 16384, 65536, 131072, 2 ** 20, 2 ** 24):
    lq = b * l2
    om = mp.floor(lq / log(3))
    d = A_delta(QA, lq, om)
    lin = (mp.mpf("1.465") * lq + mp.mpf("8.1")) / 2 ** 32
    n1, n2 = noteA[b]
    okA &= abs(d / mp.mpf(n1) - 1) < 2e-6 and abs(lin / mp.mpf(n2) - 1) < 2e-6 and d <= lin
    print("      %-10d %-16s %-22s %-22s %s / %s" % (b, f(lq, 10), f(d, 7), f(lin, 7), n1, n2))
chk("table of note A reproduced (rel. 2e-6) and Lemma value <= Corollary value in every row", okA)
def thr_A(target):
    g = lambda lq: A_delta(QA, lq, lq / log(3)) - target      # omega = log q/log 3 (continuous, worst case)
    g2 = lambda lq: A_delta(QA, lq, mp.floor(lq / log(3))) - target
    r = mp.findroot(g, (mp.mpf(target) * 2 ** 32) / mp.mpf("1.465"))
    return r
for target, n_lem, n_cor in ((mp.mpf("4e-4"), "1172926.9", "1172681.8"), (mp.mpf("5e-3"), "14661650.3", "14658585.9")):
    r = thr_A(target)
    rc = (target * 2 ** 32 - mp.mpf("8.1")) / mp.mpf("1.465")
    print("   delta_A < %s: Lemma A up to log q = %s (log2 q = %s) [note %s];  Corollary up to %s (log2 q = %s) [note %s]"
          % (f(target, 2), f(r, 11), f(r / l2, 11), n_lem, f(rc, 11), f(rc / l2, 11), n_cor))
    chk("threshold %s of note A" % f(target, 2), abs(r - mp.mpf(n_lem)) < 1 and abs(rc - mp.mpf(n_cor)) < 0.2)
dA_dom = A_delta(QA, 131072 * l2, mp.floor(131072 * l2 / log(3)))
print("   on the domain log q < 131072 log 2 = %s: delta_A <= %s; Corollary %s; 4e-4/Corollary = %s"
      % (f(131072 * l2, 10), f(dA_dom, 8), f((mp.mpf("1.465") * 131072 * l2 + mp.mpf("8.1")) / 2 ** 32, 8),
         f(mp.mpf("4e-4") / ((mp.mpf("1.465") * 131072 * l2 + mp.mpf("8.1")) / 2 ** 32), 4)))

print("=" * 100)
print("PART 3. constants of derivation B")
cH2 = 1 / (4 * l2 ** 2) + 1 / (2 * l2 ** 3)
cH1 = 1 / (2 * l2 ** 2) + cH2
cH0 = 1 / l2 + 1 / (2 * l2 ** 2) + cH2 / 2
print("   cH2 = %s (note 2.02173259)   cH1 = %s (note 3.06241708)   cH0 = %s (note 3.49424583)" % (f(cH2, 10), f(cH1, 10), f(cH0, 10)))
z54, z54b = mzz(mp.mpf(5) / 4); z32, z32b = mzz(mp.mpf(3) / 2)
print("   |zeta'/zeta|(5/4) = %s (note 3.46665448; prime sum %0.4f)   (3/2) = %s (note 1.50523535; prime sum %0.5f)   (2) = %s (note 0.56996099)"
      % (f(z54, 10), mzz_primes(1.25), f(z32, 10), mzz_primes(1.5), f(ell, 10)))
chk("zeta'/zeta values: two methods agree", abs(z54 - z54b) < mp.mpf(10) ** -30 and abs(z32 - z32b) < mp.mpf(10) ** -30)
def Fa(sig, a):           # F_a(sigma; f) - (1/2) log f
    return -log(pi) / 2 + mp.digamma((sig + a) / 2) / 2 + mzz(sig)[0]
consts = {}
for a in (1, 0):
    A3 = [(mp.mpf(2) / 5 * Fa(mp.mpf(5) / 4, a), mp.mpf(1) / 5), (mp.mpf(8) / 15 * Fa(mp.mpf(3) / 2, a), mp.mpf(4) / 15),
          (mp.mpf(4) / 5 * Fa(mp.mpf(2), a), mp.mpf(2) / 5)]
    A2 = [(mp.mpf(4) / 3 * Fa(mp.mpf(3) / 2, a), mp.mpf(2) / 3), (2 * Fa(mp.mpf(2), a), mp.mpf(1))]
    consts[a] = (A3, A2)
    print("   parity a=%d:  A3 = min{ log f/5 + %s, 4 log f/15 + %s, 2 log f/5 + %s }   A2 = min{ 2 log f/3 + %s, log f + %s }"
          % (a, f(A3[0][0], 9), f(A3[1][0], 9), f(A3[2][0], 9), f(A2[0][0], 9), f(A2[1][0], 9)))
print("      note, a=1: 1.0800173, 0.4368767, 0.0126729 ; 1.0921916, 0.0316821     a=0: 0.8671741, 0.2079680, -0.2328094 ; 0.5199200, -0.5820235")
nb = {1: ("1.0800173", "0.4368767", "0.0126729", "1.0921916", "0.0316821"), 0: ("0.8671741", "0.2079680", "-0.2328094", "0.5199200", "-0.5820235")}
okB = True
for a in (1, 0):
    mine = [consts[a][0][0][0], consts[a][0][1][0], consts[a][0][2][0], consts[a][1][0][0], consts[a][1][1][0]]
    for x, y in zip(mine, nb[a]):
        okB &= (x <= mp.mpf(y) + mp.mpf("1e-10")) and abs(x - mp.mpf(y)) < 1.1e-7
chk("the ten zero-sum constants of note B are upper roundings (7 digits) of mine", okB)
cBDY = 15 * sqrt(2) / 16 * (2 / l2 + 4 / (3 * l2 ** 2) + mp.mpf(32) / 15 * cH2)
c1B = 3 * cH2; c2B = 3 * (cH1 + 2 * cH0); c3B = 3 * cH0 * ell
print("   cBDY = %s (note <= 13.2233)   c1 = %s (<= 6.0652)   c2 = %s (<= 30.1528)   c3 = %s (<= 5.9748)" % (f(cBDY, 10), f(c1B, 10), f(c2B, 10), f(c3B, 10)))
chk("cBDY, c1, c2, c3 below the rounded values of the note",
    cBDY <= mp.mpf("13.2233") and c1B <= mp.mpf("6.0652") and c2B <= mp.mpf("30.1528") and c3B <= mp.mpf("5.9748"))
# Lemma 3.2 inequality H(1)-|H'(1)| = h0 - h2/2
print("   H(1)-|H'(1)| = U^2*(%s) - U*(%s) - %s   (note 0.4318 U^2 - 2.0814 U - 1.4427)"
      % (f(1 / l2 - 1 / (8 * l2 ** 2) - 1 / (4 * l2 ** 3), 5), f(1 / l2 ** 2, 5), f(1 / l2, 5)))
# kernel constants of Lemma 5.2 on a grid + exact check at 0
for (t, kap, order) in ((0.75, 0.4, 3), (1.0, 8 / 15, 3), (1.5, 0.8, 3), (1.0, 4 / 3, 2), (1.5, 2.0, 2)):
    den = np.sqrt((0.25 + gg ** 2) * (2.25 + gg ** 2) * ((6.25 + gg ** 2) if order == 3 else 1.0))
    r = (t * t + gg ** 2) / (t * den)
    print("   sup_gamma (t^2+g^2)/(t |rho(rho+1)%s|), t=%.2f: %.12f   claimed kappa = %.12f" % ("(rho+2)" if order == 3 else "", t, r.max(), kap))
    chk("kappa(t=%.2f, order %d)" % (t, order), r.max() <= kap * (1 + 1e-14))
b0_, b1_, b2_ = mp.mpf(16) / 15, mp.mpf(736) / 225, mp.mpf(50432) / 3375
bq = [mp.quad(lambda v, j=j: v ** -mp.mpf(0.5) * (1 - v) ** 2 * (-log(v)) ** j, [0, mp.mpf(1) / 1000, mp.mpf(1) / 10, 1]) for j in range(3)]
print("   b_0, b_1, b_2 by quadrature: %s %s %s  (note 16/15, 736/225, 50432/3375 = %s %s %s)" % (f(bq[0], 10), f(bq[1], 10), f(bq[2], 10), f(b0_, 10), f(b1_, 10), f(b2_, 10)))
chk("b_j", all(abs(x - y) < 1e-12 for x, y in zip(bq, (b0_, b1_, b2_))))

def B_quantities(T):
    T = mp.mpf(T); lam = log(T); U = T - 2
    h0 = U * U / l2
    h1 = 2 * U / l2 + U * U / (2 * l2 ** 2)
    h2 = 2 / l2 + 2 * U / l2 ** 2 + U * U * cH2
    def cuts(lo, hi):
        pts = [lo]; k = mp.ceil(lo + mp.mpf("0.001"))
        while k < hi:
            pts.append(k); k += 1
        pts.append(hi); return pts
    I1 = mp.quad(lambda t: (T - mp.exp(t)) ** 2 * mp.exp(t / 2) / t, cuts(log(2), lam))
    J = mp.mpf(15) / 16 * (I1 + sqrt(2) * (2 * h0 + mp.mpf(8) / 3 * h1 + mp.mpf(32) / 15 * h2))
    # the definition  J = T^{5/2}/lam + int_2^T x^{5/2} g(x) dx
    def gker(x):
        l = log(x)
        return ((T - x) ** 2 * (1 / (x ** 3 * l ** 2) + 3 / (x ** 3 * l ** 3) + 3 / (x ** 3 * l ** 4))
                + 3 * (T - x) * (1 / (x ** 2 * l ** 2) + 2 / (x ** 2 * l ** 3)) + 3 / (x * l ** 2))
    Jdef = T ** mp.mpf(2.5) / lam + mp.quad(lambda t: mp.exp(mp.mpf(3.5) * t) * gker(mp.exp(t)), cuts(log(2), lam))
    Jstar = (T ** mp.mpf(2.5) / lam * (1 + mp.mpf(46) / (15 * lam) + mp.mpf(6304) / (225 * lam ** 2))
             + 15 / (8 * l2) * T ** mp.mpf(2.25) + mp.mpf("13.2233") * T * T)
    PPstar = T * T * (mp.mpf("1.25506") * sqrt(T) / lam + T ** (mp.mpf(1) / 3) / 3 + T ** mp.mpf(0.25) * log(lam / (3 * l2)))
    Den0 = (T - 2) * (T * T - T - 816) / lam
    return dict(T=T, lam=lam, J=J, Jdef=Jdef, Jstar=Jstar, PPstar=PPstar, Den0=Den0, h=(h0, h1, h2))

A3c = [mp.mpf("1.0800173"), mp.mpf("0.4368767"), mp.mpf("0.0126729")]
A2c = [mp.mpf("1.0921916"), mp.mpf("0.0316821")]
def B_delta(Q, logq, J, PP, omega=None):
    T, lam = Q["T"], Q["lam"]
    A3 = min(logq / 5 + A3c[0], 4 * logq / 15 + A3c[1], 2 * logq / 5 + A3c[2])
    A2 = min(2 * logq / 3 + A2c[0], logq + A2c[1])
    V0 = cH0 * l2 + log(lam / l2)
    om = (1 + logq / log(3)) if omega is None else omega
    num = 6 * A3 * J + 3 * PP + T * T * (mp.mpf("6.0652") * A3 + mp.mpf("30.1528") * A2 + mp.mpf("5.9748") + 3 * V0 + 3 * om + mp.mpf(3) / 4)
    return num / (Q["Den0"] - 3 * om * T * T)

print("=" * 100)
print("PART 4. derivation B at T = 2^64")
QB = B_quantities(mp.mpf(2) ** 64)
T = QB["T"]; lam = QB["lam"]; Munit = T ** mp.mpf(2.5) / lam
print("   J/(T^2.5/lam): (15/16)-form %s   definition %s   (note 1.07749846)   J*/(T^2.5/lam) = %s (note 1.08519748)"
      % (f(QB["J"] / Munit, 11), f(QB["Jdef"] / Munit, 11), f(QB["Jstar"] / Munit, 11)))
chk("two expressions for J agree (1e-25) and J <= J*", abs(QB["J"] / QB["Jdef"] - 1) < 1e-25 and QB["J"] <= QB["Jstar"])
print("   the four parts of J*/(T^2.5/lam): 1 + %s + %s + %s + %s   (note 1 + 0.0691291 + 0.0142371 + 0.0018311 + 1.4e-7)"
      % (f(mp.mpf(46) / (15 * lam), 8), f(mp.mpf(6304) / (225 * lam ** 2), 8), f(15 / (8 * l2) * T ** mp.mpf(2.25) / Munit, 8), f(mp.mpf("13.2233") * T * T / Munit, 3)))
print("   PP*/(T^2.5/lam) = %s (note 1.26622849)    Den0/(T^3/lam) = 1 - %s    V_0 = %s (note <= 6.5810)"
      % (f(QB["PPstar"] / Munit, 10), f(1 - QB["Den0"] / (T ** 3 / lam), 4), f(cH0 * l2 + log(lam / l2), 8)))
Lmax = 2 ** 25 * l2
shr = 3 * (1 + Lmax / log(3)) * lam / T + 4 / T
print("   3(1+Lmax/log 3) lam/T = %s (note 1.53e-10);  total relative loss of the denominator <= %s (note 1.6e-10)" % (f(3 * (1 + Lmax / log(3)) * lam / T, 4), f(shr, 4)))
eps = lam / 2 ** 32
a0 = (mp.mpf(6) / 5 * QB["Jstar"] / Munit + eps * (mp.mpf("6.0652") / 5 + 2 * mp.mpf("30.1528") / 3 + 3 / log(3))) / (1 - mp.mpf("1.6e-10"))
c0B = (6 * A3c[0] * QB["Jstar"] / Munit + 3 * QB["PPstar"] / Munit
       + eps * (mp.mpf("6.0652") * A3c[0] + mp.mpf("30.1528") * A2c[0] + mp.mpf("5.9748") + 3 * (cH0 * l2 + log(lam / l2)) + 3 + mp.mpf(3) / 4)) / (1 - mp.mpf("1.6e-10"))
print("   a_0 = %s (note 1.30223721331)    c_0 = %s (note 10.8308783203)" % (f(a0, 12), f(c0B, 12)))
print("      T^2-terms: contribution to a_0 %s (note 2.5e-7), to c_0 %s (note 7.2e-7)"
      % (f(eps * (mp.mpf("6.0652") / 5 + 2 * mp.mpf("30.1528") / 3 + 3 / log(3)), 3),
         f(eps * (mp.mpf("6.0652") * A3c[0] + mp.mpf("30.1528") * A2c[0] + mp.mpf("5.9748") + 3 * (cH0 * l2 + log(lam / l2)) + 3 + mp.mpf(3) / 4), 3)))
# (my c_0 uses the 7-digit upper roundings 1.0800173 etc. printed in the note, the note's script the
#  unrounded values: 6*1.0852*(1.0800173-1.08001728) = 1.1e-7 explains the difference in the 8th digit)
chk("a_0 <= 1.3023 and c_0 <= 10.9; agreement with the note: a_0 to 1e-9, c_0 to 2e-7", a0 < mp.mpf("1.3023") and c0B < mp.mpf("10.9")
    and abs(a0 - mp.mpf("1.30223721331")) < 1e-9 and abs(c0B - mp.mpf("10.8308783203")) < 2e-7)
print("   table:")
print("      %-10s %-14s %-14s %-14s %-14s %s" % ("log2 q", "log q", "delta_lin", "delta*", "delta_int", "note: lin / * / int"))
noteB = {1024: ("2.177549e-07", "2.177284e-07", "2.161900e-07"), 4096: ("8.634059e-07", "8.633483e-07", "8.572295e-07"),
         16384: ("3.446010e-06", "3.445828e-06", "3.421388e-06"), 65536: ("1.377643e-05", "1.377575e-05", "1.367802e-05"),
         131072: ("2.755032e-05", "2.754897e-05", "2.735353e-05"), 2 ** 20: ("2.203848e-04", "2.203741e-04", "2.188107e-04"),
         2 ** 24: ("3.526118e-03", "3.525948e-03", "3.500933e-03")}
okT = True
for b in (1024, 4096, 16384, 65536, 131072, 2 ** 20, 2 ** 24):
    lq = b * l2
    dl = (mp.mpf("1.3023") * lq + mp.mpf("10.9")) / 2 ** 32
    ds = B_delta(QB, lq, QB["Jstar"], QB["PPstar"])
    di = B_delta(QB, lq, QB["J"], QB["PPstar"])
    n = noteB[b]
    okT &= abs(dl / mp.mpf(n[0]) - 1) < 2e-6 and abs(ds / mp.mpf(n[1]) - 1) < 2e-6 and abs(di / mp.mpf(n[2]) - 1) < 2e-6 and di <= ds <= dl
    print("      %-10d %-14s %-14s %-14s %-14s %s / %s / %s" % (b, f(lq, 10), f(dl, 7), f(ds, 7), f(di, 7), n[0], n[1], n[2]))
chk("table of note B reproduced (rel. 2e-6), and delta_int <= delta* <= delta_lin in every row", okT)
# grid check of Corollary B2
okg = True; worst = 0
for k in range(0, 4001):
    lq = log(3) + (Lmax - log(3)) * k / 4000
    r = B_delta(QB, lq, QB["Jstar"], QB["PPstar"]) / ((mp.mpf("1.3023") * lq + mp.mpf("10.9")) / 2 ** 32)
    worst = max(worst, r); okg &= r <= 1
print("   Corollary B2 on a grid of 4001 values of log q in [log 3, 2^25 log 2]: max delta*/delta_lin = %s" % f(worst, 8))
chk("Corollary B2 on the grid", okg)
for target, nl, ns, ni in ((mp.mpf("4e-4"), "1.319186e6", "1.319250e6", "1.328676e6"), (mp.mpf("5e-3"), "1.648992e7", "1.649072e7", "1.660855e7")):
    rl = (target * 2 ** 32 - mp.mpf("10.9")) / mp.mpf("1.3023")
    rs = mp.findroot(lambda lq: B_delta(QB, lq, QB["Jstar"], QB["PPstar"]) - target, rl)
    ri = mp.findroot(lambda lq: B_delta(QB, lq, QB["J"], QB["PPstar"]) - target, rl)
    print("   delta_B < %s: linear form up to log q = %s (log2 q = %s) [note %s]; delta* up to %s [note %s]; delta_int up to %s (log2 q = %s) [note %s]"
          % (f(target, 2), f(rl, 10), f(rl / l2, 10), nl, f(rs, 10), ns, f(ri, 10), f(ri / l2, 10), ni))
    chk("thresholds %s of note B" % f(target, 2), abs(rl / mp.mpf(nl) - 1) < 1e-6 and abs(rs / mp.mpf(ns) - 1) < 1e-6 and abs(ri / mp.mpf(ni) - 1) < 1e-6)
lqd = 131072 * l2
A3d = lqd / 5 + A3c[0]
print("   on the domain: linear %s, delta* %s;  zero term 6 A3 J*/Den = %s (note 2.754808e-05), prime powers %s (note 8.845e-10)"
      % (f((mp.mpf("1.3023") * lqd + mp.mpf("10.9")) / 2 ** 32, 8), f(B_delta(QB, lqd, QB["Jstar"], QB["PPstar"]), 8),
         f(6 * A3d * QB["Jstar"] / (QB["Den0"] - 3 * (1 + lqd / log(3)) * T * T), 8), f(3 * QB["PPstar"] / QB["Den0"], 5)))
print("      4e-4 / linear = %s (note: factor 14.5)" % f(mp.mpf("4e-4") / ((mp.mpf("1.3023") * lqd + mp.mpf("10.9")) / 2 ** 32), 4))

print("=" * 100)
print("PART 5. cross-comparison of the two derivations at T = 2^64 (leading constants)")
print("   I(T)/3 versus (16/15) J_int: I L/T^2.5 /3.2 = %s ; J/(T^2.5/lam) = %s   (both ~ the factor from 1/log u; A's W differs from 3(T-u)^2 by O(T^-1))"
      % (f(iI / mp.mpf("3.2"), 10), f(QB["J"] / Munit, 10)))
print("   A: a = (12/5)/sqrt3 * %s / %s = %s      B: a = 6*(1/5) * %s / 1 = %s" % (f(iI / mp.mpf("3.2"), 6), f(iZ, 6), f(aA, 7), f(QB["Jstar"] / Munit, 6), f(a0, 7)))
print("   crossover: B's linear bound is below A's for log q > %s" % f((mp.mpf("10.9") - mp.mpf("8.1")) / (mp.mpf("1.465") - mp.mpf("1.3023")), 5))
print("   time %.1fs" % (time.time() - t0))
print("RESULT:", "ALL CHECKS PASSED" if not FAIL else "FAILED: " + "; ".join(FAIL))
sys.exit(1 if FAIL else 0)
