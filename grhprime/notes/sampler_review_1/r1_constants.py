#!/usr/bin/env python3
"""
r1_constants.py -- referee 1, independent recomputation of every constant of
notes/sampler_bound_A.md and notes/sampler_bound_B.md, and of the evaluation at T = 2^64.

Nothing is imported from the two authors' scripts.  Single thread, a few seconds.

Parts
  [1] constants of both notes (digamma, zeta'/zeta, kernel constants, boundary constants)
  [2] rigorous enclosures (mpmath interval arithmetic, 120 digits) of
          I(T)  = int_2^T u^(-1/2) W(u)/log u du          (note A)
          Z0(T) = int_17^(T-1) (u/log u - 1)(6(T-u)-3) du (note A)
      at T = 2^64, from Ei(b)-Ei(a) = log(b/a) + sum_k (b^k-a^k)/(k k!)  (no library li is used),
      compared with mpmath's li
  [3] constants a, c of Corollary A, table, thresholds
  [4] closed forms J*, PP* of note B at T = 2^64 in interval arithmetic, constants a0, c0 of
      Corollary B2, table, thresholds
  [5] the polynomial kernel inequalities of both notes, exact rational arithmetic
  [6] the hand-simplified constants 36.04/36.05, 26.62/29.7 of note A for all T >= 2^16
Every claim checked is printed with PASS/FAIL; exit status 1 if any FAIL.
"""
import sys
from fractions import Fraction as Fr
import mpmath as mp
from mpmath import iv, mpf

mp.mp.dps = 60
iv.dps = 120
FAIL = []


def chk(ok, msg):
    print("   [%s] %s" % ("PASS" if ok else "FAIL", msg))
    if not ok:
        FAIL.append(msg)
    return ok


def up(x, digits):
    """x rounded up to `digits` decimals as string (for display)"""
    return mp.nstr(x, digits)


# ------------------------------------------------------------------------------------------
print("[1] constants")
SQ3 = mp.sqrt(3)
s0 = (1 + SQ3) / 2
zl = lambda s: -mp.zeta(s, derivative=1) / mp.zeta(s)          # -zeta'/zeta(s) = sum Lambda(n) n^-s
# independent check of -zeta'/zeta via the prime sum (Euler product), to catch a library slip
def zl_primes(s, P=200000):
    import sympy
    tot = mp.mpf(0)
    for p in sympy.primerange(2, P):
        lp = mp.log(p)
        tot += lp / (mp.mpf(p) ** s - 1)
    # tail sum_{p>P} log p/(p^s-1) ~ int_P^inf x^-s dx = P^(1-s)/(s-1)   (prime number theorem; only a sanity check)
    return tot, mp.mpf(P) ** (1 - s) / (s - 1)

ell0 = zl(s0)
ell = zl(2)
print("    sigma_0 = %s   -zeta'/zeta(sigma_0) = %s   -zeta'/zeta(2) = %s" % (mp.nstr(s0, 15), mp.nstr(ell0, 15), mp.nstr(ell, 15)))
for s in (mp.mpf(2), mp.mpf(3) / 2):
    part, tail = zl_primes(s)
    print("    prime-sum check of -zeta'/zeta(%s): partial %s + tail estimate %s = %s   library %s"
          % (mp.nstr(s, 4), mp.nstr(part, 10), mp.nstr(tail, 6), mp.nstr(part + tail, 10), mp.nstr(zl(s), 10)))
    chk(abs(part + tail - zl(s)) < mp.mpf(2) * tail * mp.mpf("0.05") + mp.mpf("1e-4"), "-zeta'/zeta(%s) agrees with the prime sum" % mp.nstr(s, 4))

psi = mp.digamma
c0 = (2 / SQ3) * (-mp.log(mp.pi) / 2 + psi(s0 / 2) / 2 + ell0)
c1 = (2 / SQ3) * (-mp.log(mp.pi) / 2 + psi((s0 + 1) / 2) / 2 + ell0)
print("    note A: psi(sigma_0/2) = %s  psi((sigma_0+1)/2) = %s" % (mp.nstr(psi(s0 / 2), 10), mp.nstr(psi((s0 + 1) / 2), 10)))
print("    note A: c_0 = %s (claimed 1.1665759)   c_1 = %s (claimed 1.7198688; Lemma uses 1.7199)" % (mp.nstr(c0, 12), mp.nstr(c1, 12)))
chk(abs(c0 - mp.mpf("1.1665759")) < mp.mpf("1e-7") and abs(c1 - mp.mpf("1.7198688")) < mp.mpf("1e-7") and c1 < mp.mpf("1.7199") and c0 < c1,
    "A: c_0, c_1 as claimed, c_0 < c_1 <= 1.7199")
# digamma special values quoted in A (E6)
g = mp.euler
chk(abs(psi(1) + g) < mp.mpf("1e-50") and abs(psi(mp.mpf(1) / 2) + g + 2 * mp.log(2)) < mp.mpf("1e-50")
    and abs(psi(mp.mpf(3) / 2) - (2 - g - 2 * mp.log(2))) < mp.mpf("1e-50")
    and abs(psi(mp.mpf(-1) / 2) - (2 - g - 2 * mp.log(2))) < mp.mpf("1e-50"),
    "A (E6): psi(1), psi(1/2), psi(3/2), psi(-1/2)")

# boundary constants of A, Proposition 9
l2 = mp.log(2)
PhiC2 = 2 * mp.sqrt(2) + 3
PhiC2p = mp.mpf(3) / 2 * mp.sqrt(2) + 2
bC = 3 * (PhiC2 / (2 * l2 ** 2) + PhiC2p / l2)
b0 = 3 * ((3 * l2 + 1 + ell) / (2 * l2 ** 2) + (l2 + 2 + ell) / l2)
print("    note A, lower end: coefficient of C*T^2 = %s (claimed 36.03409)   constant*T^2 = %s (claimed 25.51664)   -3 log log 2 = %s"
      % (mp.nstr(bC, 10), mp.nstr(b0, 10), mp.nstr(-3 * mp.log(l2), 10)))
chk(bC < mp.mpf("36.03409") and b0 < mp.mpf("25.51664") and -3 * mp.log(l2) < mp.mpf("1.09954"), "A: 36.03409, 25.51664, 1.09954 are upper bounds")

# note B constants
cH2 = 1 / (4 * l2 ** 2) + 1 / (2 * l2 ** 3)
cH1 = 1 / (2 * l2 ** 2) + cH2
cH0 = 1 / l2 + 1 / (2 * l2 ** 2) + cH2 / 2
cBDY = 15 * mp.sqrt(2) / 16 * (2 / l2 + 4 / (3 * l2 ** 2) + mp.mpf(32) / 15 * cH2)
print("    note B: cH0 = %s  cH1 = %s  cH2 = %s  cBDY = %s" % (mp.nstr(cH0, 12), mp.nstr(cH1, 12), mp.nstr(cH2, 12), mp.nstr(cBDY, 12)))
chk(3 * cH2 <= mp.mpf("6.0652") and 3 * (cH1 + 2 * cH0) <= mp.mpf("30.1528") and 3 * cH0 * ell <= mp.mpf("5.9748") and cBDY <= mp.mpf("13.2233"),
    "B: c1 <= 6.0652, c2 <= 30.1528, c3 <= 5.9748, cBDY <= 13.2233")


def F(a, sigma, logf=0):
    return logf / 2 - mp.log(mp.pi) / 2 + psi((sigma + a) / 2) / 2 + zl(sigma)


claimed = {(1, "A3"): ("1.0800173", "0.4368767", "0.0126729"), (1, "A2"): ("1.0921916", "0.0316821"),
           (0, "A3"): ("0.8671741", "0.2079680", "-0.2328094"), (0, "A2"): ("0.5199200", "-0.5820235")}
okB = True
for a in (1, 0):
    A3c = [mp.mpf(2) / 5 * F(a, mp.mpf(5) / 4), mp.mpf(8) / 15 * F(a, mp.mpf(3) / 2), mp.mpf(4) / 5 * F(a, 2)]
    A2c = [mp.mpf(4) / 3 * F(a, mp.mpf(3) / 2), 2 * F(a, 2)]
    print("    note B, parity a=%d: A3 constants %s ; A2 constants %s" % (a, [mp.nstr(x, 9) for x in A3c], [mp.nstr(x, 9) for x in A2c]))
    for got, cl in zip(A3c, claimed[(a, "A3")]):
        okB &= (got <= mp.mpf(cl) + mp.mpf("5e-8")) and abs(got - mp.mpf(cl)) < mp.mpf("1.1e-7")
    for got, cl in zip(A2c, claimed[(a, "A2")]):
        okB &= (got <= mp.mpf(cl) + mp.mpf("5e-8")) and abs(got - mp.mpf(cl)) < mp.mpf("1.1e-7")
chk(okB, "B: the nine printed constants of A_3^(a), A_2^(a) agree to 1e-7")
# are the printed constants of B true upper bounds (rounded up)?  (matters only in the 8th digit)
A3_1_exact = mp.mpf(2) / 5 * F(1, mp.mpf(5) / 4)
A2_1_exact = mp.mpf(4) / 3 * F(1, mp.mpf(3) / 2)
print("    B: (2/5)F_1(5/4) constant = %s (used: 1.0800173)   (4/3)F_1(3/2) constant = %s (used: 1.0921916)"
      % (mp.nstr(A3_1_exact, 14), mp.nstr(A2_1_exact, 14)))
chk(A3_1_exact <= mp.mpf("1.0800173") and A2_1_exact <= mp.mpf("1.0921916"), "B: 1.0800173 and 1.0921916 are upper bounds of the exact constants")

# ------------------------------------------------------------------------------------------
print("[2] rigorous enclosures of I(T), Z0(T) at T = 2^64 (interval arithmetic, own Ei series)")


def Ei_diff_iv(b, a, K=900):
    """enclosure of Ei(b) - Ei(a) for 0 < a < b (intervals), = log(b/a) + sum_{k>=1} (b^k - a^k)/(k k!)"""
    s = iv.log(b / a)
    tb = iv.mpf(1)
    ta = iv.mpf(1)
    fact = iv.mpf(1)
    term = None
    for k in range(1, K + 1):
        tb = tb * b
        ta = ta * a
        fact = fact * k
        term = (tb - ta) / (k * fact)
        s = s + term
    # tail: for k > K >= 2b the terms b^k/(k k!) decrease by a factor <= b/(K+1) <= 1/2 each step
    assert (b / (K + 1)).b < 0.5
    tail_hi = (tb / (K * fact)).b          # sum_{k>K} b^k/(k k!) <= b^K/(K K!) * (1/2 + 1/4 + ...) <= b^K/(K K!)
    return s + iv.mpf([0, tail_hi])


def li_diff_iv(logy, logx):
    """enclosure of li(y) - li(x) = int_x^y dt/log t, given intervals for log y > log x > 0"""
    return Ei_diff_iv(logy, logx)


Tbits = 64
T = 2 ** Tbits
Tiv = iv.mpf(T)
L2 = iv.log(2)
Liv = Tbits * L2
I_iv = (3 * li_diff_iv(Liv * 5 / 2, L2 * 5 / 2)
        - (6 * Tiv - 3) * li_diff_iv(Liv * 3 / 2, L2 * 3 / 2)
        + (3 * Tiv ** 2 - 3 * Tiv + 1) * li_diff_iv(Liv / 2, L2 / 2))
logTm1 = iv.log(Tiv - 1)
Z0_iv = ((6 * Tiv - 3) * li_diff_iv(2 * logTm1, 2 * iv.log(17))
         - 6 * li_diff_iv(3 * logTm1, 3 * iv.log(17))
         - 3 * (Tiv - 17) * (Tiv - 18))
print("    I(T)  in [%s, %s]" % (mp.nstr(mpf(I_iv.a), 25), mp.nstr(mpf(I_iv.b), 25)))
print("    Z0(T) in [%s, %s]" % (mp.nstr(mpf(Z0_iv.a), 25), mp.nstr(mpf(Z0_iv.b), 25)))
Lm = mp.log(T)
In = mpf(I_iv.b) * Lm / mp.mpf(T) ** mp.mpf("2.5")
Zn = mpf(Z0_iv.a) * Lm / mp.mpf(T) ** 3
print("    I(T)*L/T^2.5 <= %s   (note A: 3.4479946211)      Z0(T)*L/T^3 >= %s   (note A: 1.0193432241)" % (mp.nstr(In, 14), mp.nstr(Zn, 14)))
chk(mpf(I_iv.b) - mpf(I_iv.a) < mpf(I_iv.a) * mpf("1e-30") and mpf(Z0_iv.b) - mpf(Z0_iv.a) < mpf(Z0_iv.a) * mpf("1e-30"), "enclosures have relative width < 1e-30")
# against mpmath's li
W_poly = lambda u: 3 * (T - u) ** 2 - 3 * (T - u) + 1
I_li = (3 * (mp.li(mp.mpf(T) ** mp.mpf("2.5")) - mp.li(mp.mpf(2) ** mp.mpf("2.5")))
        - (6 * T - 3) * (mp.li(mp.mpf(T) ** mp.mpf("1.5")) - mp.li(mp.mpf(2) ** mp.mpf("1.5")))
        + (3 * T * T - 3 * T + 1) * (mp.li(mp.sqrt(T)) - mp.li(mp.sqrt(2))))
Z0_li = ((6 * T - 3) * (mp.li(mp.mpf(T - 1) ** 2) - mp.li(289)) - 6 * (mp.li(mp.mpf(T - 1) ** 3) - mp.li(4913)) - 3 * (T - 17) * (T - 18))
chk(abs(I_li / mpf(I_iv.mid) - 1) < mpf("1e-30") and abs(Z0_li / mpf(Z0_iv.mid) - 1) < mpf("1e-30"), "mpmath li agrees with the enclosures to 1e-30")
chk(abs(In - mp.mpf("3.4479946211")) < mp.mpf("1e-9") and abs(Zn - mp.mpf("1.0193432241")) < mp.mpf("1e-9"), "A: I and Z0 at T=2^64 as claimed")
# a third, analytic, cross-check of I (asymptotic series, not rigorous): I*L/T^2.5 ~ 3*sum_j b_j / L^j
bj = lambda j: mp.factorial(j) * (2 ** (j + 1) - 2 * (mp.mpf(2) / 3) ** (j + 1) + (mp.mpf(2) / 5) ** (j + 1))
ser = 3 * sum(bj(j) / Lm ** j for j in range(0, 12))
print("    asymptotic series for 3*int (T-u)^2 u^-1/2 /log u (12 terms): %s  (I*L/T^2.5 = %s)" % (mp.nstr(ser, 10), mp.nstr(In, 10)))

# ------------------------------------------------------------------------------------------
print("[3] note A at T = 2^64: constants of Corollary A, table, thresholds")
Tm = mp.mpf(T)
sqT = mp.sqrt(Tm)


def A_parts(Tm, I_up, Z0_lo):
    Lm = mp.log(Tm)
    P = (mp.mpf("1.25506") * mp.sqrt(Tm) + mp.mpf("3.76518") * mp.cbrt(Tm) * mp.log(Lm)) / Lm
    M = mp.mpf(3) / 4 * I_up + mp.mpf("36.05") * Tm ** 2
    R = Tm ** 2 * (3 * P + 3 * mp.log(Lm) + mp.mpf("29.7"))
    return P, M, R


P64, M64, R64 = A_parts(Tm, mpf(I_iv.b), mpf(Z0_iv.a))
Z0lo = mpf(Z0_iv.a)
a_A = 2 ** 32 * (M64 / SQ3 + 3 * Tm ** 2 / mp.log(3)) / Z0lo
c_A = 2 ** 32 * (mp.mpf("1.7199") * M64 + R64) / Z0lo
print("    P(T)*L/sqrt(T) = %s (note: 1.2638444)" % mp.nstr(P64 * Lm / sqT, 10))
print("    a = %s (note: 1.4646938)    c = %s (note: 8.0828404)" % (mp.nstr(a_A, 12), mp.nstr(c_A, 12)))
chk(abs(a_A - mp.mpf("1.4646938")) < mp.mpf("1e-7") and abs(c_A - mp.mpf("8.0828404")) < mp.mpf("1e-7"), "A: a, c as claimed")
# the same two constants entirely in interval arithmetic (upper endpoints are rigorous upper bounds)
Liv_ = iv.log(Tiv)
P_iv = (iv.mpf("1.25506") * iv.sqrt(Tiv) + iv.mpf("3.76518") * iv.exp(Liv_ / 3) * iv.log(Liv_)) / Liv_
M_iv = iv.mpf(3) / 4 * I_iv + iv.mpf("36.05") * Tiv ** 2
R_iv = Tiv ** 2 * (3 * P_iv + 3 * iv.log(Liv_) + iv.mpf("29.7"))
a_iv = 2 ** 32 * (M_iv / iv.sqrt(3) + 3 * Tiv ** 2 / iv.log(3)) / Z0_iv
c_iv = 2 ** 32 * (iv.mpf("1.7199") * M_iv + R_iv) / Z0_iv
shr_iv = 3 * (iv.mpf("2.94e9") / iv.log(3)) * Tiv ** 2 / Z0_iv
print("    interval arithmetic: a <= %s   c <= %s   shrink <= %s" % (mp.nstr(mpf(a_iv.b), 15), mp.nstr(mpf(c_iv.b), 15), mp.nstr(mpf(shr_iv.b), 6)))
chk(mpf((a_iv / (1 - shr_iv)).b) < mp.mpf("1.465") and mpf((c_iv / (1 - shr_iv)).b) < mp.mpf("8.1"),
    "A (rigorous, interval arithmetic): a/(1-shrink) < 1.465 and c/(1-shrink) < 8.1 for log q <= 2.94e9")


def delta_A(logq, Tm=Tm, M=M64, R=R64, Z0=Z0lo, omega=None):
    """(2.2) of note A; omega defaults to log q/log 3 (real number: an upper bound for the integer omega)"""
    if omega is None:
        omega = logq / mp.log(3)
    num = (logq / SQ3 + mp.mpf("1.7199")) * M + R + 3 * omega * Tm ** 2
    den = Z0 - 3 * omega * Tm ** 2
    return num / den if den > 0 else mp.inf


tabA = {1024: "2.439360e-7", 4096: "9.700982e-7", 16384: "3.874747e-6", 65536: "1.549334e-5", 131072: "3.098480e-5", 2 ** 20: "2.478653e-4", 2 ** 24: "3.965816e-3"}
okT = True
print("    log2 q      log q             delta_A (2.2), omega = floor(log q/log 3)    note A      (1.465 log q + 8.1)/2^32")
for lb, cl in tabA.items():
    lq = lb * mp.log(2)
    d = delta_A(lq, omega=mp.floor(lq / mp.log(3)))
    lin = (mp.mpf("1.465") * lq + mp.mpf("8.1")) / 2 ** 32
    print("    %-10d  %-16s  %-40s  %-10s  %s" % (lb, mp.nstr(lq, 10), mp.nstr(d, 10), cl, mp.nstr(lin, 10)))
    okT &= abs(d / mp.mpf(cl) - 1) < mp.mpf("2e-6") and d <= lin
chk(okT, "A: table reproduced (relative 2e-6) and delta_A <= linear form at the seven points")
# the linear form dominates (2.2) for all log q <= 2.94e9 : (a log q + c)/(1-shrink) <= 1.465 log q + 8.1
shrink = 3 * (mp.mpf("2.94e9") / mp.log(3)) * Tm ** 2 / Z0lo
chk(a_A / (1 - shrink) <= mp.mpf("1.465") and c_A / (1 - shrink) <= mp.mpf("8.1"), "A: a/(1-shrink) <= 1.465, c/(1-shrink) <= 8.1 with shrink = %s (log q <= 2.94e9)" % mp.nstr(shrink, 4))
chk((mp.mpf("1.465") * mp.mpf("2.932e9") + mp.mpf("8.1")) / 2 ** 32 > 1, "A: linear form > 1 for log q > 2.932e9 (so Corollary A holds for every q)")
for thr in ("4e-4", "5e-3"):
    th = mp.mpf(thr)
    lq_lemma = mp.findroot(lambda x: delta_A(x) - th, th * 2 ** 32 / mp.mpf("1.465"))
    lq_cor = (th * 2 ** 32 - mp.mpf("8.1")) / mp.mpf("1.465")
    print("    delta_A < %s  iff  log q < %s  (log2 q < %s);   from Corollary A: log q < %s (log2 q < %s)"
          % (thr, mp.nstr(lq_lemma, 12), mp.nstr(lq_lemma / mp.log(2), 12), mp.nstr(lq_cor, 12), mp.nstr(lq_cor / mp.log(2), 12)))
dom = 131072 * mp.log(2)
print("    domain end log q = 131072 log 2 = %s :  delta_A = %s ;  Corollary A = %s ;  4e-4/that = %s"
      % (mp.nstr(dom, 12), mp.nstr(delta_A(dom), 10), mp.nstr((mp.mpf("1.465") * dom + mp.mpf("8.1")) / 2 ** 32, 10),
         mp.nstr(mp.mpf("4e-4") / ((mp.mpf("1.465") * dom + mp.mpf("8.1")) / 2 ** 32), 5)))
chk(abs(dom - mp.mpf("90852.19")) < mp.mpf("0.01"), "131072*log 2 = 90852.19 (the task text says 'about 90852.5')")

# ------------------------------------------------------------------------------------------
print("[4] note B at T = 2^64: closed forms J*, PP*, constants of Corollary B2, table, thresholds")
lam = Lm
Mu = Tm ** mp.mpf("2.5") / lam                                     # unit T^2.5/log T
Jst = Mu * (1 + mp.mpf(46) / (15 * lam) + mp.mpf(6304) / (225 * lam ** 2)) + 15 / (8 * l2) * Tm ** mp.mpf("2.25") + mp.mpf("13.2233") * Tm ** 2
PPst = Tm ** 2 * (mp.mpf("1.25506") * sqT / lam + mp.cbrt(Tm) / 3 + Tm ** mp.mpf("0.25") * mp.log(lam / (3 * l2)))
print("    J*/unit = %s (note: 1.08519748)   PP*/unit = %s (note: 1.26622849)" % (mp.nstr(Jst / Mu, 12), mp.nstr(PPst / Mu, 12)))
chk(abs(Jst / Mu - mp.mpf("1.08519748")) < mp.mpf("2e-8") and abs(PPst / Mu - mp.mpf("1.26622849")) < mp.mpf("2e-8"), "B: J*, PP* at T=2^64 as claimed")
# J itself by quadrature (not rigorous) to see the slack of J*
h0 = (Tm - 2) ** 2 / l2
h1 = 2 * (Tm - 2) / l2 + (Tm - 2) ** 2 / (2 * l2 ** 2)
h2 = 2 / l2 + 2 * (Tm - 2) / l2 ** 2 + (Tm - 2) ** 2 * cH2
# int_2^T (T-u)^2 u^-1/2 / log u du = li(T^2.5)-li(2^2.5) - 2T(li(T^1.5)-li(2^1.5)) + T^2 (li(T^.5)-li(2^.5))   (exact closed form)
I1 = ((mp.li(Tm ** mp.mpf("2.5")) - mp.li(mp.mpf(2) ** mp.mpf("2.5"))) - 2 * Tm * (mp.li(Tm ** mp.mpf("1.5")) - mp.li(mp.mpf(2) ** mp.mpf("1.5")))
      + Tm ** 2 * (mp.li(sqT) - mp.li(mp.sqrt(2))))
J_exact = mp.mpf(15) / 16 * (I1 + mp.sqrt(2) * (2 * h0 + mp.mpf(8) / 3 * h1 + mp.mpf(32) / 15 * h2))
print("    J/unit via li closed form = %s (note B, quadrature: 1.07749846)   J <= J*: %s" % (mp.nstr(J_exact / Mu, 12), J_exact <= Jst))
chk(J_exact <= Jst and abs(J_exact / Mu - mp.mpf("1.07749846")) < mp.mpf("2e-8"), "B: J(2^64) <= J*(2^64); J as claimed")

V0 = cH0 * l2 + mp.log(lam / l2)
V1 = cH0
c1B, c2B, c3B = mp.mpf("6.0652"), mp.mpf("30.1528"), mp.mpf("5.9748")
A3u = lambda lq: min(lq / 5 + mp.mpf("1.0800173"), 4 * lq / 15 + mp.mpf("0.4368767"), 2 * lq / 5 + mp.mpf("0.0126729"))
A2u = lambda lq: min(2 * lq / 3 + mp.mpf("1.0921916"), lq + mp.mpf("0.0316821"))


def delta_B(lq, J=Jst, PP=PPst, Tm=Tm, lam=lam, V=None, omega=None):
    """Corollary B1: f=q, parity-uniform A, V_0, omega = 1 + log q/log 3"""
    if V is None:
        V = cH0 * l2 + mp.log(lam / l2)
    if omega is None:
        omega = 1 + lq / mp.log(3)
    den = (Tm - 2) * (Tm ** 2 - Tm - 816) / lam - 3 * omega * Tm ** 2
    num = 6 * A3u(lq) * J + 3 * PP + Tm ** 2 * (c1B * A3u(lq) + c2B * A2u(lq) + c3B + 3 * V + 3 * omega + mp.mpf(3) / 4)
    return num / den if den > 0 else mp.inf


Lmax = 2 ** 25 * l2
den_rel = 1 - 4 / Tm - 3 * (1 + Lmax / mp.log(3)) * lam / Tm
a0 = (mp.mpf(6) / 5 * Jst / Mu + lam / sqT * (c1B / 5 + 2 * c2B / 3 + 3 / mp.log(3))) / den_rel
c0B = (6 * mp.mpf("1.0800173") * Jst / Mu + 3 * PPst / Mu + lam / sqT * (c1B * mp.mpf("1.0800173") + c2B * mp.mpf("1.0921916") + c3B + 3 * V0 + 3 + mp.mpf(3) / 4)) / den_rel
print("    a0 = %s (note: 1.30223721331)   c0 = %s (note: 10.8308783203)   1 - den_rel = %s" % (mp.nstr(a0, 13), mp.nstr(c0B, 13), mp.nstr(1 - den_rel, 4)))
# the same in interval arithmetic, from the closed forms J*, PP* and the decimal constants printed in note B
lam_iv = iv.log(Tiv)
l2_iv = iv.log(2)
Mu_iv = iv.exp(lam_iv * 5 / 2) / lam_iv
Jst_iv = Mu_iv * (1 + iv.mpf(46) / (15 * lam_iv) + iv.mpf(6304) / (225 * lam_iv ** 2)) + 15 / (8 * l2_iv) * iv.exp(lam_iv * 9 / 4) + iv.mpf("13.2233") * Tiv ** 2
PPst_iv = Tiv ** 2 * (iv.mpf("1.25506") * iv.sqrt(Tiv) / lam_iv + iv.exp(lam_iv / 3) / 3 + iv.exp(lam_iv / 4) * iv.log(lam_iv / (3 * l2_iv)))
V0_iv = iv.mpf("3.4942459") * l2_iv + iv.log(lam_iv / l2_iv)          # cH0 <= 3.4942459
Lmax_iv = 2 ** 25 * l2_iv
den_iv = (Tiv - 2) * (Tiv ** 2 - Tiv - 816) / lam_iv - 3 * (1 + Lmax_iv / iv.log(3)) * Tiv ** 2
a0_iv = (iv.mpf(6) / 5 * Jst_iv + Tiv ** 2 * (iv.mpf("6.0652") / 5 + 2 * iv.mpf("30.1528") / 3 + 3 / iv.log(3))) / den_iv * 2 ** 32
c0_iv = (6 * iv.mpf("1.0800173") * Jst_iv + 3 * PPst_iv + Tiv ** 2 * (iv.mpf("6.0652") * iv.mpf("1.0800173") + iv.mpf("30.1528") * iv.mpf("1.0921916")
         + iv.mpf("5.9748") + 3 * V0_iv + 3 + iv.mpf(3) / 4)) / den_iv * 2 ** 32
print("    interval arithmetic: a0 <= %s   c0 <= %s" % (mp.nstr(mpf(a0_iv.b), 15), mp.nstr(mpf(c0_iv.b), 15)))
chk(mpf(a0_iv.b) < mp.mpf("1.3023") and mpf(c0_iv.b) < mp.mpf("10.9"), "B (rigorous, interval arithmetic, given the decimal constants of the note): a0 < 1.3023, c0 < 10.9")
# (the note's script uses the unrounded constant 1.08001728267 where the note's text and this script use 1.0800173;
#  this moves c0 by 6*1.7e-8*1.085 = 1.1e-7, hence the tolerance 2e-7)
chk(a0 <= mp.mpf("1.3023") and c0B <= mp.mpf("10.9") and abs(a0 - mp.mpf("1.30223721331")) < mp.mpf("1e-9") and abs(c0B - mp.mpf("10.8308783203")) < mp.mpf("2e-7"),
    "B: a0, c0 as claimed (to 1e-9 and 2e-7) and below 1.3023, 10.9")
tabB = {1024: ("2.1776e-7", "2.1773e-7"), 4096: ("8.6341e-7", "8.6335e-7"), 16384: ("3.4461e-6", "3.4459e-6"), 65536: ("1.3777e-5", "1.3776e-5"),
        131072: ("2.7551e-5", "2.7549e-5"), 2 ** 20: ("2.2039e-4", "2.2038e-4"), 2 ** 24: ("3.5262e-3", "3.5260e-3")}
okT = True
print("    log2 q      delta_lin        delta* (Cor. B1 with J*, PP*)    with J (li)      note B: lin / closed")
for lb, (cl_lin, cl_cl) in tabB.items():
    lq = lb * l2
    lin = (mp.mpf("1.3023") * lq + mp.mpf("10.9")) / 2 ** 32
    dcl = delta_B(lq)
    dint = delta_B(lq, J=J_exact)
    print("    %-10d  %-15s  %-31s  %-15s  %s / %s" % (lb, mp.nstr(lin, 7), mp.nstr(dcl, 7), mp.nstr(dint, 7), cl_lin, cl_cl))
    okT &= abs(lin / mp.mpf(cl_lin) - 1) < mp.mpf("6e-5") and abs(dcl / mp.mpf(cl_cl) - 1) < mp.mpf("6e-5") and dcl <= lin
chk(okT, "B: table reproduced (to the printed digits) and delta* <= linear form at the seven points")
# linear form dominates delta* on the whole range 3 <= q, log q <= 2^25 log 2 (delta* is piecewise linear-fractional; check a fine grid + slope argument)
worst = 0
N = 20000
for i in range(N + 1):
    lq = mp.log(3) + (Lmax - mp.log(3)) * i / N
    r = delta_B(lq) / ((mp.mpf("1.3023") * lq + mp.mpf("10.9")) / 2 ** 32)
    worst = max(worst, r)
for lq in [mp.log(3), mp.log(4), mp.log(5), mp.mpf(2), mp.mpf(5), mp.mpf(10), mp.mpf(20), mp.mpf(50), mp.mpf(100)]:
    worst = max(worst, delta_B(lq) / ((mp.mpf("1.3023") * lq + mp.mpf("10.9")) / 2 ** 32))
print("    max of delta*/delta_lin on a grid of %d points in [log 3, 2^25 log 2] plus small q: %s" % (N + 1, mp.nstr(worst, 8)))
chk(worst < 1, "B: Corollary B2 (delta* <= (1.3023 log q + 10.9)/2^32 on the grid)")
for thr in ("4e-4", "5e-3"):
    th = mp.mpf(thr)
    lq_lin = (th * 2 ** 32 - mp.mpf("10.9")) / mp.mpf("1.3023")
    lq_cl = mp.findroot(lambda x: delta_B(x) - th, lq_lin)
    lq_int = mp.findroot(lambda x: delta_B(x, J=J_exact) - th, lq_lin)
    print("    bound < %s: linear form log q < %s (log2 q < %s); delta* log q < %s; with J (li) log q < %s (log2 q < %s)"
          % (thr, mp.nstr(lq_lin, 9), mp.nstr(lq_lin / l2, 9), mp.nstr(lq_cl, 9), mp.nstr(lq_int, 9), mp.nstr(lq_int / l2, 9)))
print("    domain end: delta_lin = %s ; delta* = %s ; 4e-4/delta_lin = %s"
      % (mp.nstr((mp.mpf("1.3023") * dom + mp.mpf("10.9")) / 2 ** 32, 8), mp.nstr(delta_B(dom), 8), mp.nstr(mp.mpf("4e-4") / ((mp.mpf("1.3023") * dom + mp.mpf("10.9")) / 2 ** 32), 5)))
chk((mp.mpf("1.3023") * dom + mp.mpf("10.9")) / 2 ** 32 < mp.mpf("2.7551e-5"), "B: bound on the program domain < 2.7551e-5")
chk((mp.mpf("1.465") * dom + mp.mpf("8.1")) / 2 ** 32 < mp.mpf("3.0992e-5"), "A: bound on the program domain < 3.0992e-5")
# is the 2^25 log 2 range of B2 inside the range where the 4e-4 and 5e-3 thresholds lie?
chk(mp.mpf("1.648992e7") < Lmax, "B: the 5e-3 threshold (log q = 1.649e7) lies inside the range log q <= 2^25 log 2 = %s of Corollary B2" % mp.nstr(Lmax, 8))

# ------------------------------------------------------------------------------------------
print("[5] kernel inequalities, exact rational arithmetic (polynomials in u = gamma^2 >= 0)")
import sympy as sp
u = sp.symbols("u", nonnegative=True)
r2 = (sp.Rational(1, 4) + u) * (sp.Rational(9, 4) + u)
r3 = r2 * (sp.Rational(25, 4) + u)
# note A: |rho(rho+1)|^2 - (3/4+u)^2 = u
chk(sp.expand(r2 - (sp.Rational(3, 4) + u) ** 2 - u) == 0, "A: (1/4+u)(9/4+u) - (3/4+u)^2 = u >= 0, i.e. 1/|rho(rho+1)| <= 1/(3/4+gamma^2)")
chk(sp.expand((sp.Rational(9, 4) + u) ** 2 - r2 - 2 * (sp.Rational(9, 4) + u)) == 0, "A: (9/4+u)^2 - |rho(rho+1)|^2 = 2(9/4+u) >= 0, i.e. |Sigma_2| <= C_chi")
for (t, kap, kind) in [(sp.Rational(3, 4), sp.Rational(2, 5), 3), (sp.Integer(1), sp.Rational(8, 15), 3), (sp.Rational(3, 2), sp.Rational(4, 5), 3),
                       (sp.Integer(1), sp.Rational(4, 3), 2), (sp.Rational(3, 2), sp.Integer(2), 2)]:
    poly = sp.Poly(sp.expand(kap ** 2 * t ** 2 * (r3 if kind == 3 else r2) - (t ** 2 + u) ** 2), u)
    coeffs = poly.all_coeffs()
    nonneg_coeffs = all(c >= 0 for c in coeffs)
    # nonnegativity on u >= 0: either all coefficients >= 0, or no positive real root and positive somewhere
    roots_pos = [r for r in sp.real_roots(poly) if r > 0]
    ok = poly.eval(0) == 0 and (nonneg_coeffs or (len(roots_pos) == 0 and poly.eval(1) > 0))
    chk(ok, "B: kappa_%d(t=%s) = %s : kappa^2 t^2 |..|^2 - (t^2+u)^2 = %s  (zero at u=0, >= 0 for u >= 0)" % (kind, t, kap, poly.as_expr()))

# ------------------------------------------------------------------------------------------
print("[6] note A, simplified constants for all T >= 2^16 (they are monotone in T; evaluated at T = 2^16 and larger)")
ok = True
for tb in (16, 17, 20, 32, 64, 128):
    Tt = mp.mpf(2) ** tb
    Lt = mp.log(Tt)
    e1 = 6 / Lt * (Tt ** mp.mpf("1.5") + 2 * Tt) / Tt ** 2
    e2 = (Tt + 6 / Lt * (Tt * Lt + (1 + ell) * Tt + l2)) / Tt ** 2
    coefC = bC + e1
    rest = b0 + e2 - 3 * mp.log(l2)
    ok &= coefC <= mp.mpf("36.04") and rest <= mp.mpf("26.62") and e1 <= mp.mpf("0.00213") and e2 <= mp.mpf("0.00013")
    print("    T=2^%d: coefficient of C beyond (3/4)I: %s T^2 (<= 36.04);  rest beyond 3 log L: %s T^2 (<= 26.62)" % (tb, mp.nstr(coefC, 9), mp.nstr(rest, 9)))
chk(ok, "A: (4.11) constants 36.04 and 26.62 (hence 36.05 and 29.7 in M, R)")

# ------------------------------------------------------------------------------------------
print("[7] referee's remark: the numerator bound of note B over the denominator bound of note A (T = 2^64)")
# |N(chi)| <= 6 A3 J + 3 PP + T^2[...]   (B, (2.1), (2.3), Prop. 6.1, Cor. 5.3),   PP <= T^2 Pi_2(T) <= T^2 P(T)  (A, (4.3)),
# D >= Z0(T) - 3 omega T^2  (A, Prop. 10).   J is enclosed rigorously (interval arithmetic) from its li closed form.
I1_iv = (li_diff_iv(Liv * 5 / 2, L2 * 5 / 2) - 2 * Tiv * li_diff_iv(Liv * 3 / 2, L2 * 3 / 2) + Tiv ** 2 * li_diff_iv(Liv / 2, L2 / 2))
l2iv = iv.log(2)
cH2iv = 1 / (4 * l2iv ** 2) + 1 / (2 * l2iv ** 3)
h0iv = (Tiv - 2) ** 2 / l2iv
h1iv = 2 * (Tiv - 2) / l2iv + (Tiv - 2) ** 2 / (2 * l2iv ** 2)
h2iv = 2 / l2iv + 2 * (Tiv - 2) / l2iv ** 2 + (Tiv - 2) ** 2 * cH2iv
J_iv = iv.mpf(15) / 16 * (I1_iv + iv.sqrt(2) * (2 * h0iv + iv.mpf(8) / 3 * h1iv + iv.mpf(32) / 15 * h2iv))
J_up = mpf(J_iv.b)
print("    J(2^64) in [%s, %s]   J/unit <= %s" % (mp.nstr(mpf(J_iv.a), 20), mp.nstr(J_up, 20), mp.nstr(J_up / Mu, 12)))
chk(abs(J_up / J_exact - 1) < mp.mpf("1e-30"), "interval enclosure of J agrees with the mpmath-li value")
PPA = Tm ** 2 * P64                                     # T^2 P(T) >= T^2 Pi_2(T) >= PP(T)
a_H = 2 ** 32 * (mp.mpf(6) / 5 * J_up + Tm ** 2 * (c1B / 5 + 2 * c2B / 3 + 3 / mp.log(3))) / Z0lo
c_H = 2 ** 32 * (6 * mp.mpf("1.0800173") * J_up + 3 * PPA + Tm ** 2 * (c1B * mp.mpf("1.0800173") + c2B * mp.mpf("1.0921916") + c3B + 3 * V0 + 3 + mp.mpf(3) / 4)) / Z0lo
shr = 3 * (1 + Lmax / mp.log(3)) * Tm ** 2 / Z0lo
print("    hybrid: 2^32 * b(chi) <= (a_H log q + c_H)/(1 - %s),  a_H = %s,  c_H = %s   (log q <= 2^25 log 2)" % (mp.nstr(shr, 3), mp.nstr(a_H, 10), mp.nstr(c_H, 10)))
hyb = lambda lq: (mp.mpf("1.2685") * lq + mp.mpf("10.6")) / 2 ** 32
chk(a_H / (1 - shr) <= mp.mpf("1.2685") and c_H / (1 - shr) <= mp.mpf("10.6"), "hybrid bound (1.2685 log q + 10.6)/2^32")
print("    hybrid at the end of the program domain: %s   (A: %s, B: %s)" % (mp.nstr(hyb(dom), 8), mp.nstr((mp.mpf("1.465") * dom + mp.mpf("8.1")) / 2 ** 32, 8),
                                                                      mp.nstr((mp.mpf("1.3023") * dom + mp.mpf("10.9")) / 2 ** 32, 8)))
# where does B beat A?
print("    Corollary B2 is smaller than Corollary A iff log q > %s" % mp.nstr((mp.mpf("10.9") - mp.mpf("8.1")) / (mp.mpf("1.465") - mp.mpf("1.3023")), 6))

print()
if FAIL:
    print("RESULT: %d FAILED checks" % len(FAIL))
    for m in FAIL:
        print("   -", m)
    sys.exit(1)
print("RESULT: all checks passed")
