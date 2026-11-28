#!/usr/bin/env python3
"""
r1_trivial_zero_terms.py -- referee 1: the trivial-zero terms of note B (proof of Proposition 6.1).

    U_m = int_1^T H(y) y^(-m-1) dy - H(1)/(m+2),      m = a + 2k, k = 0, 1, 2, ...

with H(y) = (T-y)^2/log y on [2,T] and the quadratic continuation of Lemma 3.2 on [1,2].
Claim of the note:  |sum_k U_{a+2k}| <= V_a T^2,  V_1 = c_H0,  V_0 = c_H0 log 2 + log(log T/log 2).
Here the sum is computed directly (quadrature for m < M, rigorous bound of the note for the tail m >= M),
and every individual inequality used in the note's proof is checked for the computed U_m:
    m >= 1:  -H(1)/(m+2) <= U_m <= H(1)(1/m - 1/(m+2));     m >= 2:  U_m >= 2H(1)/(m(m+2)) - |H'(1)|/(m(m-1));
    m = 0:   -H(1)/2 <= U_0 <= H(1)(log 2 - 1/2) + T^2 log(log T/log 2).
The values at T = 2^20 can be compared with the output of the authors' script (0.95574 odd, 3.42956 even).
"""
import sys
import mpmath as mp

mp.mp.dps = 25
FAIL = []


def chk(ok, msg):
    print("   [%s] %s" % ("PASS" if ok else "FAIL", msg), flush=True)
    if not ok:
        FAIL.append(msg)


l2 = mp.log(2)
cH2 = 1 / (4 * l2 ** 2) + 1 / (2 * l2 ** 3)
cH1 = 1 / (2 * l2 ** 2) + cH2
cH0 = 1 / l2 + 1 / (2 * l2 ** 2) + cH2 / 2
print("r1_trivial_zero_terms.py")
for tb in (16, 20):
    T = mp.mpf(2) ** tb
    lam = mp.log(T)
    h0 = (T - 2) ** 2 / l2
    h1 = 2 * (T - 2) / l2 + (T - 2) ** 2 / (2 * l2 ** 2)
    h2 = 2 / l2 + 2 * (T - 2) / l2 ** 2 + (T - 2) ** 2 * cH2
    H1 = h0 + h1 + h2 / 2                 # H(1)
    dH1 = h1 + h2                         # |H'(1)|
    chk(H1 <= cH0 * T ** 2 and dH1 <= cH1 * T ** 2 and h2 <= cH2 * T ** 2 and dH1 <= H1,
        "T=2^%d: H(1)/T^2 = %s <= c_H0, |H'(1)|/T^2 = %s <= c_H1, H''(1)/T^2 = %s <= c_H2, |H'(1)| <= H(1)"
        % (tb, mp.nstr(H1 / T ** 2, 8), mp.nstr(dH1 / T ** 2, 8), mp.nstr(h2 / T ** 2, 8)))

    def U(m):
        # [1,2]: quadratic; [2,T]: (T-y)^2/log y; in the variable v = log y the weight is e^(-m v)
        f1 = lambda y: (h0 + h1 * (2 - y) + h2 * (2 - y) ** 2 / 2) * y ** (-m - 1)
        i1 = mp.quad(f1, [1, 1 + mp.mpf(1) / (m + 2), 1 + mp.mpf(6) / (m + 6), 2]) if m > 4 else mp.quad(f1, [1, 1.5, 2])
        f2 = lambda v: (T - mp.exp(v)) ** 2 / v * mp.exp(-m * v)
        if m == 0:
            i2 = mp.quad(f2, mp.linspace(l2, lam, 12))
        else:
            pts = [l2, l2 + mp.mpf(1) / m, l2 + mp.mpf(5) / m, l2 + mp.mpf(25) / m]
            pts = [p for p in pts if p < lam] + [lam]
            i2 = mp.quad(f2, pts)
        return i1 + i2 - H1 / (m + 2)

    M = 600
    for a in (1, 0):
        tot = mp.mpf(0)
        ok_each = True
        for m in range(a, M, 2):
            u = U(m)
            tot += u
            if m >= 1:
                ok_each &= (-H1 / (m + 2) <= u * (1 + mp.mpf("1e-18")) + mp.mpf("1e-12") * T ** 2) and (u <= H1 * (mp.mpf(1) / m - mp.mpf(1) / (m + 2)) + mp.mpf("1e-12") * T ** 2)
            if m >= 2:
                ok_each &= u >= 2 * H1 / (m * (m + 2)) - dH1 / (m * (m - 1)) - mp.mpf("1e-12") * T ** 2
            if m == 0:
                ok_each &= (-H1 / 2 <= u) and (u <= H1 * (l2 - mp.mpf(1) / 2) + T ** 2 * mp.log(lam / l2))
        # tail m >= M (same parity): |U_m| <= max( H(1) 2/(m(m+2)), |H'(1)|/(m(m-1)) ) <= 2H(1)/(m(m-1)); sum over step 2 <= H(1)/(M-2)
        tail = H1 / (M - 2)
        V = cH0 if a == 1 else cH0 * l2 + mp.log(lam / l2)
        print("   T=2^%d a=%d: sum_{m<%d} U_m / T^2 = %s  (tail bound %s);   V_a = %s" % (tb, a, M, mp.nstr(tot / T ** 2, 8), mp.nstr(tail / T ** 2, 3), mp.nstr(V, 8)))
        chk(ok_each, "T=2^%d a=%d: the individual bounds of the note for U_m hold for all m < %d" % (tb, a, M))
        chk(abs(tot) + tail <= V * T ** 2, "T=2^%d a=%d: |sum U_m| <= V_a T^2  (%s + %s <= %s)" % (tb, a, mp.nstr(abs(tot) / T ** 2, 6), mp.nstr(tail / T ** 2, 3), mp.nstr(V, 6)))

print()
if FAIL:
    print("RESULT: %d FAILED checks" % len(FAIL))
    sys.exit(1)
print("RESULT: all checks passed")
