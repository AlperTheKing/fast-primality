#!/usr/bin/env python3
"""
Referee 2, script 6.
(a) Reproduce, with my own code, the individual values quoted in the two notes for their sanity
    experiments (true b and the bound at the reported argmax).
(b) Family F5: real characters of huge prime conductor q ~ 2^61 >> T' = 2^16 (Legendre symbols by
    Euler's criterion): moduli far above T', the regime of the application (q = N > T).
Usage: python3 r2_crosscheck.py
"""
import sys, os, math, random, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from r2_attack import primes_upto, Group, PrimeGroup, Bounds, exact_sum, is_prime

t0 = time.time()
CACHE = {}
def setup(tb):
    if tb not in CACHE:
        T = 1 << tb
        pr = primes_upto(T - 1)
        podd = pr[1:]
        d = T - podd
        w = (3 * d * d - 3 * d + 1).astype(np.float64)       # exact for T <= 2^24; rounded to 1e-16 for 2^26
        CACHE[tb] = (T, pr, podd, w, Bounds(T, pr))
    return CACHE[tb]

def chars(tb, q):
    T, pr, podd, w, B = setup(tb)
    G = PrimeGroup(q) if (q > 3000 and is_prime(q)) else Group(q)
    v = np.bincount(podd % q, weights=w, minlength=q)
    F = G.transform(v)
    b = np.abs(F[1:]) / F[0].real
    return T, B, G, b, G.logf[1:], G.par[1:]

print("(a) values quoted in the notes, recomputed")
print("    note A (section 7 [7]):")
for tb, q, bq, dq in ((20, 30011, 9.104148e-03, 3.316551e-02), (22, 7001, 4.218969e-03, 1.378922e-02), (24, 20011, 2.286537e-03, 6.900246e-03),
                      (24, 30011, 2.248512e-03, 7.074216e-03), (24, 4096, 1.691597e-03, 6.216489e-03), (20, 2310, 5.285548e-03, 2.816335e-02)):
    T, B, G, b, logf, par = chars(tb, q)
    omA = sum(1 for p in G.fac if p != 2 and p < T)
    d = B.A_q(math.log(q), omA)
    print("       T'=2^%d q'=%-6d  max b = %.6e (note %.6e)   delta(q',T') = %.6e (note %.6e)   %s"
          % (tb, q, b.max(), bq, d, dq, "ok" if abs(b.max() / bq - 1) < 2e-6 and abs(d / dq - 1) < 2e-5 else "DIFFERENT"))
T, B, G, b, logf, par = chars(24, 470)
imp = np.abs(logf - math.log(235)) < 1e-9
bb = B.A_lemma(logf, par, 2)                 # odd primes dividing 470: 5, 47
r = np.where(imp, b / B.A_q(math.log(470), 2), 0)
i = int(np.argmax(r))
print("       T'=2^24 q'=470, conductor 235: b = %.7e (note 1.6244674e-03), delta(q',T') = %.6e (note 5.292809e-03), ratio %.4f (note 0.3069)"
      % (b[i], B.A_q(math.log(470), 2), r[i]))
print("    note B (section 11, part 5):")
for tb, q, bq, dl, dq in ((16, 1009, 2.812971e-02, None, None), (16, 1000003, 4.846875e-02, None, 2.685471e-01), (20, 2201, 7.879334e-03, 2.805450e-02, 2.833499e-02),
                          (22, 4194319, 6.509036e-03, 1.968959e-02, 1.985489e-02), (24, 1000003, 2.880204e-03, None, 8.429612e-03),
                          (26, 4194319, 1.643693e-03, 4.217631e-03, 4.229813e-03)):
    T, B, G, b, logf, par = chars(tb, q)
    bl = B.B_lemma(logf, par, G.omega_2q)
    i = int(np.argmax(b / bl))
    dqm = B.B_q(math.log(q))
    msg = "       T'=2^%d q'=%-8d max b = %.6e (note %.6e)" % (tb, q, b.max(), bq)
    ok = abs(b.max() / bq - 1) < 2e-6
    if dl is not None:
        msg += "   Lemma B at the argmax of the ratio: b = %.6e, delta = %.6e (note %.6e), ratio %.4f" % (b[i], bl[i], dl, b[i] / bl[i])
        ok &= abs(bl[i] / dl - 1) < 2e-5
    if dq is not None:
        msg += "   Cor. B1: %.6e (note %.6e)" % (dqm, dq)
        ok &= abs(dqm / dq - 1) < 2e-5
    print(msg + "   " + ("ok" if ok else "DIFFERENT"))
    if tb == 26:
        CACHE.pop(26, None)
T, B, G, b, logf, par = chars(16, 55)
bl = B.B_lemma(logf, par, G.omega_2q)
i = int(np.argmax(b / bl))
print("       T'=2^16 q'=55: character of conductor %d, parity %d: b = %.6e (note 7.942770e-03), delta = %.6e (note 4.257510e-02)"
      % (round(math.exp(logf[i])), par[i], b[i], bl[i]))
print("    [%.0fs]" % (time.time() - t0))

print("(b) F5: real characters (p/q) for random primes q = 1 mod 4 near 2^61, T' = 2^16")
T, pr, podd, w, B = setup(16)
Z = w.sum()
random.seed(20261127)
def is_prime_big(n):                  # Miller-Rabin with fixed bases, deterministic below 3.3e24
    if n % 2 == 0:
        return n == 2
    d = n - 1; s = 0
    while d % 2 == 0:
        d //= 2; s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if a % n == 0:
            continue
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
plist = [int(p) for p in podd]
vals = []
nq = 1500
while len(vals) < nq:
    q = random.getrandbits(61) | (1 << 60) | 1
    q -= (q % 4) - 1 if q % 4 == 3 else 0
    if q % 4 != 1 or not is_prime_big(q):
        continue
    h = (q - 1) // 2
    chi = np.array([1.0 if pow(p, h, q) == 1 else -1.0 for p in plist])       # (p/q) = (q/p), conductor q, even
    vals.append(float(np.sum(chi * w)) / Z)
vals = np.array(vals)
lq = 61 * math.log(2)
bA = B.A_lemma(np.array([lq]), np.array([0]), 0)[0]
bB = B.B_lemma(np.array([lq]), np.array([0]), 2)[0]
rs = math.sqrt(float(np.sum(w * w))) / Z
print("    %d characters, log q ~ %.1f (log T' = %.2f): mean of N/D = %+.5f (random-sign model: 0 +- %.5f), rms of N/D about its mean = %.5f (random-sign model %.5f)"
      % (nq, lq, B.L, vals.mean(), rs / math.sqrt(nq), vals.std(), rs))
print("    (the Chebyshev-type bias of real characters, about -3 PP/D = %.5f for q << T', is absent for q >> T': the mean is 0 within sampling error)" % (-3 * B.B_PP / Z))
print("    max b = %.5f;  Lemma A (2.1) bound %.4f, Lemma B bound %.4f;  largest ratio %.4f (A), %.4f (B)" % (np.abs(vals).max(), bA, bB, np.abs(vals).max() / bA, np.abs(vals).max() / bB))
print("    [%.0fs]" % (time.time() - t0))
