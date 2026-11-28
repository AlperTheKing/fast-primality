#!/usr/bin/env python3
"""
Referee 2, script 5 (HEURISTIC, not part of any proof): what size should max_chi b(chi) have?

Explicit formula (B, Prop. 4.1/6.1), main term:   N(chi)/D  ~  -(k/sqrt T) * sum_rho c_rho T^{i gamma},
   c_rho = 6/|rho(rho+1)(rho+2)|,  k = [J/(T^2.5/L)] / [D/(T^3/L)]   (k -> 1 slowly; 1.03 at T = 2^64).
Model for q <= T: the phases T^{i gamma} are independent and uniform, the zeros of L(s,chi) have the
density (1/2pi) log(q|gamma|/2pi) d gamma, and there are about q characters.  Then
   sup  = sum |c_rho|             (what a GRH bound of the type of Lemma B must dominate),
   rms  = (sum |c_rho|^2)^(1/2),
   max over q characters ~ x* with  Lambda*(x*) = log q,  Lambda(s) = sum_rho log I_0(s c_rho)  (large deviations).
Model for q >> T: chi(p) independent uniform on the unit circle for the primes p < T:
   rms b = (sum w(p)^2)^(1/2) / sum w(p),   max over q characters ~ rms * sqrt(log q).
The script evaluates both models and compares them with the measurements of r2_attack.py (ladder F4).
"""
import math
import numpy as np
from scipy import integrate, special, optimize

def c(g):
    return 6.0 / np.sqrt((0.25 + g * g) * (2.25 + g * g) * (6.25 + g * g))

def dens(g, logq):
    """zeros per unit gamma (one sign): (1/2pi) log(q|gamma|/2pi), cut at 0; logq=None: (1/2pi) per unit log q"""
    if logq is None:
        return np.full_like(g, 1 / (2 * math.pi))
    return np.maximum(0.0, (logq + np.log(np.maximum(np.abs(g), 1e-300)) - math.log(2 * math.pi)) / (2 * math.pi))

G = np.concatenate((np.linspace(0, 50, 200001), np.linspace(50, 5000, 400001)[1:]))

def integ(f):
    return 2 * integrate.trapezoid(f, G)          # even integrand, both signs

def model(logq):
    d = dens(G, logq)
    scale = 1.0 if logq is not None else None
    sup = integ(d * c(G))
    var = integ(d * c(G) ** 2)
    lam = lambda s: integ(d * (np.log(special.i0e(s * c(G))) + s * c(G)))
    dlam = lambda s: integ(d * c(G) * special.i1e(s * c(G)) / special.i0e(s * c(G)))
    target = 1.0 if logq is None else logq
    # Lambda*(x(s)) = s x(s) - Lambda(s) with x(s) = Lambda'(s); increasing in s
    f = lambda s: s * dlam(s) - lam(s) - target
    s_star = optimize.brentq(f, 1e-3, 1e4)
    return sup, var, dlam(s_star), s_star

print("r2_heuristic.py  (heuristic model, see docstring)")
sup, var, x, s = model(None)
print("asymptotic (density log q/2pi):  sup/log q = %.5f (= 6*0.17599),  variance/log q = %.5f (= 9/5),  max/log q = %.5f  => theta* = max/sup = %.4f"
      % (sup, var, x, x / sup))
print()
print("with the density (1/2pi) log(q|gamma|/2pi):")
print("   %8s %10s %10s %10s %10s" % ("log q", "sup", "rms", "max", "max/sup"))
rows = {}
for lq in (1.609, 4.875, 6.938, 9.016, 11.09, 13.865, 16.637, 20.0, 30.0, 44.36, 100.0, 1000.0):
    sup, var, x, s = model(lq)
    rows[lq] = (sup, math.sqrt(var), x)
    print("   %8.3f %10.4f %10.4f %10.4f %10.4f" % (lq, sup, math.sqrt(var), x, x / sup))
print()
# comparison with the ladder of r2_attack.py at T' = 2^24 (values copied from r2_attack_T24.out) and the factor k there
k24 = 1.330568 / (1 / 0.883745 * (1 + 0.0))     # J/(T^2.5/L) divided by D/(T^3/L); D0/(T^3/L) = 1/0.883745 (B's Den0/D0)
meas = {1.609: (1.8188, 1.0532), 4.875: (4.4782, 1.8964), 6.938: (6.0107, 2.7244), 9.016: (8.2012, 3.4193), 11.09: (10.0704, 3.9342),
        13.865: (12.1585, 4.5951), 16.637: (15.1565, 5.1302)}
print("comparison at T' = 2^24 (k = %.4f): measured max*sqrtT and rms*sqrtT over all chi mod q (prime q) against the model" % k24)
print("   %8s | %10s %10s | %10s %10s | %10s" % ("log q", "max meas", "max model", "rms meas", "rms model", "sup model"))
for lq in sorted(meas):
    sup, rms, x = rows[lq]
    print("   %8.3f | %10.3f %10.3f | %10.3f %10.3f | %10.3f" % (lq, meas[lq][0], k24 * x, meas[lq][1], k24 * rms, k24 * sup))
print()
# extrapolation to T = 2^64
k64 = 1.0774984557 / 1.04393            # J/(T^2.5/L) and D ~ 1.04393 T^3/L (A, section 4.8)
L64 = 64 * math.log(2)
print("extrapolation to T = 2^64 (k = %.4f), q <= T:" % k64)
for lq in (20.0, 30.0, 44.36):
    sup, rms, x = rows[lq]
    bA = 1.465 * lq + 8.1; bB = 1.3023 * lq + 10.9
    print("   log q = %6.2f: model max of 2^32*b = %.2f (sup %.2f);  bound A %.2f, bound B %.2f;  model/bound: A %.3f, B %.3f"
          % (lq, k64 * x, k64 * sup, bA, bB, k64 * x / bA, k64 * x / bB))
rms64 = math.sqrt(9 * 1.0515 * L64 / 5) / 1.04393
print("for q >> T = 2^64 (random model): rms of 2^32*b = %.3f; max over q characters ~ rms*sqrt(log q):" % rms64)
for bits in (1024, 4096, 16384, 131072):
    lq = bits * math.log(2)
    mx = rms64 * math.sqrt(lq)
    print("   log2 q = %6d: model max of 2^32*b ~ %.1f (b ~ %.2e);  bound A %.1f, bound B %.1f;  bound/model: A %.1f, B %.1f"
          % (bits, mx, mx / 2 ** 32, 1.465 * lq + 8.1, 1.3023 * lq + 10.9, (1.465 * lq + 8.1) / mx, (1.3023 * lq + 10.9) / mx))
