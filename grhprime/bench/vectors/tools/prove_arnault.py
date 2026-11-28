#!/usr/bin/env python3
"""Recursive N-1 (Pocklington) certificates for the three factors of Arnault's number.

n-1 is partially factored with tools/factor_smooth (FLINT ECM); a factor is
used only after it is itself certified recursively.  sympy.isprime is used
only to decide which cofactors are worth recursing on; the resulting
certificates are re-checked by verify_vectors.py with pow() alone.
Writes raw/arnault_certs.json (keyed by lowercase hex of each factor).
"""
import json, math, os, subprocess, sys
from sympy import isprime

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(HERE)
P1 = 29674495668685510550154174642905332730771991799853043350995075531276838753171770199594238596428121188033664754218345562493168782883


def smooth(n, bits):
    out = subprocess.run([os.path.join(HERE, "factor_smooth"), str(n), str(bits)], capture_output=True, text=True, check=True).stdout
    return [(int(w[1]), int(w[2])) for w in (l.split() for l in out.splitlines())]


def witness(n, q):
    for a in range(2, 1000):
        if pow(a, n - 1, n) != 1:
            raise ValueError("composite")
        if math.gcd(pow(a, (n - 1) // q, n) - 1, n) == 1:
            return a
    raise ValueError("no witness")


def prove(n, depth=0):
    if n < (1 << 40):
        return {"type": "trial_division", "n": format(n, "x")}
    print("  " * depth + f"proving {len(str(n))}-digit", flush=True)
    for bits in (40, 60, 80, 100, 120):
        fac = smooth(n - 1, bits)
        F, used = 1, []
        for p, e in fac:
            if isprime(p):
                F *= p ** e
                used.append((p, e))
        if F * F > n:
            break
    else:
        raise RuntimeError(f"could not factor enough of n-1 for {n}")
    # use the smallest set of factors (largest first) whose product squared exceeds n
    used.sort(key=lambda t: -t[0])
    sel, G = [], 1
    for p, e in used:
        sel.append((p, e)); G *= p ** e
        if G * G > n:
            break
    factors = [{"e": e, "a": witness(n, p), "cert": prove(p, depth + 1)} for p, e in sel]
    return {"type": "pocklington", "n": format(n, "x"), "factors": factors}


def main():
    ps = [P1, 313 * (P1 - 1) + 1, 353 * (P1 - 1) + 1]
    certs = {}
    for p in ps:
        certs[format(p, "x")] = prove(p)
    with open(os.path.join(ROOT, "raw", "arnault_certs.json"), "w") as f:
        json.dump(certs, f)
    print("ok")


if __name__ == "__main__":
    main()
