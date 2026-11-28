#!/usr/bin/env python3
"""t2_big.py -- CRT calculator (T2) on extremal inputs above 2^64 and on large semiprimes.

Every residue modulo each prime factor is visited by localbf.c (direct mode for
q <= 3e6, generator-order mode above; see localbf.c for what is checked), the global
counts are assembled by the Chinese remainder theorem, and the resulting exact
acceptance probability is compared with the closed formula.
"""
import sys
import time
from fractions import Fraction

import calc

CASES = [
    # (label, prime factors)
    ("audit S7 example > 2^64", (18671, 728131, 1359493391)),
    ("audit Phi4 example > 2^64", (7573, 2127733, 1150951573)),
    ("audit Phi8 example > 2^64", (18049, 703873, 1588025473)),
    ("referee: smaller Phi4 example > 2^64", (33301, 752581, 737108821)),
    ("referee: smaller Phi8 example > 2^64", (53617, 4664593, 74258161)),
    ("referee: second S7 example > 2^64", (89119, 980299, 213081139)),
    ("(x+1)(3x+1)(5x+1), x=1073262 (first S7 member > 2^64)", (1073263, 3219787, 5366311)),
    ("(x+1)(3x+1)(5x+1), x=1072212 (first Phi4 member > 2^64)", (1072213, 3216637, 5361061)),
    ("(x+1)(3x+1)(5x+1), x=1117032 (Phi8)", (1117033, 3351097, 5585161)),
]


def semiprimes():
    out = []
    # p(2p-1), p(4p-3), p(6p-5), (2p+1)/3 * p, p(8p-7) with p > 10^6, one per branch where it exists
    for name, a, c in (("q=2p-1", 1, 2), ("q=4p-3", 1, 4), ("q=6p-5", 1, 6), ("3q=2p+1", 3, 2), ("q=8p-7", 1, 8), ("q=10p-9", 1, 10)):
        found = {}
        w = 1_000_000 // a + 1
        while len(found) < 3 and w < 3_000_000:
            p, q = 1 + a * w, 1 + c * w
            if calc.is_prime(p) and calc.is_prime(q):
                N = p * q
                b = "Phi8" if N % 8 == 1 else ("Phi4" if N % 8 == 5 else "S7")
                found.setdefault(b, (p, q))
            w += 1
        for b, (p, q) in sorted(found.items()):
            # p > 10^6; N > 10^12 except for 3q = 2p + 1, where q < p and N is about 6.7e11
            out.append(("semiprime %s, %s, p > 10^6" % (name, b), (p, q)))
    return out


def main():
    bad = 0
    for label, ps in CASES + semiprimes():
        N = 1
        for p in ps:
            assert calc.is_prime(p)
            N *= p
        fac = {p: 1 for p in ps}
        s = calc.v2(N - 1)
        b = "Phi8" if N % 8 == 1 else ("Phi4" if N % 8 == 5 else "S7")
        t0 = time.time()
        rec = calc.crt_record(N, fac, kmax=min(s, 4))
        t3 = calc.formula_record(N, fac)
        same = calc.line_of(rec) == calc.line_of(t3, kcap=min(s, 4))
        if not same:
            bad += 1
        if b == "S7":
            v = Fraction(rec["L"], rec["phi"]) ** 7
            extra = "liars/phi = %s" % Fraction(rec["L"], rec["phi"])
        else:
            v = calc.acc_spec(rec, b)
            k = 3 if b == "Phi8" else 2
            lv = rec["levels"][k]
            extra = "first round %s, later rounds %s (same for all %d anchor sets: %s)" % (
                Fraction(rec["nE1"], rec["M"]), Fraction(lv["smax"], rec["M"]) if rec["M"] else 0, lv["norb"], lv["smin"] == lv["smax"])
        print("%s\n    N = %d = %s (%d bits, s=%d, %s) prescreen %s\n    T2 acceptance %s = %.6e; %s; modes %s; T2 line == T3 line: %s  [%.0f s]" % (
            label, N, "*".join(map(str, ps)), N.bit_length(), s, b, calc.prescreen(N), v, float(v), extra,
            rec["modes"], same, time.time() - t0))
        sys.stdout.flush()
    print("disagreements T2 vs T3: %d" % bad)


if __name__ == "__main__":
    main()
