#!/usr/bin/env python3
"""List the small odd composites that reach the random rounds according to a4_indep.py
(no trial division), for each of the three fixed chains."""
import sys
import a4_indep as A

def reach(n, B=None):
    """returns dict chain -> fixed_chain result, plus parameters, or None when the screen stops n."""
    sc = A.screen(n, B=B, trial=False)
    if sc["status"] != "ok":
        return None
    a = A.least_nonresidue_prime(n)
    c = A.discriminant(n, a)
    t = A.least_t(n, c)
    out = {"a": a, "c": c, "t": t, "Qm": sc["Qm"], "Qp": sc["Qp"]}
    for chain in ("scalar", "ring", "scalar+torus"):
        out[chain] = A.fixed_chain(n, a, c, t, sc["Qm"], sc["Qp"], chain)
    return out

if __name__ == "__main__":
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    cnt = {"scalar": 0, "ring": 0, "scalar+torus": 0}
    for n in range(lo | 1, hi, 2):
        if A.is_small_prime(n) or A.is_square(n):
            continue
        r = reach(n)
        if r is None:
            continue
        tags = []
        for chain in ("scalar", "ring", "scalar+torus"):
            fc = r[chain]
            if fc["status"] == "ok":
                cnt[chain] += 1
                lm = {q: v for q, (v, g) in fc["minus"].items()}
                lp = {q: v for q, (v, g) in fc["plus"].items()}
                tags.append("%s[-:%s +:%s]" % (chain, A._fmt_levels(lm), A._fmt_levels(lp)))
        if tags:
            print(n, "a=%d c=%d t=%d" % (r["a"], r["c"], r["t"]), " ".join(tags))
    print("#", cnt, file=sys.stderr)
