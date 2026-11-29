#!/usr/bin/env python3
"""
scan_reach.py LO HI [--ring]

Lists the odd composite non-square n in [LO, HI) whose fixed chain passes, i.e. the
composites that reach the random rounds of A4 (no trial division).

Default: the scalar chain (base a).  A cheap necessary condition is used as a
prefilter (a^((n-1)/2) = -1 mod n), then the whole step 3 of PROOF.md is run with
a4_indep.py on the lists Q_-, Q_+ of the screen (bound 2048 for small n).
--ring : instead test the ring chain (z0^n = conj(z0) as prefilter) and the
         scalar+torus chain for every n; much slower.
Output lines:  n  a c t  chain  kept- | kept+
"""
import sys, math
import a4_indep as A


def sieve_composite_flags(hi):
    s = bytearray([1]) * hi
    s[0:2] = b"\x00\x00"
    for i in range(2, math.isqrt(hi - 1) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(range(i * i, hi, i)))
    return s            # s[i] = 1 iff i prime


def main():
    lo, hi = int(sys.argv[1]), int(sys.argv[2])
    ring_mode = "--ring" in sys.argv
    isprime = sieve_composite_flags(hi)
    small = A.primes_upto(4095)
    found = 0
    for n in range(lo | 1, hi, 2):
        if isprime[n]:
            continue
        r = math.isqrt(n)
        if r * r == n:
            continue
        a = None
        for p in small:
            if A.jacobi(p, n) == -1:
                a = p
                break
        if a is None:
            continue
        c = A.discriminant(n, a)
        chains = []
        if not ring_mode:
            if pow(a, (n - 1) // 2, n) != n - 1:
                continue
            chains = ["scalar"]
        else:
            t = A.least_t(n, c, tmax=4095)
            if t is None:
                continue
            ring = A.QuadRing(n, c)
            z0 = (t, 1)
            w = ring.pow(z0, n)
            frob = (w == (t, n - 1))
            # scalar+torus needs a^((n-1)/2) = -1; ring needs the Frobenius relation of z0
            if frob:
                chains.append("ring")
            if pow(a, (n - 1) // 2, n) == n - 1:
                chains.append("scalar+torus")
            if not chains:
                continue
        sc = A.screen(n, trial=False)
        if sc["status"] != "ok":
            continue
        t = A.least_t(n, c, tmax=4095)
        for chain in chains:
            fc = A.fixed_chain(n, a, c, t if t else 1, sc["Qm"], sc["Qp"], chain)
            if fc["status"] != "ok":
                continue
            lm = {q: v for q, (v, g) in fc["minus"].items()}
            lp = {q: v for q, (v, g) in fc["plus"].items()}
            print(n, a, c, t, chain, A._fmt_levels(lm), "|", A._fmt_levels(lp), flush=True)
            found += 1
    print("# scanned [%d,%d): %d hits" % (lo, hi, found), file=sys.stderr)


if __name__ == "__main__":
    main()
