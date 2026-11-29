#!/usr/bin/env python3
"""
Composites that pass the deterministic part of A4 (fixed chain and plan) and reach the
random rounds, found by running the review binary on candidate lists.

Usage: find_reaching.py FAMILY OUTFILE [args]
Families:
  all LO HI            every odd n in [LO, HI]
  pq  PMAX KMAX        n = p q with q = k (p-1) + 1 or q = k (p+1) + 1 or k (p+1) - 1, p < PMAX
  pqr PMAX             n = p q r, p < q < r < PMAX
  wief                 n = p^2 m for Wieferich-type pairs (base, p)
  big BITS COUNT       n = p q, q = k(p-1)+1, p of BITS bits (rich scalar anchors)
"""
import sys, subprocess, random, math, itertools

A4 = "./a4"


def is_prime(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37):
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


def run(nums, opts):
    """returns list of (n, verdict, why) for inputs whose verdict came from the random rounds"""
    inp = "\n".join(str(x) for x in nums) + "\n"
    p = subprocess.run([A4, "-v", "--no-trial", "--seeded"] + opts, input=inp, capture_output=True, text=True)
    res = []
    lines = p.stdout.splitlines()
    assert len(lines) == len(nums), (len(lines), len(nums), p.stderr[:200])
    for n, l in zip(nums, lines):
        verdict = l.split(" ", 1)[0]
        why = l.split("why=", 1)[1] if "why=" in l else ""
        fb = "fallback=1" in l
        if fb:
            continue
        if "round" in why or (verdict == "probable-prime"):
            res.append((n, verdict, why))
    return res


def gen(fam, args):
    if fam == "all":
        lo, hi = int(args[0]) | 1, int(args[1])
        return list(range(lo, hi + 1, 2))
    if fam == "pq":
        pmax, kmax = int(args[0]), int(args[1])
        out = set()
        for p in range(3, pmax, 2):
            if not is_prime(p):
                continue
            for k in range(1, kmax + 1):
                for q in (k * (p - 1) + 1, k * (p + 1) + 1, k * (p + 1) - 1):
                    if q > p and is_prime(q):
                        out.add(p * q)
        return sorted(out)
    if fam == "pqr":
        pmax = int(args[0])
        ps = [p for p in range(3, pmax, 2) if is_prime(p)]
        return sorted(a * b * c for a, b, c in itertools.combinations(ps, 3))
    if fam == "wief":
        pairs = [(3, 11), (7, 5), (11, 71), (13, 863), (17, 3), (19, 3), (19, 7), (19, 13), (19, 43), (23, 13),
                 (31, 7), (31, 79), (37, 3), (41, 29), (43, 5), (47, 53), (53, 3), (53, 47), (59, 2777), (67, 7),
                 (67, 47), (71, 3), (71, 47), (73, 3), (79, 7), (83, 4871), (89, 3), (89, 13), (97, 7)]
        out = set()
        for a, p in pairs:
            assert pow(a, p - 1, p * p) == 1, (a, p)
            for m in range(3, 400000, 2):
                if m % p:
                    out.add(p * p * m)
        return sorted(out)
    if fam == "big":
        bits, count = int(args[0]), int(args[1])
        rng = random.Random(bits * 7919 + count)
        out = set()
        tries = 0
        while len(out) < count and tries < 2000000:
            tries += 1
            # p - 1 smooth-ish: product of small primes times a random cofactor
            sm = 1
            for q in (2, 3, 5, 7, 11, 13):
                sm *= q ** rng.randint(0 if q > 2 else 1, 2)
            lo = (1 << (bits - 1)) // sm + 1
            p = sm * rng.randrange(lo, 2 * lo) + 1
            if not is_prime(p):
                continue
            k = rng.randrange(2, 60)
            q = k * (p - 1) + 1
            if is_prime(q):
                out.add(p * q)
        return sorted(out)
    raise SystemExit("unknown family")


def main():
    fam, outfile = sys.argv[1], sys.argv[2]
    nums = gen(fam, sys.argv[3:])
    print(f"{fam}: {len(nums)} candidates", flush=True)
    found = {}
    for opts in ([], ["-S"], ["-J"]):
        for k in ("2", "8", "20", "40", "64", "128"):
            for chunk in range(0, len(nums), 400000):
                part = nums[chunk:chunk + 400000]
                for n, verdict, why in run(part, opts + ["-k", k]):
                    if is_prime(n):
                        continue
                    found.setdefault(n, set()).add((" ".join(opts) or "A") + "/k" + k)
    with open(outfile, "w") as f:
        for n in sorted(found):
            f.write(f"{n} {' '.join(sorted(found[n]))}\n")
    print(f"{len(found)} composites reach the random rounds -> {outfile}")


if __name__ == "__main__":
    main()
