#!/usr/bin/env python3
"""Independent re-check of the whole test-vector corpus.

Pure Python: built-in integers, pow(), math.gcd/isqrt, hashlib, json.
No library primality routine is used.  Exits non-zero on any failure.

Primality certificates (JSON, recursive):
  trial_division : {"n"}                n < 2^40, no divisor d with 2 <= d <= isqrt(n).
  pocklington    : {"n", "factors": [{"e", "a", "cert"}]}
                   q = cert.n is certified prime, F = prod q^e divides n-1, F^2 > n,
                   and for each q: a^(n-1) = 1 (mod n), gcd(a^((n-1)/q) - 1, n) = 1.
                   (Pocklington's theorem; with one factor this is Maurer's form.)
  proth          : {"n", "k", "m", "a"}  n = k*2^m + 1, k < 2^m, a^((n-1)/2) = -1 (mod n).
  flint_is_prime : {"n", "flint_version"} used ONLY for the three factors of Arnault's number.
                   This is a library proof (FLINT fmpz_is_prime), not checkable with pow() alone.
                   The verifier checks a^(n-1) = 1 for a = 2..13 as a consistency test and, if the
                   helper tools/flint_prove is built, re-runs it; such factors are counted separately.

Usage: python3 verify_vectors.py [--skip-size BITS]   (skip records above BITS, for quick runs)
"""
import glob, hashlib, json, math, os, sys, time
from fractions import Fraction

sys.set_int_max_str_digits(0)

ROOT = os.path.dirname(os.path.abspath(__file__))
failures = []
ncerts = 0
nlib = 0
memo = {}
LIB_ALLOWED = {"arnault_397"}
current_id = [None]


def fail(rid, msg):
    failures.append(f"{rid}: {msg}")
    print(f"FAIL {rid}: {msg}", flush=True)


def check_cert(c):
    """Returns the certified prime, or raises ValueError."""
    global ncerts, nlib
    n = int(c["n"], 16)
    if c["n"] in memo:
        return n
    t = c["type"]
    if t == "trial_division":
        if not (2 <= n < (1 << 40)):
            raise ValueError("trial_division out of range")
        if n % 2 == 0 and n != 2:
            raise ValueError("even")
        d = 3
        r = math.isqrt(n)
        while d <= r:
            if n % d == 0:
                raise ValueError(f"{n} divisible by {d}")
            d += 2
    elif t == "pocklington":
        if n < 3 or n % 2 == 0:
            raise ValueError("bad n")
        F = 1
        for f in c["factors"]:
            q = check_cert(f["cert"])
            e, a = f["e"], f["a"]
            # A float or negative exponent would turn F into a float, and the two tests on F
            # below would then pass for composites.
            if type(e) is not int or e < 1 or type(a) is not int:
                raise ValueError("e must be a positive integer and a an integer")
            F *= q ** e
            if (n - 1) % q:
                raise ValueError("q does not divide n-1")
            b = pow(a, (n - 1) // q, n)
            if pow(b, q, n) != 1:
                raise ValueError(f"a^(n-1) != 1 for a={a}")
            if math.gcd(b - 1, n) != 1:
                raise ValueError(f"gcd condition fails for a={a}, q={q}")
        if (n - 1) % F:
            raise ValueError("F does not divide n-1")
        if F * F <= n:
            raise ValueError("F^2 <= n")
    elif t == "flint_is_prime":
        if current_id[0] not in LIB_ALLOWED:
            raise ValueError("library-proof certificate outside the Arnault record")
        if any(pow(a, n - 1, n) != 1 for a in range(2, 14)):
            raise ValueError("Fermat consistency test fails")
        tool = os.path.join(ROOT, "tools", "flint_prove")
        if os.path.exists(tool):
            import subprocess
            out = subprocess.run([tool, str(n)], capture_output=True, text=True).stdout.split()
            if len(out) < 2 or out[1] != "1":
                raise ValueError("flint_prove does not confirm primality")
        else:
            print(f"NOTE {current_id[0]}: tools/flint_prove is not built, so this {n.bit_length()}-bit "
                  "library certificate was accepted on the Fermat tests alone", flush=True)
        nlib += 1
        memo[c["n"]] = True
        return n
    elif t == "proth":
        k, m, a = int(c["k"], 16), c["m"], c["a"]
        if n != k * (1 << m) + 1 or not (0 < k < (1 << m)):
            raise ValueError("not a Proth number")
        if pow(a, (n - 1) // 2, n) != n - 1:
            raise ValueError("a^((n-1)/2) != -1")
    else:
        raise ValueError("unknown certificate type " + t)
    memo[c["n"]] = True
    ncerts += 1
    return n


def v2(x):
    return (x & -x).bit_length() - 1


def sprp(n, a):
    s = v2(n - 1); d = (n - 1) >> s
    x = pow(a, d, n)
    if x == 1 or x == n - 1:
        return True
    for _ in range(s - 1):
        x = x * x % n
        if x == n - 1:
            return True
    return False


def monier(N, fac):
    s = v2(N - 1); d = (N - 1) >> s
    w = len(fac)
    k = min(v2(p - 1) for p, e in fac)
    g = 1
    for p, e in fac:
        g *= math.gcd(d, (p - 1) >> v2(p - 1))
    return g * (1 + ((1 << (w * k)) - 1) // ((1 << w) - 1))


def small_primes(limit):
    return [p for p in range(2, limit) if all(p % d for d in range(2, math.isqrt(p) + 1))]


PR = small_primes(400)


def check_common(r, seen):
    rid = r["id"]
    if rid in seen:
        fail(rid, "duplicate id")
    seen.add(rid)
    h = r["hex"]
    if h != h.lower() or h.startswith("0x"):
        fail(rid, "hex not lowercase without prefix")
    N = int(h, 16)
    if hashlib.sha256(h.encode()).hexdigest() != r["sha256_hex"]:
        fail(rid, "sha256 mismatch")
    if r["bits"] != N.bit_length():
        fail(rid, "bits mismatch")
    if r["mod8"] != N % 8:
        fail(rid, "mod8 mismatch")
    try:
        txt = open(os.path.join(ROOT, "dec", rid + ".txt")).read()
        if txt != str(N) + "\n":
            fail(rid, "decimal file mismatch")
    except OSError:
        fail(rid, "decimal file missing")
    return N


def check_prime(r, N):
    rid = r["id"]
    c = r["certificate"]
    if int(c["n"], 16) != N:
        fail(rid, "certificate is for a different n")
        return
    check_cert(c)
    if r.get("v2_nm1") is not None and v2(N - 1) != r["v2_nm1"]:
        fail(rid, "v2(N-1) mismatch")
    if rid.startswith("prime_"):
        _, b, cls, _ = rid.split("_")
        if N.bit_length() != int(b):
            fail(rid, "top bit / size")
        want = {"v3": (3, None), "m5": (2, 5), "m3": (1, 3), "m7": (1, 7)}.get(cls)
        if want is None:
            want = (int(cls[1:]), None)
        if v2(N - 1) != want[0] or (want[1] is not None and N % 8 != want[1]):
            fail(rid, "residue class")
        # N-1 is not smooth: its certified factor exceeds sqrt(N)
        if r["certificate"]["type"] == "pocklington":
            q = int(r["certificate"]["factors"][0]["cert"]["n"], 16)
            if q * q <= N:
                fail(rid, "large factor of N-1 not above sqrt(N)")
    if rid.startswith("proth_"):
        M = 1
        for p in small_primes(1005):
            if 3 <= p <= 1004:
                M *= p
        if N != 653 * M * (1 << 1536) + 1 or c["type"] != "proth" or c["a"] != 1019:
            fail(rid, "not the specified P / base")


def check_composite(r, N):
    rid = r["id"]
    fac = []
    prodN = 1
    for f in r["factors"]:
        p, e = int(f["p"], 16), f["e"]
        if int(f["certificate"]["n"], 16) != p:
            fail(rid, "factor certificate mismatch"); return
        check_cert(f["certificate"])
        fac.append((p, e))
        prodN *= p ** e
    if prodN != N:
        fail(rid, "factorization does not multiply to N"); return
    if len(set(p for p, e in fac)) != len(fac):
        fail(rid, "repeated prime in factor list")
    if sum(e for p, e in fac) < 2:
        fail(rid, "not composite")
    if "strong_liar_count" in r:
        c = monier(N, fac)
        if str(c) != r["strong_liar_count"]:
            fail(rid, "strong liar count mismatch")
        if float(Fraction(c, N - 1)) != r["strong_liar_density"]:
            fail(rid, "strong liar density mismatch")
        if N < 2_000_000:
            bf = sum(1 for a in range(1, N) if sprp(N, a))
            if bf != c:
                fail(rid, f"brute-force liar count {bf} != {c}")
    ps = sorted(p for p, e in fac)
    kind = r["kind"]
    if r.get("carmichael"):
        if any(e != 1 for p, e in fac) or len(fac) < 3 or any((N - 1) % (p - 1) for p, e in fac):
            fail(rid, "Korselt criterion fails")
    if r.get("all_factors_3mod4") and any(p % 4 != 3 for p in ps):
        fail(rid, "a factor is not 3 mod 4")
    fam = r.get("family")
    if fam == "p2p1" and not (len(ps) == 2 and ps[1] == 2 * ps[0] - 1):
        fail(rid, "not p(2p-1)")
    if fam == "p4p3" and not (len(ps) == 2 and ps[1] == 4 * ps[0] - 3):
        fail(rid, "not p(4p-3)")
    if fam == "p2p1" and math.isqrt(8 * N + 1) ** 2 != 8 * N + 1:
        fail(rid, "8N+1 not square")
    if fam == "p4p3" and N % 8 == 1 and math.isqrt(16 * N + 9) ** 2 != 16 * N + 9:
        fail(rid, "16N+9 not square")
    if fam == "chernick":
        m = (ps[0] - 1) // 6
        if ps != [6 * m + 1, 12 * m + 1, 18 * m + 1]:
            fail(rid, "not Chernick form")
    if fam == "carm3mod4":
        M = ps[0] - 1
        if ps != [M + 1, 3 * M + 1, 5 * M + 1]:
            fail(rid, "not (M+1)(3M+1)(5M+1)")
    if fam == "arnault":
        p1 = ps[0]
        if ps != [p1, 313 * (p1 - 1) + 1, 353 * (p1 - 1) + 1] or len(str(N)) != 397:
            fail(rid, "not Arnault's form / not 397 digits")
    if kind == "composite_kfamily":
        k = r["k"]
        if not (len(ps) == 2 and ps[1] - 1 == k * (ps[0] - 1)):
            fail(rid, "q-1 != k(p-1)")
    if kind == "semiprime_balanced":
        if len(fac) != 2 or any(p.bit_length() != N.bit_length() // 2 for p in ps):
            fail(rid, "not balanced")
    if kind == "prime_power":
        if len(fac) != 1 or fac[0][1] not in (2, 3):
            fail(rid, "not p^2 or p^3")
    if "strong_pseudoprime_to_bases" in r:
        for a in r["strong_pseudoprime_to_bases"]:
            if not sprp(N, a):
                fail(rid, f"not a strong pseudoprime to base {a}")
                break
        if fam == "arnault":
            if r["strong_pseudoprime_to_bases"] != [p for p in PR if p < 307]:
                fail(rid, "base list is not all primes below 307")
            if sprp(N, 307) != r["passes_base_307"]:
                fail(rid, "passes_base_307 mismatch")
    if kind == "strong_pseudoprime":
        k = r["k"]
        if r["strong_pseudoprime_to_bases"] != PR[:k]:
            fail(rid, "base list is not the first k primes")
        if sprp(N, r["next_base"]) != r["passes_next_base"] or r["next_base"] != PR[k]:
            fail(rid, "next-base claim mismatch")
        if k <= 2:  # exhaustive minimality check, cheap enough in pure Python
            for n in range(3, N, 2):
                if all(sprp(n, a) for a in PR[:k]) and any(n % d == 0 for d in range(3, math.isqrt(n) + 1, 2)):
                    fail(rid, f"smaller strong pseudoprime {n}")
                    break


def main():
    skip = None
    if "--skip-size" in sys.argv:
        skip = int(sys.argv[sys.argv.index("--skip-size") + 1])
    t0 = time.time()
    seen = set()
    counts = {}
    for path in sorted(glob.glob(os.path.join(ROOT, "*.jsonl"))):
        name = os.path.basename(path)[:-6]
        n = 0
        for line in open(path):
            r = json.loads(line)
            N = int(r["hex"], 16)
            if skip and N.bit_length() > skip:
                continue
            t1 = time.time()
            nf = len(failures)
            current_id[0] = r.get("id")
            try:
                N = check_common(r, seen)
                if "certificate" in r:
                    check_prime(r, N)
                else:
                    check_composite(r, N)
            except (ValueError, KeyError) as e:
                fail(r.get("id", "?"), f"{type(e).__name__}: {e}")
            n += 1
            print(f"{'ok  ' if len(failures) == nf else 'BAD '} {r['id']:28s} {N.bit_length():6d} bits  {time.time() - t1:7.2f}s", flush=True)
        counts[name] = n
    dec = len(glob.glob(os.path.join(ROOT, "dec", "*.txt")))
    if skip is None and dec != len(seen):
        fail("dec/", f"{dec} decimal files but {len(seen)} records")
    total = sum(counts.values())
    print("counts: " + ", ".join(f"{k}={v}" for k, v in counts.items()))
    print(f"SUMMARY: {total} records, {ncerts} pow()-checkable primality certificates verified, {nlib} library proofs (FLINT, Arnault factors), {len(failures)} failures, {time.time() - t0:.0f}s")
    sys.exit(1 if failures else 0)


if __name__ == "__main__":
    main()
