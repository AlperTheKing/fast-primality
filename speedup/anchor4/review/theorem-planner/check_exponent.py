#!/usr/bin/env python3
"""Reviewer's check of the printed exponent against PROOF.md section 6 (exact arithmetic).

usage: check_exponent.py inputs.txt [binary]
For every input, target K in {64,128,256} (plus a few odd K) and mode in {default,-S,-J}
(plus --no-sqft3) the -v line of the reviewer's own binary is parsed and
  * bits is compared with the bit length;
  * the anchor lists sa/ta are checked (q prime, q^kappa | n-1 resp. n+1, level caps) and
    dm, dp and the ring credit D of PROOF.md step 4 are recomputed from them;
  * e = min(rows of Lemma 4, Omega>=5 term) is recomputed exactly (integers / Fractions)
    from D, ring, dm, scalar and the bit length; flags: printed E > floor(e), E < K;
  * fallback lines: section 6.3 (SQFT3: largest E with 2^(E+4) <= 331776^t; MR: 2*rounds);
  * the verdict is compared with the reviewer's own Miller-Rabin;
  * every configuration is run twice (OS coins) and the plan fields must be identical.
"""
import subprocess, sys, os, re
from fractions import Fraction
from math import floor

sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__))
BIN = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, "a4")

ROWS = [  # (Omega, omega, tau, alpha):  F <= 2^tau * n^-alpha   (Damgard-Frandsen Lemma 36, read from the report)
    (2, 2, 1, Fraction(2, 3)), (3, 1, 0, Fraction(4, 3)), (3, 2, 0, Fraction(2, 3)), (3, 3, 1, Fraction(2, 5)),
    (4, 2, 1, Fraction(10, 9)), (4, 3, 1, Fraction(2, 3)), (4, 4, 1, Fraction(2, 15)),
]

def floor_log2(x):
    assert x >= 1
    return x.bit_length() - 1

def exponent(bits, D, R, d, r):
    """floor of the e of the Theorem; exact"""
    best = None
    which = None
    for Om, om, tau, alpha in ROWS:
        delta = max(0, floor(alpha * (bits - 1)) - tau)
        val = R * delta + floor_log2(D ** (R * (om - 1)) * d ** (r * (Om - 1)))
        if best is None or val < best:
            best, which = val, (Om, om)
    v5 = floor_log2(D ** (4 * R) * d ** (4 * r))
    if v5 < best:
        best, which = v5, (5, 5)
    return best, which

def is_prime_small(q):
    if q < 2:
        return False
    i = 2
    while i * i <= q:
        if q % i == 0:
            return False
        i += 1
    return True

def mr(n):
    if n < 2:
        return False
    for p in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71):
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71):
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True

def anchor_bound(bits):
    b = bits * bits / 48.0
    return int(min(max(b, 2048), 1048576))

def parse(line):
    f = {"verdict": line.split()[0]}
    m = re.search(r"error<=2\^-(\d+)", line)
    f["E"] = int(m.group(1)) if m else None
    for key in ("bits", "a", "c", "chain", "t", "sa", "ta", "dm", "dp", "D", "ring", "scalar", "fallback"):
        m = re.search(r"\b%s=(\S+)" % key, line)
        f[key] = m.group(1) if m else None
    m = re.search(r"why=(.*)$", line)
    f["why"] = m.group(1).strip() if m else ""
    return f

def anchors(s):
    if s == "-":
        return []
    out = []
    for item in s.split("."):
        q, k = item.split("^")
        out.append((int(q), int(k)))
    return out

def run(flags, nums):
    p = subprocess.run([BIN, "-v", *flags], input="\n".join(str(n) for n in nums) + "\n", capture_output=True, text=True)
    lines = p.stdout.strip().split("\n")
    assert len(lines) == len(nums), (flags, len(lines), len(nums), p.stderr[:300])
    return lines

def main():
    inputs = []
    for line in open(sys.argv[1]):
        tag, n = line.split()
        inputs.append((tag, int(n)))
    nums = [n for _, n in inputs]
    prime = [mr(n) for n in nums]
    sys.stderr.write("inputs %d, primes (own MR) %d\n" % (len(nums), sum(prime)))
    configs = []
    for K in (64, 128, 256):
        for mode in ([], ["-S"], ["-J"]):
            configs.append((K, mode))
    configs += [(65, []), (127, ["-J"]), (129, ["-S"]), (128, ["--no-sqft3"]), (129, ["--no-sqft3", "-S"]), (1, []), (40, []),
                (512, []), (1024, ["-J"])]
    flags_total = 0
    stats = {}
    checked = 0
    tight = 0
    binding = {}
    for K, mode in configs:
        flags = ["-k", str(K), *mode]
        l1 = run(flags, nums)
        l2 = run(flags, nums)
        for (tag, n), isp, a, b in zip(inputs, prime, l1, l2):
            fa, fb = parse(a), parse(b)
            name = "K=%d %s %s n=%d" % (K, " ".join(mode) or "default", tag, n)
            def flag(msg):
                nonlocal flags_total
                flags_total += 1
                print("FLAG", msg, "|", name[:160], "|", a[:300])
            # determinism of the plan (verdict may differ only for composites, never observed)
            keys = ("verdict", "E", "bits", "a", "c", "chain", "t", "sa", "ta", "dm", "dp", "D", "ring", "scalar", "fallback", "why")
            if isp and any(fa[k] != fb[k] for k in keys):
                flag("plan differs between two runs")
            if int(fa["bits"]) != n.bit_length():
                flag("bits")
            says = fa["verdict"] in ("prime", "probable-prime")
            if says != isp:
                flag("verdict differs from own Miller-Rabin (own says %s)" % isp)
            if fa["verdict"] != "probable-prime":
                stats[(K, tuple(mode), fa["verdict"], fa["why"])] = stats.get((K, tuple(mode), fa["verdict"], fa["why"]), 0) + 1
                continue
            E = fa["E"]
            R, r, fb_ = int(fa["ring"]), int(fa["scalar"]), int(fa["fallback"])
            checked += 1
            if E < K:
                flag("E < K")
            if fa["why"].startswith("miller-rabin (no small non-residue)"):
                if E != 2 * ((K + 1) // 2):
                    flag("MR(no non-residue) exponent")
                stats[(K, tuple(mode), "mr-nonres")] = stats.get((K, tuple(mode), "mr-nonres"), 0) + 1
                continue
            if fb_:
                if fa["why"].startswith("sqft3"):
                    t = R
                    e63 = floor_log2(331776 ** t) - 4          # largest E with 2^(E+4) <= 331776^t
                    assert 2 ** (e63 + 4) <= 331776 ** t < 2 ** (e63 + 5)
                    if E > e63:
                        flag("SQFT3 exponent larger than 16/331776^t allows (%d > %d)" % (E, e63))
                    if E != e63:
                        flag("SQFT3 exponent differs from floor(t*log2(331776)-4) (%d vs %d)" % (E, e63))
                    if t > 1 and floor_log2(331776 ** (t - 1)) - 4 >= K:
                        flag("SQFT3 rounds not minimal")
                    if r != 0:
                        flag("SQFT3 line with scalar != 0")
                    stats[(K, tuple(mode), "sqft3", t)] = stats.get((K, tuple(mode), "sqft3", t), 0) + 1
                elif fa["why"].startswith("miller-rabin"):
                    if E != 2 * r or r != (K + 1) // 2 or R != 0:
                        flag("MR fallback exponent")
                    stats[(K, tuple(mode), "mr", r)] = stats.get((K, tuple(mode), "mr", r), 0) + 1
                else:
                    flag("unknown fallback")
                continue
            # --- regular A4 plan
            sa, ta = anchors(fa["sa"]), anchors(fa["ta"])
            dm, dp, D = int(fa["dm"]), (int(fa["dp"]) if fa["dp"] != "-" else 1), int(fa["D"])
            bound = anchor_bound(n.bit_length())
            d_my = 1
            for q, k in sa:
                if not is_prime_small(q) or q > bound or (n - 1) % q ** k or k < 1:
                    flag("bad scalar anchor %d^%d" % (q, k))
                if q ** k > (1 << 16 if q == 2 else 1 << 20) and k > 1:
                    flag("level cap exceeded %d^%d" % (q, k))
                d_my *= q ** k
            dp_my = 1
            for q, k in ta:
                if not is_prime_small(q) or q > bound or (n + 1) % q ** k or k < 1:
                    flag("bad torus anchor %d^%d" % (q, k))
                if q ** k > (1 << 16 if q == 2 else 1 << 20) and k > 1:
                    flag("level cap exceeded %d^%d" % (q, k))
                dp_my *= q ** k
            if d_my != dm or dp_my != dp:
                flag("dm/dp differ from the anchor lists")
            if not sa or sa[0][0] != 2:
                flag("scalar anchor 2 missing")
            if n % 4 == 1 and any(q == 2 for q, _ in ta):
                flag("torus anchor 2 with n = 1 mod 4")
            # ring credit of step 4
            D_my = 1
            for q, k in sa:
                if q != 2:
                    D_my *= q ** k
            for q, k in ta:
                if q != 2:
                    D_my *= q ** k
            k2p = [k for q, k in ta if q == 2]
            k2m = [k for q, k in sa if q == 2]
            D_my *= 2 ** (k2p[0] if k2p else k2m[0])
            if D_my != D:
                flag("ring credit D differs from step 4 (%d vs %d)" % (D, D_my))
            if R < 1:
                flag("no ring round")
            e_my, which = exponent(n.bit_length(), D_my, R, d_my, r)
            if E > e_my:
                flag("printed E=%d larger than e=%d (row %s)" % (E, e_my, which))
            elif E < e_my:
                flag("printed E=%d smaller than floor(e)=%d (conservative)" % (E, e_my))
            else:
                tight += 1
            binding[which] = binding.get(which, 0) + 1
            stats[(K, tuple(mode), "a4", fa["chain"])] = stats.get((K, tuple(mode), "a4", fa["chain"]), 0) + 1
        sys.stderr.write("config %s done\n" % flags)
    print("configurations:", len(configs), "inputs:", len(nums), "lines:", len(configs) * len(nums) * 2)
    print("probable-prime lines checked:", checked, "of which A4 plans with E == floor(e):", tight)
    print("binding row (Omega, omega) counts:", dict(sorted(binding.items())))
    for k in sorted(stats, key=str):
        print("  ", k, stats[k])
    print("FLAGS:", flags_total)

if __name__ == "__main__":
    main()
