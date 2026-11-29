#!/usr/bin/env python3
"""For a file of safe primes: run BINARY -v (default plan) and BINARY -S -v (scalar side only, which
for a safe prime hands over to SQFT3 before any fixed chain), and compare.

usage: safe_report.py BINARY FILE [-k K]
Per input: small odd part of p+1 (primes <= B), chain run by the default plan, fallback flag,
redc of the default plan, redc of SQFT3 alone (-S), ratio.  --seeded is NOT used: the counters
of SQFT3 depend on its random samples, so the ratio is reported as a mean over the file.
"""
import subprocess
import sys

sys.set_int_max_str_digits(0)


def small_primes(limit):
    s = bytearray([1]) * (limit + 1)
    s[0:2] = b"\x00\x00"
    for i in range(2, int(limit ** 0.5) + 1):
        if s[i]:
            s[i * i::i] = bytearray(len(s[i * i::i]))
    return [i for i in range(3, limit + 1) if s[i]]


def anchor_bound(bits):
    b = bits * bits / 48.0
    return int(min(max(b, 2048), 1048576))


def parse(line):
    d = {"verdict": line.split()[0], "why": line.split("why=", 1)[1] if "why=" in line else ""}
    for tok in line.split():
        if "=" in tok and not tok.startswith("error"):
            k, v = tok.split("=", 1)
            d.setdefault(k, v)
    return d


def run(binary, opts, nums):
    out = subprocess.run([binary, "-v"] + opts, input="\n".join(map(str, nums)) + "\n", capture_output=True, text=True).stdout.strip().split("\n")
    assert len(out) == len(nums)
    return [parse(l) for l in out]


def main():
    binary, path = sys.argv[1], sys.argv[2]
    extra = sys.argv[3:]
    nums = [int(l) for l in open(path) if l.strip() and not l.startswith("#")]
    dflt = run(binary, extra, nums)
    sonly = run(binary, ["-S"] + extra, nums)
    pc = {}
    n_fb = n_chain = n_odd_kept = 0
    tot_d = tot_s = 0
    tot_d_chain = tot_s_chain = 0
    print("# %s %s %s" % (binary, path, " ".join(extra)))
    print("# bits p%8 small-odd-part(p+1) | default: chain t ta D ring scalar fallback redc | -S: fallback redc | redc ratio")
    for n, a, b in zip(nums, dflt, sonly):
        bits = n.bit_length()
        if bits not in pc:
            pc[bits] = small_primes(anchor_bound(bits))
        sm = []
        for q in pc[bits]:
            m, v = n + 1, 0
            while m % q == 0:
                m //= q
                v += 1
            if v:
                sm.append("%d^%d" % (q, v) if v > 1 else str(q))
        ran_chain = a.get("dp", "1") != "1" or a.get("chain") != "scalar" or a.get("t", "0") != "0" and a.get("dp") not in (None, "1", "-")
        ran_chain = a.get("chain") in ("ring", "scalar+torus")
        ta_odd = [x for x in a.get("ta", "-").split(".") if x != "-" and not x.startswith("2^")]
        n_fb += a.get("fallback") == "1"
        n_chain += ran_chain
        n_odd_kept += bool(ta_odd)
        ra, rb = int(a["redc"]), int(b["redc"])
        tot_d += ra
        tot_s += rb
        if ran_chain:
            tot_d_chain += ra
            tot_s_chain += rb
        print("%5d %d %-28s | %-12s t=%s ta=%s D=%s ring=%s scalar=%s fb=%s redc=%d | fb=%s redc=%d | %.3f"
              % (bits, n % 8, ".".join(sm) or "-", a.get("chain"), a.get("t"), a.get("ta"), a.get("D"), a.get("ring"), a.get("scalar"),
                 a.get("fallback"), ra, b.get("fallback"), rb, ra / rb))
    k = len(nums)
    print("# inputs %d | default plan: fell back to SQFT3 %d, ran a ring/torus chain %d, kept an odd torus anchor %d" % (k, n_fb, n_chain, n_odd_kept))
    print("# mean redc default %.0f, SQFT3 alone (-S) %.0f, ratio %.4f" % (tot_d / k, tot_s / k, tot_d / tot_s))
    if n_chain:
        print("# restricted to the %d inputs where a ring/torus chain ran: ratio %.4f" % (n_chain, tot_d_chain / tot_s_chain))


if __name__ == "__main__":
    main()
