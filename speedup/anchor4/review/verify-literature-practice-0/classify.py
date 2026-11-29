#!/usr/bin/env python3
"""Run a binary with -v on a file of decimal integers and summarise the plan per residue class mod 8.

usage: classify.py BINARY FILE [extra a4 options ...]
Prints per class: inputs, how many ran which fixed chain, how many kept an odd torus anchor,
how many had an odd prime q <= B dividing n+1 (recomputed here), fallbacks, mean redc.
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
    d = {"verdict": line.split()[0]}
    for tok in line.split():
        if "=" in tok and not tok.startswith("error"):
            k, v = tok.split("=", 1)
            d[k] = v
    return d


def main():
    binary, path = sys.argv[1], sys.argv[2]
    extra = sys.argv[3:]
    nums = [int(l) for l in open(path) if l.strip() and not l.startswith("#")]
    out = subprocess.run([binary, "-v"] + extra, input="\n".join(map(str, nums)) + "\n", capture_output=True, text=True).stdout.strip().split("\n")
    assert len(out) == len(nums), (len(out), len(nums))
    primes_cache = {}
    stats = {}
    rows = []
    for n, line in zip(nums, out):
        d = parse(line)
        bits = n.bit_length()
        if bits not in primes_cache:
            primes_cache[bits] = small_primes(anchor_bound(bits))
        oddp = [q for q in primes_cache[bits] if (n + 1) % q == 0]
        ta = d.get("ta", "-")
        ta_odd = [x for x in ta.split(".") if x != "-" and not x.startswith("2^")]
        cls = n % 8
        s = stats.setdefault(cls, dict(n=0, chain={}, odd_avail=0, odd_kept=0, fallback=0, redc=0, t={}, rej=0))
        s["n"] += 1
        s["chain"][d.get("chain", "?")] = s["chain"].get(d.get("chain", "?"), 0) + 1
        s["odd_avail"] += bool(oddp)
        s["odd_kept"] += bool(ta_odd)
        s["fallback"] += d.get("fallback") == "1"
        s["redc"] += int(d.get("redc", 0))
        s["t"][d.get("t", "?")] = s["t"].get(d.get("t", "?"), 0) + 1
        s["rej"] += d["verdict"] == "composite"
        rows.append((n, d, oddp, ta_odd))
    print("# %s %s %s" % (binary, path, " ".join(extra)))
    for cls in sorted(stats):
        s = stats[cls]
        print("n mod 8 = %d: inputs %3d | chain %s | t %s | odd prime <= B divides n+1: %3d | odd torus anchor kept: %3d | fallback %3d | composite %d | mean redc %.0f"
              % (cls, s["n"], dict(sorted(s["chain"].items())), dict(sorted(s["t"].items())), s["odd_avail"], s["odd_kept"], s["fallback"], s["rej"], s["redc"] / s["n"]))
    return rows


if __name__ == "__main__":
    main()
