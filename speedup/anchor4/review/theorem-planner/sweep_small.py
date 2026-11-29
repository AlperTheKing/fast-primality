#!/usr/bin/env python3
"""Reviewer's sweep: every odd n in [3, LIMIT) with --no-trial (the algebra decides), all
modes, against a sieve.  Primes must be accepted; accepted composites are counted (each is
allowed with probability at most 2^-k).  usage: sweep_small.py [LIMIT=2000000] [binary]"""
import subprocess, sys, os
LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else 2000000
BIN = sys.argv[2] if len(sys.argv) > 2 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "a4")
s = bytearray([1]) * LIMIT
s[0:2] = b"\0\0"
for i in range(2, int(LIMIT ** 0.5) + 1):
    if s[i]:
        s[i * i::i] = bytearray(len(s[i * i::i]))
nums = list(range(3, LIMIT, 2))
inp = "\n".join(map(str, nums)) + "\n"
bad = 0
for flags in (["-k", "40"], ["-k", "40", "-S"], ["-k", "40", "-J"], ["-k", "40", "--no-sqft3"], ["-k", "128"], ["-k", "128", "-J", "-B", "64"], ["-k", "7", "-B", "30"]):
    out = subprocess.run([BIN, "--no-trial", *flags], input=inp, capture_output=True, text=True).stdout.split("\n")
    rej_primes = acc_comp = 0
    for n, line in zip(nums, out):
        says = not line.startswith("composite")
        if s[n] and not says:
            rej_primes += 1
            if rej_primes <= 5:
                print("PRIME REJECTED", flags, n)
        if not s[n] and says:
            acc_comp += 1
            print("composite accepted", flags, n, line)
    bad += rej_primes
    print("flags %s: %d inputs, primes rejected %d, composites accepted %d" % (flags, len(nums), rej_primes, acc_comp))
sys.exit(1 if bad else 0)
