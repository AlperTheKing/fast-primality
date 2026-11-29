#!/usr/bin/env python3
"""Small n with --no-trial in the modes default, -S, -J and k = 1, 20, 128, sanitizer
binary.  Checks: no prime rejected; plan fields consistent; counts accepted composites."""
import sys
import rv

lo, hi = int(sys.argv[1]), int(sys.argv[2])
binary = rv.A4_ASAN if len(sys.argv) < 4 else sys.argv[3]
nums = list(range(lo | 1, hi, 2))
truth = {n: rv.is_prime(n) for n in nums}
total_bad = 0
for mode in ((), ("-S",), ("-J",)):
    for k in (1, 20, 128):
        for extra in ((), ("--no-sqft3",)):
            opts = ("--no-trial", "-k", str(k)) + mode + extra
            res = rv.run_a4(nums, opts, binary=binary)
            acc_comp = 0
            rej_prime = 0
            fb = 0
            for n, r in zip(nums, res):
                says = r["verdict"] != "composite"
                if truth[n] and not says:
                    rej_prime += 1
                    print("PRIME REJECTED", n, opts, r["raw"])
                if not truth[n] and says:
                    acc_comp += 1
                    print("composite accepted", n, opts, r["raw"])
                if r.get("fallback") == "1":
                    fb += 1
                if says and "e" in r and r["e"] < k:
                    print("EXPONENT BELOW TARGET", n, opts, r["raw"])
                    total_bad += 1
                for c in rv.check_plan(n, k, r, mode=mode):
                    total_bad += 1
                    print("PLAN", n, opts, c, "|", r["raw"])
            total_bad += rej_prime
            print("opts=%s n in [%d,%d): primes rejected %d, composites accepted %d, fallbacks %d" %
                  (" ".join(opts), lo, hi, rej_prime, acc_comp, fb), flush=True)
print("TOTAL BAD", total_bad)
