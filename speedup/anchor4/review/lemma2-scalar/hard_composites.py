#!/usr/bin/env python3
"""Composites that survive the deterministic fixed scalar chain (so only the random
rounds can reject them): run the binary with its real coins and report verdicts and the
reason of rejection (why=...)."""
import sys, os, random, subprocess
sys.set_int_max_str_digits(0)
import verify_code as V
HERE = os.path.dirname(os.path.abspath(__file__))
A4 = os.environ.get("A4", os.path.join(HERE, "a4"))
rng = random.Random(int(sys.argv[1]) if len(sys.argv) > 1 else 8)
want = int(sys.argv[2]) if len(sys.argv) > 2 else 300
found = []
smooth_parts = [2 ** 3 * 3 ** 2 * 5, 2 ** 5 * 7 * 53, 2 * 3 ** 5 * 59 ** 2, 2 ** 18, 2 ** 2 * 3 * 1009,
                2 * 3 * 5 * 7 * 11 * 13, 2 ** 4 * 101 ** 2, 2 * 3 ** 14, 2 ** 2 * 61 * 67 * 71, 2, 6, 30]
while len(found) < want:
    M = rng.choice(smooth_parts)
    bits = rng.choice([40, 56, 70, 100, 160, 256])
    p1 = V.find_prime_1mod(M, max(bits, M.bit_length() + 6), rng)
    t = rng.choice([2, 2, 3, 4, 5, 6, 8, 10, 12])
    p2 = 1 + t * (p1 - 1)
    if not V.is_probable_prime(p2):
        continue
    n = p1 * p2
    bound = max(2048, min(1048576, n.bit_length() ** 2 // 48))
    if V.passes_fixed_scalar_chain(n, bound) is None:
        continue
    found.append(n)
open(os.path.join(HERE, "hard_composites.txt"), "w").write("\n".join(map(str, found)) + "\n")
print(f"{len(found)} composites surviving the fixed scalar chain, {min(n.bit_length() for n in found)}..{max(n.bit_length() for n in found)} bits")
bad = 0
for opts in ([], ["-S"], ["-J"], ["-S", "--no-sqft3"], ["-k", "20", "-S", "--no-sqft3"], ["-k", "8", "-S", "--no-sqft3"], ["-k", "1", "-S", "--no-sqft3"]):
    p = subprocess.run([A4, "-v"] + opts, input="\n".join(map(str, found)) + "\n", capture_output=True, text=True)
    lines = p.stdout.splitlines()
    assert len(lines) == len(found), p.stderr[:300]
    why = {}
    acc = 0
    for n, line in zip(found, lines):
        v = line.split()[0]
        w = line.split(" why=", 1)[1] if " why=" in line else "?"
        why[w] = why.get(w, 0) + 1
        if v != "composite":
            acc += 1
            if "-k" not in opts:
                bad += 1
                print("COMPOSITE ACCEPTED:", opts, n, line[:300])
    print(f"opts {opts}: accepted {acc} of {len(found)}; reasons: {why}", flush=True)
print("RESULT:", "FAILED" if bad else "ok")
