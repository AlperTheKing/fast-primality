#!/usr/bin/env python3
"""Build independent prime certificates and check the full matrix through a4's stdin."""
import argparse
import hashlib
import json
import math
from pathlib import Path
import random
import re
import subprocess
import time

HERE = Path(__file__).resolve().parent
MERSENNE = (89, 107, 127, 521, 607, 1279, 2203, 2281)
PROTH_M = (32, 64, 128, 256, 512, 1024)
RANDOM_BITS = (64, 96, 128, 192, 256, 384, 512, 768, 1024)
# Separate streams keep candidate generation independent of the Miller-Rabin bases.
CANDIDATE_SEED = 0xAE47961B869D4557CB1C44AB590CC80C
BASE_SEED = 0xCF4B9E1819ABD5236A300FB34C495683
TARGETS = (20, 128, 256)
MODES = ((), ("-S",), ("-J",), ("--no-sqft3",))
PROBABLE = re.compile(rb"probable-prime error<=2\^-(\d+)")


def sieve(limit):
    flags = bytearray(b"\x01") * limit
    flags[:2] = b"\x00\x00"
    for p in range(2, math.isqrt(limit - 1) + 1):
        if flags[p]:
            flags[p * p::p] = b"\x00" * len(range(p * p, limit, p))
    return [p for p in range(2, limit) if flags[p]]


def prime_by_division(n):
    return n >= 2 and all(n % d for d in range(2, math.isqrt(n) + 1))


def mersenne_prime(p):
    if not prime_by_division(p):
        raise ValueError(f"composite exponent {p}")
    n = (1 << p) - 1
    s = 4
    for _ in range(p - 2):
        s = (s * s - 2) % n
    if s != 0:
        raise ValueError(f"Lucas-Lehmer failure at p={p}")
    return n


def proth_prime(m, small_primes):
    for h in range(3, 1 << m, 2):
        n = (h << m) + 1
        if any(n % p == 0 for p in small_primes):
            continue
        if pow(2, n - 1, n) != 1:
            continue
        for a in range(2, min(n, 128)):
            if pow(a, (n - 1) // 2, n) == n - 1:
                return {"m": m, "h": h, "witness": a, "n": n}
    raise RuntimeError(f"no Proth witness found at m={m}")


def mr40(n, rng):
    """Draw 40 distinct uniform pseudorandom bases for every passing candidate."""
    d = n - 1
    s = 0
    while d % 2 == 0:
        d //= 2
        s += 1
    bases = set()
    while len(bases) < 40:
        a = rng.randrange(2, n - 1)
        if a in bases:
            continue
        bases.add(a)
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


def random_prime(bits, candidates, bases, small_primes):
    if bits <= 20:
        while True:
            n = candidates.getrandbits(bits) | (1 << (bits - 1)) | 1
            if prime_by_division(n):
                return {"n": n}

    child = random_prime(bits // 2 + 2, candidates, bases, small_primes)
    q = child["n"]
    lo = ((1 << (bits - 1)) - 1 + 2 * q - 1) // (2 * q)
    hi = ((1 << bits) - 2) // (2 * q)
    while True:
        n = 2 * candidates.randint(lo, hi) * q + 1
        if any(n % p == 0 for p in small_primes) or not mr40(n, bases):
            continue
        for a in range(2, 128):
            if pow(a, n - 1, n) == 1 and math.gcd(pow(a, (n - 1) // q, n) - 1, n) == 1:
                return {"n": n, "witness": a, "q_cert": child}


def check_certificate(cert):
    n = cert["n"]
    if "q_cert" not in cert:
        return n.bit_length() <= 20 and prime_by_division(n)
    child = cert["q_cert"]
    q = child["n"]
    a = cert["witness"]
    return (check_certificate(child) and q * q > n and (n - 1) % q == 0
            and pow(a, n - 1, n) == 1 and math.gcd(pow(a, (n - 1) // q, n) - 1, n) == 1)


def make_corpus():
    small = sieve(1_000_000)
    if len(small) != 78_498:
        raise RuntimeError("unexpected sieve count")
    divisors = [p for p in small if p < 1000]
    proth = [proth_prime(m, divisors) for m in PROTH_M]
    candidates, bases = random.Random(CANDIDATE_SEED), random.Random(BASE_SEED)
    certs = [random_prime(b, candidates, bases, divisors) for b in RANDOM_BITS]
    if not all(check_certificate(c) and c["n"].bit_length() == b for c, b in zip(certs, RANDOM_BITS)):
        raise RuntimeError("invalid random prime certificate")
    groups = {"sieve": small, "mersenne": [mersenne_prime(p) for p in MERSENNE],
              "proth": [c["n"] for c in proth], "random": [c["n"] for c in certs]}
    evidence = {"mersenne_p": MERSENNE, "proth": proth, "random_bits": RANDOM_BITS,
                "random_certificates": certs, "candidate_seed": hex(CANDIDATE_SEED),
                "base_seed": hex(BASE_SEED)}
    return groups, evidence


def run(binary, groups, payload, target, mode, no_trial):
    opts = ["-k", str(target), *mode]
    if no_trial:
        opts.append("--no-trial")
    then = time.monotonic()
    result = subprocess.run([str(binary), *opts], input=payload, capture_output=True, check=True)
    lines = result.stdout.splitlines()
    if result.stderr or len(lines) != sum(map(len, groups.values())):
        raise RuntimeError(f"unexpected stderr or output length, {opts}, {result.stderr!r}, {len(lines)}")
    verdicts, failures, weak_bounds = {}, [], []
    it = iter(lines)
    for name, ns in groups.items():
        counts = dict(prime=0, probable=0, composite=0)
        for n in ns:
            line = next(it)
            if line == b"prime":
                counts["prime"] += 1
            elif line == b"composite":
                counts["composite"] += 1
                failures.append({"group": name, "n": n})
            else:
                match = PROBABLE.fullmatch(line)
                if not match:
                    raise ValueError(f"unexpected output for n={n}: {line!r}")
                counts["probable"] += 1
                if int(match[1]) < target:
                    weak_bounds.append({"group": name, "n": n, "E": int(match[1])})
        verdicts[name] = counts
    return {"target": target, "mode": " ".join(mode) or "default", "no_trial": no_trial,
            "verdicts": verdicts, "failures": failures, "weak_bounds": weak_bounds,
            "seconds": round(time.monotonic() - then, 3)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--binary", type=Path, default=HERE / "a4")
    parser.add_argument("--output", type=Path, default=HERE / "prime_results.json")
    args = parser.parse_args()
    groups, evidence = make_corpus()
    payload = "".join(f"{n}\n" for ns in groups.values() for n in ns).encode()
    meta = {"counts": {name: len(ns) for name, ns in groups.items()},
            "stdin_sha256": hashlib.sha256(payload).hexdigest(), **evidence, "runs": []}
    for no_trial in (False, True):
        for target in TARGETS:
            for mode in MODES:
                row = run(args.binary.resolve(), groups, payload, target, mode, no_trial)
                meta["runs"].append(row)
                print(f"{target=} mode={row['mode']} {no_trial=} "
                      f"rejected={len(row['failures'])} {row['seconds']}s", flush=True)
    args.output.write_text(json.dumps(meta, indent=2) + "\n")


if __name__ == "__main__":
    main()
