"""Scan all odd composites below 200,000 using the unmodified CLI and OS coins."""
import json
from collections import Counter
from math import isqrt
from pathlib import Path
from subprocess import run

HERE = Path(__file__).resolve().parent
LIMIT = 200_000


def composites(limit):
    prime = bytearray([1]) * limit
    prime[:2] = bytes(2)
    for p in range(2, isqrt(limit - 1) + 1):
        if prime[p]:
            prime[p * p::p] = bytes((limit - 1 - p * p) // p + 1)
    return [n for n in range(3, limit, 2) if not prime[n]]


def decide(ns, flags, verbose=False):
    args = [HERE / "a4", "--no-trial", "--no-sqft3", *flags]
    if verbose:
        args.append("-v")
    data = "".join(f"{n}\n" for n in ns)
    proc = run(args, input=data, text=True, capture_output=True, check=True)
    lines = proc.stdout.splitlines()
    if len(lines) != len(ns):
        raise ValueError("CLI line count mismatch")
    return lines


def fields(line):
    first, why = line.split(" why=")
    tokens = first.split()
    info = dict(token.split("=", 1) for token in tokens[1:])
    return {"verdict": tokens[0], "why": why, **info}


def scan(ns, flags):
    counts = Counter()
    hits, anchored = [], []
    for i in range(0, len(ns), 4096):
        batch = ns[i:i + 4096]
        for n, line in zip(batch, decide(batch, flags, verbose=True), strict=True):
            info = fields(line)
            if info["fallback"] == "1" or info["why"].startswith("miller-rabin"):
                branch = "fallback"
            elif int(info["ring"]) > 0:
                branch = "anchored"
                anchored.append([n, int(info["a"]), int(info["c"]), int(info["ring"]), int(info["scalar"])])
            else:
                branch = "deterministic"
            counts[branch] += 1
            if info["verdict"] == "probable-prime":
                hits.append(n)
            elif info["verdict"] != "composite":
                raise ValueError((n, line))
    print(flags, dict(counts), len(hits), "pilot accepts", flush=True)
    return dict(flags=flags, branches=dict(counts), hits=hits, anchored=anchored)


if __name__ == "__main__":
    ns = composites(LIMIT)
    scans = [scan(ns, flags) for flags in (
        ["-k", "1"], ["-k", "6", "-S"], ["-k", "6", "-S", "-B", "2"],
        ["-k", "8", "-S", "-B", "2"])]
    (HERE / "scan.json").write_text(json.dumps({"tested_per_scan": len(ns), "scans": scans}, indent=1) + "\n")
