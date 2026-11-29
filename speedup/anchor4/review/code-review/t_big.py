#!/usr/bin/env python3
"""Large-n battery through the white-box harness (sanitizer build by default):
for each labelled input ('P|C tag n') and each configuration, compare
  - the verdict with the label (a prime must never be rejected),
  - the plan the program built (a, c, t, chain, anchors h_q element by element, D, dm, dp,
    R, r, e) with the reviewer's model of PROOF.md section 3.

usage: t_big.py FILE [plain] [maxbits N]
"""
import os
import subprocess
import sys

import rv
import spec

src = sys.argv[1]
H = rv.HERE + ("/harness" if "plain" in sys.argv[2:] else "/harness-asan")
maxbits = 10 ** 9
if "maxbits" in sys.argv:
    maxbits = int(sys.argv[sys.argv.index("maxbits") + 1])
items = []
for line in open(src):
    kind, tag, n = line.split()
    n = int(n)
    if n.bit_length() <= maxbits:
        items.append((kind, tag, n))
stats = {"runs": 0, "bad": 0, "reached": 0, "prime_ok": 0, "comp_rejected": 0, "comp_accepted": 0, "fallback": 0,
         "chains": {0: 0, 1: 0, 2: 0}, "max_ns": 0, "max_nt": 0}


def complain(*a):
    stats["bad"] += 1
    print("BAD", *a, flush=True)


CONF = [(128, 0, 0, 0), (128, 1, 0, 0), (128, 2, 0, 0), (1, 0, 0, 0), (20, 2, 0, 0), (500, 0, 0, 0), (500, 2, 0, 1),
        (128, 0, 64, 1), (128, 2, 100000, 0), (64, 0, 1000000, 1)]
for (k, mode, bound, nosq) in CONF:
    env = dict(os.environ)
    env["RV_TRIAL"] = "1"
    if nosq:
        env["RV_NOSQFT3"] = "1"
    inp = "".join("%d\n" % n for _, _, n in items)
    p = subprocess.run([H, "plan", str(k), str(mode), str(bound)], input=inp, capture_output=True, text=True, env=env)
    if p.returncode != 0 or p.stderr.strip():
        complain("harness failed", (k, mode, bound, nosq), "rc", p.returncode, p.stderr[:3000])
    plans = {}
    results = {}
    for line in p.stdout.split("\n"):
        if line.startswith("PLAN"):
            P = spec.parse_plan(line)
            plans[P["n"]] = P
        elif line.startswith("RESULT"):
            d = {}
            for tok in line.split(" ")[1:]:
                if "=" in tok:
                    kk, vv = tok.split("=", 1)
                    d[kk] = vv
            results[int(d["n"])] = d
    for kind, tag, n in items:
        stats["runs"] += 1
        cfg = (tag, n.bit_length(), "k=%d mode=%d B=%d nosq=%d" % (k, mode, bound, nosq))
        if n not in results:
            complain("no result line", cfg)
            continue
        d = results[n]
        says = d["verdict"] != "composite"
        if kind == "P" and not says:
            complain("PRIME REJECTED", cfg, d, n)
        if kind == "P" and says:
            stats["prime_ok"] += 1
        if kind == "C":
            stats["comp_accepted" if says else "comp_rejected"] += 1
            if says:
                complain("composite accepted", cfg, d, n)
        if d["fallback"] == "1":
            stats["fallback"] += 1
        if says and d["verdict"] == "probable-prime" and int(d["e"]) < k:
            complain("exponent below target", cfg, d)
        if n in plans:
            stats["reached"] += 1
            P = plans[n]
            stats["chains"][P["chain"]] += 1
            stats["max_ns"] = max(stats["max_ns"], P["ns"])
            stats["max_nt"] = max(stats["max_nt"], P["nt"])
            try:
                spec.spec_setup(P, bound=bound or None)
            except spec.SpecError as ex:
                complain("plan differs from the text:", ex, cfg, n)
            if says and int(d["e"]) != P["e"]:
                complain("printed exponent differs from the plan's", cfg)
    print("config k=%d mode=%d B=%d nosq=%d done: %s" % (k, mode, bound, nosq, stats), flush=True)
print("STATS", stats)
