#!/usr/bin/env python3
"""class_analyze.py -- summary of the output of class_scan.c.

usage: python3 -I class_analyze.py raw/class_*.csv

Per size and per cell (class modulo 8 x Jacobi symbol (5/n)): number of primes, and mean and sample standard
deviation over the primes of the ratio X/U for three measures (minimum thread CPU time, minimum cycles,
retired instructions).  U is one mpz_powm with a wide base and exponent (n-1)/2 for the same prime.
A second table groups the primes by the 2-adic valuation of n-1 and of n+1 (instruction ratios only).
"""
import csv
import statistics as st
import sys
from collections import defaultdict

CELL = {0: "1 mod 8, (5/n)=-1", 1: "1 mod 8, (5/n)=+1", 2: "5 mod 8, (5/n)=-1", 3: "5 mod 8, (5/n)=+1",
        4: "3 mod 4, (5/n)=-1", 5: "3 mod 4, (5/n)=+1"}
ROUT = ["powm2", "gmp24", "gmpLuc", "flint", "flLuc"]

rows = []
for fn in sys.argv[1:]:
    with open(fn) as f:
        rows += list(csv.DictReader(f))

def ms(v):
    return f"{st.mean(v):.3f} ± {st.stdev(v):.3f}" if len(v) > 1 else f"{v[0]:.3f}"

for bits in sorted(set(int(r["bits"]) for r in rows)):
    R = [r for r in rows if int(r["bits"]) == bits]
    print(f"### {bits} bits\n")
    for label, suf in (("minimum thread CPU time", "cpu_ns"), ("minimum cycles", "cyc"), ("retired instructions", "ins")):
        print(f"Ratio to the unit, {label} (mean ± sample standard deviation over the primes of the cell):\n")
        print("| cell | primes | " + " | ".join(ROUT) + " |")
        print("|---|---:|" + "---:|" * len(ROUT))
        for cell in range(6):
            C = [r for r in R if int(r["cell"]) == cell]
            if not C:
                continue
            print(f"| {CELL[cell]} | {len(C)} | " + " | ".join(ms([float(r[x + '_' + suf]) / float(r['U_' + suf]) for r in C]) for x in ROUT) + " |")
        print()
    print("Instruction ratio grouped by the Lucas discriminant D chosen by method A:\n")
    print("| D | primes | gmp24 | gmpLuc | flint | flLuc |")
    print("|---:|---:|---:|---:|---:|---:|")
    byD = defaultdict(list)
    for r in R:
        byD[int(r["D"])].append(r)
    for D in sorted(byD, key=lambda d: (abs(d), d)):
        C = byD[D]
        print(f"| {D} | {len(C)} | " + " | ".join(ms([float(r[x + '_ins']) / float(r['U_ins']) for r in C]) for x in ("gmp24", "gmpLuc", "flint", "flLuc")) + " |")
    print()
    print("Instruction ratio of gmp24 grouped by 2-adic valuations (primes with (5/n) = -1 only, so that the Lucas code path is fixed):\n")
    print("| v2(n-1) | v2(n+1) | primes | gmp24 | flint |")
    print("|---:|---:|---:|---:|---:|")
    byv = defaultdict(list)
    for r in R:
        if int(r["D"]) == 5:
            byv[(min(int(r["v2m"]), 4), min(int(r["v2p"]), 4))].append(r)
    for k in sorted(byv):
        C = byv[k]
        a = f"{k[0]}" if k[0] < 4 else ">=4"
        b = f"{k[1]}" if k[1] < 4 else ">=4"
        print(f"| {a} | {b} | {len(C)} | " + " | ".join(ms([float(r[x + '_ins']) / float(r['U_ins']) for r in C]) for x in ("gmp24", "flint")) + " |")
    print()
