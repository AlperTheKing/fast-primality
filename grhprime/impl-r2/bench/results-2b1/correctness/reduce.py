#!/usr/bin/env python3
"""Compute conditional stage intervals from the retained serial counts."""
import collections
import csv
from fractions import Fraction
from math import prod
import os
os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
from scipy.stats import beta, binom
from campaign import OUT, FACTORS

def interval(x, n):
    lo = float(beta.ppf(0.005, x, n-x+1)) if x else 0.
    hi = float(beta.ppf(0.995, x+1, n-x)) if x < n else 1.
    return lo, hi

def stages():
    tally = collections.defaultdict(lambda: [0]*8)
    seen = set()
    with (OUT / "extremal.tsv").open() as f:
        for r in csv.DictReader(f, delimiter="\t"):
            assert r["key"] not in seen
            seen.add(r["key"])
            key = r["branch"],r["id"],r["law"]
            sums = tally[key]
            for i,c in enumerate([r["decisions"],*r["passed_stages"].split(",")]):
                sums[i] += int(c)
    rows = []
    for (branch, label, law),counts in sorted(tally.items()):
        k = {"S7":7,"Phi4":4,"Phi8":3}[branch]
        den = {"S7":4,"Phi4":16,"Phi8":64}[branch]
        factors = FACTORS[branch][int(label.split("-")[1])-1]
        n, phi = prod(factors),prod(p-1 for p in factors)
        for i in range(1,k+1):
            d = 4 if i == 1 else den
            base_rate = Fraction(1,d)
            law_rate = base_rate
            if law == "wide":
                law_rate = (Fraction(phi//4-2, n-3) if branch == "S7" else
                            base_rate * Fraction(phi//2, phi//2+n-1-phi))
            run, passed = counts[i-1:i+1]
            lo,hi = interval(passed,run)
            result = lambda v: "excess" if lo>v else ("deficit" if hi<v else "inside")
            p = float(law_rate)
            rows.append([n,branch,law,i,run,passed,passed/run,lo,hi,str(base_rate),
                         str(law_rate) if law == "wide" else "",result(float(base_rate)),result(p),
                         float(binom.sf(passed-1,run,p))])
    with (OUT/"stages.csv").open("w") as f:
        w = csv.writer(f)
        w.writerow("n branch law stage entered passed fraction low99 high99 unit_rate exact_wide_rate unit_comparison law_or_unit_comparison upper_tail_p".split())
        w.writerows(rows)
    with (OUT/"stage-table.md").open("w") as f:
        print("# Serial stage counts\n", file=f)
        print("Each entry gives passes / trials and an equal-tailed 99% binomial interval for the conditional pass probability. The comparison rates refer to uniform units. The CSV also includes exact wide-law rates with nonunits and excluded endpoints accounted for. The short-law rates are comparisons with the unit law.\n", file=f)
        print("| N | Branch | Law | Stage | Passes / trials | 99% interval | Unit rate | Comparison |\n|---:|---|---|---:|---:|---|---|---|",file=f)
        for n,group,law,stage,entered,passed,rate,lo,hi,unit,exact,check,lawcheck,p in rows:
            print(f"| {n} | {group} | {law} | {stage} | {passed:,} / {entered:,} | {lo:.6f}–{hi:.6f} | {unit} | {check} |", file=f)
    return rows

if __name__ == "__main__":
    rows = stages()
    print(f"{len(rows)} conditional stage comparisons")
    for row in rows:
        if row[12] == "excess" or row[11] == "excess":
            print("EXCESS",row)
