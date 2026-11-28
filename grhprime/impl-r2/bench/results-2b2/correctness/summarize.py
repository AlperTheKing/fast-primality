"""Verify the checkpoint matrix and produce the correctness and extremal tables."""
import csv
from collections import Counter, defaultdict
from fractions import Fraction
from math import prod
import os
from pathlib import Path
import runpy

os.environ.update(OPENBLAS_NUM_THREADS="1", OMP_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
from scipy.stats import beta, binom

OUT = Path(__file__).resolve().parent
cfg = runpy.run_path(str(OUT/"campaign.py"))

def interval(x, n):
    if not n:
        return "", ""
    return (0 if x == 0 else beta.ppf(.005,x,n-x+1), 1 if x == n else beta.ppf(.995,x+1,n-x))

def save(name, rows):
    with (OUT/name).open("w") as f:
        w = csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)

def matrix():
    counts = defaultdict(Counter)
    for stage in ("vectors","corpus","extremal"):
        requested = {j[0]: j for j in cfg["jobs"](stage)}
        with (OUT/f"{stage}.tsv").open() as f:
            for row in csv.DictReader(f,delimiter="\t"):
                j = requested.pop(row["key"])
                assert int(row["decisions"]) == j[-1]
                if stage=="extremal":
                    continue
                cells = counts[(stage,row["method"],int(row["bits"]),row["kind"])]
                cells["cells"]+=1
                for key in ("decisions","composite","prime","probable"):
                    cells[key]+=int(row[key])
        assert not requested, (stage,len(requested))
    rows = [dict(source=s,method=m,bits=b,kind=k,**v)
            for (s,m,b,k),v in sorted(counts.items())]
    save("coverage.csv",rows)
    with (OUT/"coverage.md").open("w") as out:
        print("# Production decisions\n",file=out)
        print("| Source | Method | Prime inputs accepted / decisions | Composite inputs rejected / decisions |\n|---|---|---:|---:|",file=out)
        for source,method in sorted({(s,m) for s,m,_,_ in counts}):
            c = {kind:sum((v for (s,m,b,k),v in counts.items() if (s,m,k)==(source,method,kind)),Counter())
                 for kind in ("prime","composite")}
            p,q = c["prime"],c["composite"]
            print(f"| {source} | {method} | {p['prime']+p['probable']:,} / {p['decisions']:,} | {q['composite']:,} / {q['decisions']:,} |",file=out)

def extremal():
    groups = {}
    with (OUT/"extremal.tsv").open() as f:
        for r in csv.DictReader(f,delimiter="\t"):
            key = (r["id"],r["selected"])
            counts = groups.setdefault(key,[0]*9)
            values = [r["decisions"], *r["passed_stages"].split(","), r["probable"]]
            for i,v in enumerate(values):
                counts[i]+=int(v)
    assert len(groups)==9
    rows = []
    with (OUT/"extremal.md").open("w") as f:
        print("# Extremal composites\n",file=f)
        print("| N | Selected | Accepted / decisions | Acceptance, 99% interval |\n|---:|---|---:|---|",file=f)
        for (rec,route),counts in sorted(groups.items()):
            family,idx = rec.split("-")
            n = prod(cfg["FACTORS"][family][int(idx)-1])
            draws,accepted = counts[0],counts[-1]
            k = {"Phi8":3,"Phi4":4,"S7":7,"sqft3":2}[route]
            assert draws==2000000 and counts[k]==accepted
            lo,hi = interval(accepted,draws)
            print(f"| {n} | {route} | {accepted:,} / {draws:,} | [{lo:.8g}, {hi:.8g}] |",file=f)
            for s in range(1,k+1):
                entered,passed = counts[s-1:s+1]
                lo,hi = interval(passed,entered)
                ref = None if route=="sqft3" else Fraction(1,(4 if s==1 else {"Phi4":16,"Phi8":64,"S7":4}[route]))
                upper = binom.sf(passed-1,entered,float(ref)) if ref and entered else ""
                rows.append(dict(n=n,id=rec,selected=route,stage=s,entered=entered,passed=passed,
                                 low99=lo,high99=hi,uniform_unit_reference=str(ref) if ref else "",upper_tail_p=upper))
    save("stages.csv",rows)
    with (OUT/"stages.md").open("w") as f:
        print("# Conditional stage counts\n",file=f)
        print("Intervals are pointwise, equal-tailed 99% exact binomial intervals. The reference is the uniform-unit rate for the corresponding root or strong test. A dash marks an unreached stage or a stage with a different sampling law.\n",file=f)
        print("| N | Selected | Stage | Passed / entered | 99% interval | Uniform-unit reference |\n|---:|---|---:|---:|---|---|",file=f)
        for r in rows:
            limits = f"[{r['low99']:.6g}, {r['high99']:.6g}]" if r['entered'] else "—"
            print(f"| {r['n']} | {r['selected']} | {r['stage']} | {r['passed']:,} / {r['entered']:,} | {limits} | {r['uniform_unit_reference'] or '—'} |", file=f)

if __name__ == "__main__":
    matrix()
    extremal()
