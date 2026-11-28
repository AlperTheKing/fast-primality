"""Validate every stage-count invariant and compare each finished vector result to its label."""
from collections import Counter
import csv, json
from pathlib import Path
from coverage import coverage
from campaign import OUT, records, vector_jobs

def inspect():
    coverage()
    wanted = {j[0]:j for phase in ("primes","composites","proofs") for j in vector_jobs(phase,None)}
    kinds = {}
    for record, value, expected, bits, regression in records():
        if regression:
            regression_id = record
        kinds[record] = expected
    regress = Counter()
    rejects = Counter()
    statuses = Counter()
    for p in sorted(OUT.glob("*.tsv")):
        if p.stem == "extremal":
            continue
        for r in csv.DictReader(p.open(), delimiter="\t"):
            key = r["key"]
            expected = wanted[key]
            assert expected[1] == r["id"] and kinds[r["id"]] == r["kind"]
            n, no, yes, maybe = map(int, (r["decisions"],r["composite"],r["prime"],r["probable"]))
            assert n == no + yes + maybe
            statuses[r["method"],r["kind"],"correct"] += no if r["kind"] == "composite" else yes+maybe
            statuses[r["method"],r["kind"],"incorrect"] += yes+maybe if r["kind"] == "composite" else no
            if r["kind"] == "composite":
                rejects[r["branch"]] += no
            if r["id"] == regression_id:
                regress[r["method"]] += yes+maybe
    with (OUT/"vector-summary.json").open("w") as f:
        json.dump(dict(regression_id=regression_id,regression_passes=regress,rejections_by_branch=rejects,
                       verdicts={":".join(k):v for k,v in sorted(statuses.items())}),f,indent=2)
        f.write("\n")
    if (OUT/"extremal.tsv").exists():
        bins = Counter()
        for r in csv.DictReader((OUT/"extremal.tsv").open(),delimiter="\t"):
            stages={"S7":7,"Phi4":4,"Phi8":3}[r["branch"]]
            counts=[int(r["decisions"]),*map(int,r["passed_stages"].split(","))]
            assert all(a>=b>=0 for a,b in zip(counts,counts[1:]))
            assert counts[stages]==int(r["probable"]) and not any(counts[stages+1:])
            assert counts[0]==int(r["composite"])+int(r["probable"]) and int(r["prime"])==0
            bins[r["id"],r["law"]] += counts[0]
        print("extremal",len(bins),"cells",sum(bins.values()),"decisions",min(bins.values()),max(bins.values()))
    print("vector methods:",dict(regress))
    print("vector rejections:",dict(rejects))

if __name__=="__main__":
    inspect()
