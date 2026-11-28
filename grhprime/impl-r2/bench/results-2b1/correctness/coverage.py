#!/usr/bin/env python3
"""Compare vector checkpoints with every requested configuration, including unrun jobs."""
from collections import Counter
import csv
import json
from pathlib import Path
from campaign import OUT, records, vector_jobs

def coverage():
    expected = {j[0]:j for phase in ["composites","primes","proofs"] for j in vector_jobs(phase,None)}
    completed = {}
    for file in sorted(OUT.glob("*.tsv")):
        if file.name.startswith("extremal"):
            continue
        with file.open() as f:
            for row in csv.DictReader(f, delimiter="\t"):
                key = row["key"]
                if row["passed_stages"] is None:
                    continue
                assert key in expected
                if key in completed:
                    raise ValueError(f"duplicate vector result {key}")
                completed[key] = row
    with (OUT/"vector-index.csv").open("w") as f:
        w=csv.writer(f)
        w.writerow(["record","input_hex","kind","bits","regression"])
        w.writerows(records())
    counts = Counter()
    bad = []
    for key, rec, value, kind, method, law, kernel, k, sched, n in expected.values():
        slot=(method,kind)
        counts[slot,"planned"]+=n
        if key in completed:
            r=completed[key]
            assert (n,kind,method)==(int(r["decisions"]),r["kind"],r["method"])
            counts[slot,"completed"]+=n
            errors = int(r["composite"]) if kind=="prime" else n - int(r["composite"])
            if errors:
                bad.append(dict(key=key,errors=errors))
    out = [{"method":method,"kind":kind,"planned":counts[(method,kind),"planned"],
            "completed":counts[(method,kind),"completed"]}
           for method,kind in sorted(set(key[0] for key in counts))]
    (OUT/"coverage.json").write_text(json.dumps(dict(cells=out,disagreements=bad),indent=2)+"\n")
    return out

if __name__=="__main__":
    for r in coverage():
        print(*r.values())
