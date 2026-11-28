#!/usr/bin/env python3
"""Run the final release decisions, with resumable rows and a hard arithmetic lane cap."""
import argparse
from collections import deque
import csv
from datetime import datetime, timezone
import hashlib
from itertools import product
import json
from math import prod
import os
from pathlib import Path
import select
import subprocess
import sys

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
os.chdir(ROOT)
sys.path.insert(0, str(ROOT / "bench/results-2b1/correctness"))
# Read the frozen, hash-checked inputs and the nine published factor triples.
from campaign import records as vector_records, FACTORS, HEADER as OLD_HEADER

HEADER = OLD_HEADER + ["selected", "branch_counts"]
METHODS = ("sqft3", "rqft", "best")
BASELINES = ("ours", "gmp24", "gmp31", "flint", "mr7", "mr7-neon")
BINARY = Path("target/release/examples/decision_campaign")
TABLE = Path("bench/results-2b2/single/dispatch.csv")

def digest(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()

def now():
    return datetime.now(timezone.utc).isoformat()

def jobs(stage):
    if stage == "vectors":
        for label, value, kind, bits, _ in vector_records():
            for name in (*METHODS, *BASELINES):
                if name in METHODS:
                    configs = product(("short", "wide"), ("neon", "ref"),
                                      ((1,"gated"), (3,"gated"), (3,"eager")))
                else:
                    configs = [("short", "neon", (1,"gated"))]
                for law, kernel, (k, sched) in configs:
                    count = 1
                    if kind == "prime" and name in METHODS:
                        count = 20 if bits <= 4096 or (law,kernel,k) == ("short","neon",1) else 3
                    key = f"{label}.{name}.{law}.{kernel}.{k}.{sched}"
                    yield key, label, "0x"+value, kind, name, law, kernel, k, sched, count
    elif stage == "corpus":
        for r in csv.DictReader(open("bench/corpus/manifest.csv")):
            path = Path("bench/corpus") / r["file"]
            assert digest(path) == r["sha256"]
            for name in METHODS:
                k = f"{path.stem}.{name}"
                yield (k, path.stem, path.read_text().strip(), r["kind"], name,
                       "short", "neon", 1, "gated", 20 if r["kind"] == "prime" else 1)
    else:
        for batch in range(20):
            for label, triples in FACTORS.items():
                for i, triple in enumerate(triples, 1):
                    rec = f"{label}-{i}"
                    yield (f"{rec}.{batch}", rec, str(prod(triple)), "extremal",
                           "best", "short", "neon", 1, "gated", 100000)

def selected_method(job, table):
    if job[4] != "best":
        return job[4]
    n = int(job[2], 0)
    if n <= 2**64:
        return "exact"
    if n % 2 == 0:
        return "trial"
    if n.bit_length() > 131072:
        return "sqft3"
    cls = {1:"phi8",5:"phi4"}.get(n%8,"s7")
    widths = sorted(w for w,c in table if c == cls)
    width = min(widths, key=lambda w: abs(w-n.bit_length()))
    if table[width,cls] == "sqft3":
        return "sqft3"
    return {"phi8":"Phi8","phi4":"Phi4","s7":"S7"}[cls]

def lanes(job, table):
    method, k = selected_method(job, table), job[7]
    if k == 1 or method in ("rqft", "exact", "trial"):
        return 1
    if method == "Phi8" and job[8] == "gated":
        return 2
    return min(2,k) if method == "sqft3" else k

def verify(row, job, table):
    expected = [job[i] for i in (0,1,3,4,5,6,7,8,9)]
    observed = [row[k] for k in ("key","id","kind","method","law","kernel","workers","schedule","decisions")]
    assert observed == list(map(str,expected))
    assert int(row["bits"]) == int(job[2],0).bit_length()
    assert row["selected"] == selected_method(job, table)
    counts = [int(row[k]) for k in ("composite","prime","probable")]
    assert sum(counts) == job[-1] and sum(int(x.split("=")[-1]) for x in row["branch_counts"].split(",")) == job[-1]
    if job[3] == "prime" and counts[0]:
        raise ValueError("rejected certified prime "+job[0])
    return counts

def main(args):
    table = {(int(r["bits"]), r["class"]):r["method"] for r in csv.DictReader(TABLE.open())}
    paths = [BINARY, TABLE, Path("examples/decision_campaign.rs"), Path(__file__), Path("bench/results-2b1/correctness/campaign.py"),
             Path("bench/corpus/manifest.csv"), *sorted(Path("../bench/vectors").glob("*.jsonl"))]
    identity = {os.path.relpath(p):digest(p) for p in paths}
    build = json.loads((OUT.parent/"build/final.json").read_text())
    assert identity[str(BINARY)] == build["example_sha256"]
    for path, expected_hash in build["source_sha256"].items():
        assert digest(path) == expected_hash, path
    stage, budget = args.stage, args.lanes
    alljobs = list(jobs(stage))
    required = {j[0]:j for j in alljobs}
    assert len(required) == len(alljobs)
    result_path = OUT / f"{stage}.tsv"
    manifest = OUT / f"{stage}-manifest.json"
    data = json.loads(manifest.read_text()) if manifest.exists() else dict(sha256=identity, sessions=[])
    if data["sha256"] != identity:
        raise ValueError("checkpoint belongs to different inputs or executable")
    done = set()
    if result_path.exists():
        for r in csv.DictReader(result_path.open(), delimiter="\t"):
            assert r["key"] not in done and required[r["key"]][-1] == int(r["decisions"]) and r["branch_counts"]
            verify(r, required[r["key"]], table)
            done.add(r["key"])
    session = dict(command=["python3","-B",os.path.relpath(__file__),*sys.argv[1:]], start=now(),
                   start_load=os.getloadavg(), lanes=budget, completed_before=len(done))
    data["sessions"].append(session)
    def save(status):
        data.update(status=status, planned=len(required), completed=len(done))
        tmp = manifest.with_suffix(".tmp")
        tmp.write_text(json.dumps(data, indent=2)+"\n")
        tmp.replace(manifest)
    save("running")
    queues = {w:deque() for w in (1,2,3)}
    for j in alljobs:
        if j[0] not in done:
            queues[lanes(j, table)].append(j)
    running = {}
    status = "failed"
    try:
        with result_path.open("a",buffering=1) as f:
            if f.tell() == 0:
                f.write("\t".join(HEADER)+"\n")
            while running or any(queues.values()):
                free = budget - sum(w for _,_,w in running.values())
                for w in (3,2,1):
                    while free >= w and queues[w]:
                        j = queues[w].popleft()
                        p = subprocess.Popen([BINARY,"--details"], text=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE)
                        running[p.stdout] = p,j,w
                        p.stdin.write("\t".join(map(str,j))+"\n")
                        p.stdin.close()
                        free -= w
                if not running:
                    break
                ready,_,_ = select.select(list(running),[],[])
                for pipe in ready:
                    p,j,w = running.pop(pipe)
                    line = pipe.read()
                    if p.wait() or not line.endswith("\n"):
                        raise RuntimeError(f"decision process failed for {j[0]}")
                    r = dict(zip(HEADER,line.rstrip("\n").split("\t"),strict=True))
                    try:
                        counts = verify(r, j, table)
                    except (AssertionError, ValueError):
                        data["failed_row"] = r
                        raise
                    f.write(line)
                    done.add(j[0])
                    if j[3] == "composite" and counts[0] != j[-1]:
                        data.setdefault("composite_passes", []).append(j[0])
            status = "complete" if done == set(required) else "waiting for wider lanes"
    finally:
        for p,_,_ in running.values():
            p.terminate()
            p.wait()
        session.update(end=now(), end_load=os.getloadavg(), completed_after=len(done))
        save(status)

if __name__ == "__main__":
    cli = argparse.ArgumentParser(description=__doc__)
    cli.add_argument("stage", choices=("vectors","corpus","extremal"))
    cli.add_argument("--lanes", choices=(1,2,3,4), type=int, required=True)
    main(cli.parse_args())
