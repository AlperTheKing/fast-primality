#!/usr/bin/env python3
"""Stream configurations through the production entry point, resuming completed rows."""
import argparse
import csv
import datetime as dt
import hashlib
import itertools
import json
import os
from pathlib import Path
import subprocess
import sys

OUT = Path(__file__).resolve().parent
ROOT = OUT.parents[2]
os.chdir(ROOT)
BINARY = Path("target/decision-campaign-2b1")
VECTORS = Path("../bench/vectors")
HEADER = "key id bits kind method law kernel workers schedule decisions branch composite prime probable min_rounds max_rounds cpu_ns passed_stages".split()
METHODS = ["ours", "mr7", "mr7-neon", "gmp24", "gmp31", "flint", "miller"]
FACTORS = {
    "S7": [(18671,728131,1359493391), (1073263,3219787,5366311), (89119,980299,213081139)],
    "Phi4": [(33301,752581,737108821), (1072213,3216637,5361061), (7573,2127733,1150951573)],
    "Phi8": [(53617,4664593,74258161), (18049,703873,1588025473), (1117033,3351097,5585161)],
}

def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def now():
    return dt.datetime.now(dt.timezone.utc).isoformat()

def records():
    rows = []
    for file in sorted(VECTORS.glob("*.jsonl")):
        for i, line in enumerate(file.read_text().splitlines(), 1):
            r = json.loads(line)
            assert digest_string(r["hex"]) == r["sha256_hex"]
            kind = r["kind"]
            if kind != "prime":
                assert kind in {"prime_power", "composite_kfamily", "carmichael", "strong_pseudoprime", "composite_family", "semiprime_balanced"}
                kind = "composite"
            rec = (f"{file.stem}-{i:03}", r["hex"], kind, r["bits"], r["id"].startswith("proth_"))
            rows.append(rec)
    assert len(rows) == 127 and sum(r[-1] for r in rows) == 1
    return rows

def digest_string(s):
    return hashlib.sha256(s.encode()).hexdigest()

def vector_jobs(phase, workers):
    for record, value, kind, bits, regression in records():
        # Proof jobs are individually resumable on the largest primes.
        for method in METHODS:
            if phase == "composites" and kind != "composite":
                continue
            if phase == "primes" and (kind != "prime" or method == "miller"):
                continue
            if phase == "proofs" and (kind != "prime" or method != "miller"):
                continue
            if phase == "regression" and (not regression or method != "miller"):
                continue
            count = (20 if bits <= 4096 else 3) if kind == "prime" else 1
            for law, kernel, (k, sched) in itertools.product(
                ["short", "wide"], ["neon", "ref"], [(1,"gated"),(3,"gated"),(3,"eager")]
            ):
                if workers and k != workers:
                    continue
                repeats = range(count) if method == "miller" and kind == "prime" else range(1)
                for rep in repeats:
                    if phase == "regression" and (rep, k, law, kernel, sched) != (0, 1, "short", "neon", "gated"):
                        continue
                    n = count if len(repeats) == 1 else 1
                    key = f"{record}.{method}.{law}.{kernel}.{k}.{sched}.{rep}"
                    yield key, record, "0x"+value, kind, method, law, kernel, k, sched, n

def extremal_jobs():
    from math import prod
    for batch in range(20):
        for group, factors in FACTORS.items():
            for i, triple in enumerate(factors, 1):
                for law in ["wide", "short"]:
                    name = f"{group}-{i}"
                    yield (f"{name}.{law}.{batch}", name, str(prod(triple)), "extremal",
                           "ours", law, "neon", 1, "gated", 100000)

def execute(args):
    stage = args.phase
    suffix = f"-k{args.workers}" if args.workers else ""
    tag = stage + suffix
    path = OUT / (tag + ".tsv")
    manifest = OUT / (tag + "-manifest.json")
    old = json.loads(manifest.read_text()) if manifest.exists() else {}
    identity = {str(p): digest(p) for p in [BINARY, Path(__file__).resolve().relative_to(ROOT),
                Path("examples/decision_campaign.rs"), *sorted(VECTORS.glob("*.jsonl"))]}
    if old and identity != old["sha256"]:
        raise ValueError("Inputs or executable changed since the last checkpoint")
    jobs = list(extremal_jobs() if stage == "extremal" else vector_jobs(stage, args.workers))
    done = set()
    if path.exists():
        with path.open() as f:
            for row in csv.DictReader(f, delimiter="\t"):
                if row["passed_stages"] is None or row["key"] in done:
                    raise ValueError(f"Invalid checkpoint row {row['key']}")
                done.add(row["key"])
    limits = {j[0] for j in jobs}
    assert done <= limits and len(limits) == len(jobs)
    record = {"started": now(), "load": os.getloadavg(), "known_concurrent_project_jobs": args.concurrent,
              "command": ["python3", "-B", str(Path(__file__).resolve().relative_to(ROOT)), *sys.argv[1:]],
              "completed_before": len(done)}
    data = dict(status="running", sha256=identity, planned=len(jobs), sessions=old.get("sessions",[])+[record])
    def save():
        tmp = manifest.with_suffix(".tmp")
        tmp.write_text(json.dumps(data, indent=2)+"\n")
        tmp.replace(manifest)
    save()
    try:
        with path.open("a", buffering=1) as out, subprocess.Popen(
            [BINARY], text=True, stdin=subprocess.PIPE, stdout=subprocess.PIPE, bufsize=1
        ) as proc:
            if not done and path.stat().st_size == 0:
                out.write("\t".join(HEADER)+"\n")
            for job in jobs:
                if job[0] in done:
                    continue
                proc.stdin.write("\t".join(map(str,job))+"\n")
                proc.stdin.flush()
                response = proc.stdout.readline()
                if not response.endswith("\n"):
                    raise RuntimeError(f"incomplete result {job[0]}")
                row = dict(zip(HEADER, response.rstrip().split("\t"), strict=True))
                assert row["key"] == job[0] and int(row["decisions"]) == job[-1]
                out.write(response)
                done.add(job[0])
                if row["kind"] == "prime" and int(row["composite"]):
                    raise RuntimeError(f"REJECTED PRIME {row['key']}")
                if row["kind"] == "composite" and int(row["composite"]) != int(row["decisions"]):
                    print(f"Composite pass {row['key']}", file=sys.stderr, flush=True)
                if (OUT / "pause").exists():
                    break
            proc.stdin.close()
            if proc.wait():
                raise RuntimeError("campaign runner failed")
        data["status"] = "complete" if len(done) == len(jobs) else "paused"
    finally:
        record.update(ended=now(), end_load=os.getloadavg(), completed_after=len(done))
        save()

if __name__ == "__main__":
    p = argparse.ArgumentParser(__doc__)
    p.add_argument("phase", choices=["primes","composites","proofs","extremal","regression"])
    p.add_argument("--workers", type=int, choices=[1,3])
    p.add_argument("--concurrent", nargs="*", default=[])
    execute(p.parse_args())
