"""Recheck final inputs, counters, complete configurations, random outcomes and bounds."""
import csv
import hashlib
import json
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
OUT = ROOT/"bench/results-2b2"
def load(p):
    return json.loads(p.read_bytes())
def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()

def check():
    build = load(OUT/"build/final.json")
    for path, expected_hash in build["source_sha256"].items():
        assert sha(ROOT/path) == expected_hash, path
    scalar, threads = (load(OUT/m/"manifest.json") for m in ("single","threads"))
    for stage in ("single","threads","calibration"):
        d = OUT/stage
        meta = load(d/"manifest.json")
        assert meta["status"] == "complete"
        for name, expected in meta["output_sha256"].items():
            assert sha(d/name) == expected, d/name
    assert len({build["executable_sha256"],scalar["executable_sha256"],threads["executable_sha256"],
                sha(OUT/"single/grhprime"),sha(ROOT/"target/release/grhprime")})==1
    assert threads["observed_load_1min"][1] <= 16
    assert build["example_sha256"] == sha(ROOT/"target/release/examples/decision_campaign")
    random = (OUT/"correctness/random.log").read_text()
    audits = re.findall(r"^audit,(768|1024|2048),100000,[^\n]+,0$",random,re.M)
    assert sorted(audits) == sorted(["768","1024","2048"]*3) and "1 passed; 0 failed" in random
    tests = (OUT/"build/test.log").read_text()
    groups = re.findall(r"test result: ok\. (\d+) passed; (\d+) failed; (\d+) ignored",tests)
    assert len(groups)>=7 and all(int(x[1])==0 for x in groups)
    coverage = list(csv.DictReader((OUT/"correctness/coverage.csv").open()))
    prime_decisions = sum(int(r["decisions"]) for r in coverage if r["kind"]=="prime")
    rejected_primes = sum(int(r["composite"]) for r in coverage if r["kind"]=="prime")
    negatives = sum(int(r["decisions"]) for r in coverage if r["kind"]=="composite")
    accepted_composites = sum(int(r["probable"])+int(r["prime"]) for r in coverage if r["kind"]=="composite")
    for stage in ("corpus","vectors","extremal"):
        d = load(OUT/"correctness"/f"{stage}-manifest.json")
        assert d["status"]=="complete" and d["completed"]==d["planned"]
        assert d["sha256"]["target/release/examples/decision_campaign"]==build["example_sha256"]
    with (OUT/"correctness/extremal.tsv").open() as f:
        rows = list(csv.DictReader(f,delimiter="\t"))
    assert len(rows)==180 and sum(int(r["decisions"]) for r in rows)==18000000
    facts = dict(release_sha256=build["executable_sha256"], decision_example_sha256=build["example_sha256"],
               routine_tests=sum(int(x[0]) for x in groups), ignored_tests=sum(int(x[2]) for x in groups),
               random_comparisons=len(audits)*100000, prime_decisions=prime_decisions, rejected_primes=rejected_primes,
               certified_composite_decisions=negatives, accepted_certified_composites=accepted_composites,
               extremal_decisions=18000000, extremal_accepted=sum(int(r["probable"]) for r in rows),
               thread_visits=threads["rows"],thread_load_range=threads["observed_load_1min"],
               scalar_visits=sum(v['rows'] for v in scalar['shards'].values()))
    print(json.dumps(facts,indent=2))
    assert not rejected_primes and not accepted_composites
if __name__=="__main__":
    check()
