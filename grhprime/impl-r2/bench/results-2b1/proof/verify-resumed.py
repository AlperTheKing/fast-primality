"""Check archived hashes and add the launcher's suspended-job inventory to this run."""
import hashlib
import json
from pathlib import Path

proof = Path(__file__).resolve().parent
root = proof.parents[2]
threads = proof.parent / "threads"
sleeping = ["D1 serial regression proof stopped by SIGSTOP; launcher asleep on FIFO"]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def save(path, data):
    path.write_text(json.dumps(data, indent=2) + "\n")


for path in sorted(proof.glob("*-*-k*.json")):
    doc = json.loads(path.read_text())
    assert doc["status"] == 0 and sha(root / doc["driver"]) == doc["driver_sha256"]
    assert sha(proof / "proof_baseline.c") == doc["baseline_source_sha256"]
    assert sha(root / doc["command"][-1]) == doc["input_sha256"]
    if "miller" in path.name:
        saved = next(p for p in (proof / "scripts").glob("*.py") if sha(p) == doc["build_check_sha256"])
        doc["archived_build_check"] = str(saved.relative_to(proof))
        if path.stem.endswith("k4") and "as_recorded_manifest" not in doc:
            doc["suspended_project_jobs"] = sleeping
            doc["inventory_source"] = "campaign launcher's post-run annotation"
        if "as_recorded_manifest" not in doc:
            save(path, doc)
path = threads / "manifest.json"
doc = json.loads(path.read_text())
assert doc["status"] == "complete" and doc["rows"] == 405
assert doc["release_profile"] == {"opt-level": 3, "lto": "thin", "codegen-units": 1}
assert doc.get("launcher_concurrent_project_jobs", doc["concurrent_project_jobs"]) == []
for prefix, files in [(threads, doc["output_sha256"]), (threads / "scripts", doc["source_sha256"])]:
    for name, digest in files.items():
        assert sha(prefix / name) == digest
if "as_recorded_manifest" in doc:
    assert doc["suspended_project_jobs"] == sleeping
    assert doc["concurrent_project_jobs"] == doc["independent_project_jobs"]
else:
    doc["suspended_project_jobs"] = sleeping
    doc["suspended_inventory_source"] = "campaign launcher's post-run annotation"
    save(path, doc)
