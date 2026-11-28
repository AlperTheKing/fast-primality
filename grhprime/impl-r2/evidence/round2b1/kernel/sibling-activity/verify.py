"""Verify the final activity record against its frozen inputs and the D1 cutoff."""
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path

base = Path(__file__).resolve().parent
later = base / "later"
initial_file = base / "intervals.json"
final_file = later / "intervals.json"
initial = json.loads(initial_file.read_text())
final = json.loads(final_file.read_text())
digest = lambda p: sha256(p.read_bytes()).hexdigest()
assert digest(initial_file) == final["prior_sha256"]
assert initial["snapshot_utc"] == final["prior_snapshot_utc"]
cutoff = datetime.fromisoformat(final["snapshot_utc"])
def events(data):
    return {(r["time_utc"], r["source"]) for r in data["output_events"]}
def sources(data):
    return {(r["source"], r["mtime_utc"], r["sha256"]) for r in data["sources"]}
def window_id(r):
    return (r["source"], r["label"], r["start_utc"])
assert events(initial) <= events(final)
assert sources(initial) <= sources(final)
source_events = {(t, path) for path, t, _ in sources(final)}
assert events(final) <= source_events
for row in final["sources"]:
    if "frozen_copy" in row:
        assert digest(later / row["frozen_copy"]) == row["sha256"]
for queue in "ABC":
    name = f"run{queue}.status"
    assert (later / name).read_bytes().startswith((base / name).read_bytes())
windows = {window_id(r):r for r in final["windows"]}
assert len(windows) == len(final["windows"])
for row in initial["windows"]:
    new = windows[window_id(row)]
    if row["end_status"] == "open_at_snapshot":
        assert new["end_utc"] >= row["end_utc"]
    else:
        assert new == row
for row in final["windows"]:
    assert datetime.fromisoformat(row["start_utc"]) <= datetime.fromisoformat(row["end_utc"]) <= cutoff
correctness = base.parents[3] / "bench/results-2b1/correctness"
latest = max((correctness / p).stat().st_mtime for p in ["vectors-matrix.tsv","vectors-regression-k1.tsv"])
assert latest < cutoff.timestamp()
print(json.dumps(dict(sha256=digest(final_file), prior_sha256=digest(initial_file), snapshot_utc=final["snapshot_utc"],
                     source_versions=len(sources(final)), output_observations=len(events(final)), intervals=len(windows),
                     open_at_cutoff=[r["label"] for r in windows.values() if r["end_status"] == "open_at_snapshot"],
                     last_vector_tsv_utc=datetime.fromtimestamp(latest,timezone.utc).isoformat()), indent=2))
