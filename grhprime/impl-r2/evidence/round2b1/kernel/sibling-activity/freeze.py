"""Freeze independent run records from the same project. Read sibling folders only."""
from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import re
from zoneinfo import ZoneInfo

initial = Path(__file__).resolve().parent
out = initial / "later"
if (out / "intervals.json").exists():
    raise SystemExit("The later observation has already been frozen.")
out.mkdir(exist_ok=True)
root = initial.parents[3]
source = root.parent
tz = ZoneInfo("America/New_York")
start = datetime(2026, 11, 27, 9, 54, tzinfo=tz)
cutoff = datetime.now(timezone.utc)
iso = lambda t: t.astimezone(timezone.utc).isoformat()
data = dict(snapshot_utc=iso(cutoff), earliest_output_event_utc=iso(start), timezone="America/New_York",
            windows=[], output_events=[], sources=[])
def write_json(path, obj):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(obj, indent=2) + "\n")
    tmp.replace(path)

def record(path, *, copy=False):
    payload = path.read_bytes()
    rel = str(path.relative_to(source))
    entry = dict(source=rel, sha256=sha256(payload).hexdigest(), bytes=len(payload),
                 mtime_utc=iso(datetime.fromtimestamp(path.stat().st_mtime, timezone.utc)))
    if copy:
        snap = out / path.name
        snap.write_bytes(payload)
        entry["frozen_copy"] = snap.name
    data["sources"].append(entry)
    return rel, payload

for q in "ABC":
    p = source / f"notes/kernel_review/fuzz/logs/run{q}.status"
    rel, raw = record(p, copy=True)
    live = {}
    for line in raw.decode().splitlines():
        match = re.match(r"^(\w+ \w+ +\d+ \d+:\d+:\d+ EST 2026) (start|end|killed) ([^:\s]+)", line)
        if not match:
            continue
        ts, ev, name = match.groups()
        stamp = iso(datetime.strptime(ts.replace(" EST", ""), "%a %b %d %H:%M:%S %Y").replace(tzinfo=tz))
        if ev == "start":
            assert name not in live
            live[name] = dict(label=f"Independent kernel review, queue {q}, {name}", source=rel, start_utc=stamp)
        else:
            assert name in live, line
            data["windows"].append(dict(**live.pop(name), end_utc=stamp, end_status=ev))
    for name, row in live.items():
        data["windows"].append(dict(**row, end_utc=iso(cutoff), end_status="open_at_snapshot"))

# Output timestamps establish point observations. A single write gives no run duration.
groups = {
    "notes/code_review/kernel_verify": "Independent kernel verification",
    "notes/code_review/logic": "Independent decision logic review",
    "notes/code_review/logic_verify": "Independent decision logic verification",
    "notes/code_review/sampler_verify": "Independent base sampler verification",
    "notes/frobenius": "Independent mathematical reference checks",
    "notes/kernel_review/small": "Independent fixed-width kernel review",
    "notes/kernel_review/medium": "Independent medium-width kernel review",
    "paper": "Paper compilation",
}
for group, label in groups.items():
    for directory, dirs, files in os.walk(source / group):
        dirs[:] = sorted(d for d in dirs if d not in {"target", ".git", "__pycache__", "crate", "crate_hooks"})
        for name in sorted(files):
            p = Path(directory) / name
            if group == "paper":
                if p.suffix != ".pdf":
                    continue
            elif p.suffix not in {".log", ".out", ".json", ".jsonl", ".txt", ".csv", ".tsv"}:
                continue
            if not p.is_file() or p.stat().st_size == 0:
                continue
            moment = datetime.fromtimestamp(p.stat().st_mtime, timezone.utc)
            if not start <= moment <= cutoff:
                continue
            rel, _ = record(p)
            data["output_events"].append(dict(label=label, time_utc=iso(moment), source=rel))

data["windows"].sort(key=lambda row:(row["start_utc"],row["label"]))
prior_bytes = (initial / "intervals.json").read_bytes()
prior = json.loads(prior_bytes)
data["prior_snapshot_utc"] = prior["snapshot_utc"]
data["prior_sha256"] = sha256(prior_bytes).hexdigest()
observed = {(row["source"], row["time_utc"]) for row in data["output_events"]}
data["output_events"].extend(row for row in prior["output_events"]
                             if (row["source"], row["time_utc"]) not in observed)
observed = {(row["source"], row["sha256"], row["mtime_utc"]) for row in data["sources"]}
for row in prior["sources"]:
    if (row["source"], row["sha256"], row["mtime_utc"]) not in observed:
        entry = dict(row)
        if "frozen_copy" in entry:
            entry["frozen_copy"] = "../" + entry["frozen_copy"]
        data["sources"].append(entry)
data["output_events"].sort(key=lambda row:(row["time_utc"],row["source"]))
write_json(out/"intervals.json", data)
