"""Intersect measured UTC intervals with the frozen independent-project activity log."""
from datetime import datetime, timezone
from functools import cache
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LEDGER = Path('evidence/round2b1/kernel/sibling-activity/intervals.json')


def utc(value):
    if isinstance(value, (int, float)):
        return datetime.fromtimestamp(value, timezone.utc)
    parsed = datetime.fromisoformat(value) if isinstance(value, str) else value
    if parsed.utcoffset() is None:
        raise ValueError('inventory observations require an explicit time zone')
    return parsed.astimezone(timezone.utc)


@cache
def ledger(path):
    raw = path.read_bytes()
    return json.loads(raw), hashlib.sha256(raw).hexdigest()


def identify_sibling_activity(windows, ledger_path=LEDGER):
    """Return manifest fields for one or more (UTC start, UTC end) observations."""
    observations = [(utc(a), utc(b)) for a, b in windows]
    if any(b < a for a, b in observations):
        raise ValueError('run finished before it started')
    path = (ROOT / ledger_path).resolve()
    catalog, digest = ledger(path)
    intersections = []
    for row in catalog['windows']:
        for a, b in observations:
            lo = max(a, utc(row['start_utc']))
            hi = min(b, utc(row['end_utc']))
            if lo <= hi:
                intersections.append(dict(label=row['label'], source=row['source'],
                                          overlap_start_utc=lo.isoformat(), overlap_end_utc=hi.isoformat(),
                                          window_end_status=row['end_status']))
    events = [row for row in catalog['output_events']
              if any(a <= utc(row['time_utc']) <= b for a, b in observations)]
    labels = sorted({row['label'] for row in intersections + events})
    snapshot = utc(catalog['snapshot_utc'])
    return dict(independent_project_jobs=labels, sibling_activity_evidence=dict(
        ledger=str(path.relative_to(ROOT)), ledger_sha256=digest, snapshot_utc=snapshot.isoformat(),
        observations_utc=[[a.isoformat(), b.isoformat()] for a, b in observations],
        intersections=intersections, output_events=events,
        output_event_interpretation='File writes are point evidence. Their producing jobs have unknown start and end times.',
        observations_extend_past_snapshot=any(b > snapshot for a, b in observations)))
