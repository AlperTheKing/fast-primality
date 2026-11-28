"""Add sourced concurrent-job inventories to closed vector and kernel manifests."""
import argparse
from collections import defaultdict
import hashlib
import json
from pathlib import Path
import shutil

from sibling_inventory import identify_sibling_activity, utc, ROOT, LEDGER

results = Path(__file__).resolve().parent
kernel = ROOT/'evidence/round2b1/kernel'
vectors = results/'correctness'
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--ledger', type=Path, default=LEDGER)
args = parser.parse_args()
catalog = json.loads((ROOT/args.ledger).read_text())
horizon = utc(catalog['snapshot_utc'])
log_dates = json.loads((results/'log-windows.json').read_text())


def log_window(log):
    recorded = log_dates[str(log.relative_to(ROOT))]
    assert hashlib.sha256(log.read_bytes()).hexdigest() == recorded['sha256']
    return [(utc(recorded['created_utc']), utc(recorded['last_write_utc']))]


def sessions(data):
    """Exclude stopped children and the inactive gaps between checkpoint runs."""
    spans = []
    for session in data['sessions']:
        start = utc(session.get('start') or session['started'])
        end = utc(session.get('end') or session.get('ended') or horizon)
        for gap in session.get('suspensions', []):
            stop = utc(gap['begin'])
            if start < stop:
                spans.append((start, stop))
            start = utc(gap.get('end') or end)
        if start <= end:
            spans.append((start, end))
    return spans


def preserve(path):
    backup = results/'as-recorded'/'correctness-and-kernel'/path.relative_to(ROOT)
    if not backup.exists():
        backup.parent.mkdir(parents=True, exist_ok=True)
        shutil.copyfile(path, backup)
    return backup


def campaign_name(path):
    name = path.stem
    if path.is_relative_to(kernel):
        if path.parent.name == 'public-corpus':
            return 'Integrated independent public-API review'
        if name.startswith('vendor-'):
            return 'Vendored kernel ' + name.removeprefix('vendor-').split('-')[0] + ' suite'
        if 'private-' in name:
            return 'Independent private arithmetic tests on the instrumented copy'
        if name.startswith('review-'):
            return 'Integrated independent public-API review'
        return 'Integrated kernel differential (' + name.split('-')[0] + ')'
    if path.parent.name == 'stage6-replication':
        return 'D2 independent stage-6 replication'
    return {'random': 'D3 random odd regression', 'certificates': 'D1 input certificate verifier',
            'extremal': 'D2 extremal acceptance study', 'composites-k1': 'D1 serial composite matrix',
            'vectors-matrix': 'D1 vector configuration matrix',
            'vectors-regression-k1': 'D1 serial regression prime'}.get(name.removesuffix('-manifest'), name)


def fields(windows, name, local_runs):
    overlap = sorted({label for label, intervals in local_runs.items() if label != name and
                      any(max(a, c) < min(b, d) for a, b in windows for c, d in intervals)})
    evidence = identify_sibling_activity(windows, args.ledger)
    return dict(locally_observed_overlapping_campaigns=overlap, **evidence)


# Capture the named, local workload intervals whose clocks are independently available.
local = defaultdict(list)
for path in (results/'proof').glob('*-k*.json'):
    m = json.loads(path.read_text())
    if m.get('finished'):
        local['Proof timing ' + path.stem].append((utc(m['started']), utc(m['finished'])))
for name in ('single','sampling','threads'):
    m = json.loads((results/name/'manifest.json').read_text())
    local[name+' timing campaign'].append((utc(m['start_utc']), utc(m['end_utc'])))
for name in ('build','test'):
    local['Release '+name].extend(log_window(results/'build'/(name+'.log')))

paths = sorted(vectors.glob('*manifest.json')) + [vectors/'stage6-replication/manifest.json']
paths += sorted(kernel.glob('*.json')) + sorted((kernel/'prior-profile').glob('*.json'))
paths += sorted((kernel/'public-corpus').glob('*.json'))
paths += sorted(kernel.glob('vendor-*.manifest'))
closed = []
for path in paths:
    if path.suffix == '.manifest':
        spans = log_window(path.with_suffix('.log'))
        data = None
    else:
        data = json.loads(path.read_text())
        if 'start_unix' in data and 'end_unix' in data:
            spans = [(utc(data['start_unix']), utc(data['end_unix']))]
        elif 'sessions' in data:
            spans = sessions(data)
        elif 'ended' in data:
            spans = [(utc(data['started']), utc(data['ended']))]
        elif 'end' in data:
            spans = [(utc(data['start']), utc(data['end']))]
        elif path.name == 'certificates-manifest.json':
            spans = log_window(path.with_name(data['output']))
        else:
            continue
    label = campaign_name(path)
    local[label].extend(spans)
    if spans and max(end for _,end in spans) <= horizon and (data or {}).get('status') not in ('running','suspended'):
        closed.append((path, data, spans, label))

for path, data, spans, label in closed:
    updated = fields(spans, label, local)
    backup = preserve(path)
    if data is None:
        original = backup.read_text().replace('concurrent_project_jobs=', 'launcher_inventory_as_recorded=', 1)
        names = sorted(set(updated['locally_observed_overlapping_campaigns'] + updated['independent_project_jobs']))
        path.write_text(original.rstrip()+'\nconcurrent_project_jobs='+json.dumps(names)+'\n'+
                        'retrospective_inventory='+json.dumps(updated)+'\n')
        continue
    original = json.loads(backup.read_text())
    original_list = original.get('concurrent_project_jobs',original.get('other_project_jobs',[]))
    reported = original.get('other_known_project_jobs')
    if reported:
        updated['launcher_description_as_recorded'] = reported
    if 'sessions' in data:
        for s in data['sessions']:
            known = (s.get('known_concurrent_project_jobs',[]) + s.get('other_project_jobs',[]) +
                     s.get('additional_known_concurrent_project_jobs',[]))
            for allocation in s.get('allocations', []):
                known += allocation['other_project_jobs']
            original_list = original_list + known
            active = sessions({'sessions':[s]})
            s.update(fields(active, label, local))
    data.update(updated)
    data['concurrent_project_jobs'] = sorted(set(original_list+updated['locally_observed_overlapping_campaigns']+
                                                  updated['independent_project_jobs']))
    data['inventory_as_recorded'] = str(backup.relative_to(ROOT))
    if path.name == 'certificates-manifest.json':
        data['inventory_window_basis'] = 'Creation and final write of the redirected verification log on this host.'
    path.write_text(json.dumps(data,indent=2)+'\n')
print(f'Annotated {len(closed)} closed correctness and kernel manifests through {horizon.isoformat()}.')
