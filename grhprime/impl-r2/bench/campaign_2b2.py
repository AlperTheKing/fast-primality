"""Run, checkpoint and verify the calibration, scalar and threaded measurements from the crate root."""
import argparse
from collections import defaultdict
import csv
import json
import os
from pathlib import Path
import shutil
from statistics import mean, median
import subprocess
import sys
import time

import archive_v2 as archive
from campaign_2b1 import command, selected_per_class, write_manifest
from campaign_files import inventory, release_build, sha, snapshot, utc
from process_snapshot import preflight

ROOT = Path.cwd()
DEST = ROOT/'bench/results-2b2'
DISPATCH = DEST/'single/dispatch.csv'
EXE = ROOT/'target/release/grhprime'
SEED = '20261127'
SIZES = tuple(archive.PRIMES_PER_CLASS)
THREAD_SIZES = (1024, 2048, 4096, 8192)
THREAD_COUNTS = (1, 2, 3, 4, 7)
THREAD_METHODS = ('ours-gated', 'ours-eager', 'mr7-neon', 'sqft3', 'best-gated', 'best-eager')
CANDIDATES = ('ours-short', 'sqft3')
PROVEN = ('ours-short', 'ours-wide', 'sqft3', 'rqft', 'mr7', 'mr7-neon')


def csv_file(path, rows):
    if not rows:
        raise ValueError(f'empty output {path}')
    archive.write_csv(path, rows[0].keys(), rows)


def hash_files(root, expected):
    for name, digest in expected.items():
        if sha(root/name) != digest:
            raise ValueError(f'digest mismatch for {root/name}')


def verify_scalar(dest, manifest):
    """Reconstruct the final table from raw counter endpoints on each input."""
    cohort = defaultdict(list)
    seen = set()
    count = 0
    for bits in SIZES:
        path = dest/f'bits-{bits}'
        shard = json.loads((path/'manifest.json').read_bytes())
        if (shard['executable_sha256'] != manifest['executable_sha256'] or
                shard['release_profile'] != manifest['release_profile'] or
                shard['status'] != 'complete' or shard['bits'] != [bits]):
            raise ValueError(f'incompatible shard {bits}')
        hash_files(path, shard['output_sha256'])
        low = {}
        for row in archive.read_csv(path/'samples.csv'):
            key = row['file'], row['method']
            values = [int(row[f'{f}_after']) - int(row[f'{f}_before']) for f in ('cpu_ns','cycles')]
            if values != [int(row['cpu_ns']),int(row['cycles'])] or min(values) <= 0:
                raise ValueError(f'counter mismatch {key}')
            low[key] = list(map(min, zip(low.get(key, values), values)))
            count += 1
        input_rows = archive.read_csv(path/'summary.csv')
        if low.keys() != {(r['file'], r['method']) for r in input_rows}:
            raise ValueError(f'incomplete summary in {path}')
        for row in input_rows:
            key = row['file'],row['method']
            if (key in seen or low[key] != [int(row['minimum_cpu_ns']), int(row['minimum_cycles'])]):
                raise ValueError(f'input minima {key}')
            seen.add(key)
            cls = row['class'] if row['kind'] == 'prime' else 'composite'
            cohort[bits,cls,'all',row['method']].append(low[key])
            if row['kind'] == 'prime':
                cohort[bits,cls,row['symbol5'],row['method']].append(low[key])
    for row in archive.read_csv(dest/'class_means.csv'):
        subset = int(row['bits']),row['class'],row['symbol5']
        values = cohort[*subset,row['method']]
        cpu, cycles = map(mean, zip(*values))
        units = mean(v[1] for v in cohort[*subset,'unit-mpz-wide'])
        if (cpu != float(row['mean_minimum_cpu_ns']) or cycles != float(row['mean_minimum_cycles'])
                or cycles/units != float(row['cycles_over_unit_wide']) or len(values) != int(row['inputs'])):
            raise ValueError(f'class minima {row}')
    return dict(raw_rows=count, input_minima=len(seen), status='verified')


def select(rows):
    groups = defaultdict(lambda: defaultdict(list))
    for r in rows:
        if r['kind'] == 'prime' and r['method'] in CANDIDATES:
            groups[int(r['bits']),r['class']][r['method']].append(int(r['minimum_cycles']))
    choices = []
    for (bits, cls), candidates in sorted(groups.items()):
        if any(len(candidates[m]) != archive.PRIMES_PER_CLASS[bits] for m in CANDIDATES):
            raise ValueError(f'incomplete calibration {bits} {cls}')
        adjusted = {m:mean(candidates[m]) for m in CANDIDATES}
        choices.append(dict(bits=bits, **{'class':cls}, method=min(adjusted, key=adjusted.get),
                            inputs=len(candidates[CANDIDATES[0]]), ours_short=adjusted['ours-short'],
                            sqft3=adjusted['sqft3']))
    return choices


def winners(dest, means, selected):
    cells = defaultdict(dict)
    for row in means:
        if row['symbol5'] == 'all':
            cells[row['bits'],row['class']][row['method']] = row['mean_minimum_cycles']
    methods = archive.columns('final')
    records = []
    with (dest/'tables.md').open('a') as out:
        print('\n## Fastest bounded decision in each class\n', file=out)
        print(archive.FINAL_GUARANTEES, file=out)
        print('\nEach ratio is the column’s mean minimum cycles divided by the winner’s. '
              'Values above one indicate a slower column. The winner search includes every '
              'independent bounded decision column. The deployed procedure was chosen among '
              'the allowed candidates in a separate calibration on certified primes.\n', file=out)
        print('Both certified composites at each size belong to the S7 residue class.\n', file=out)
        print('| Bits | Class | Deployed | Winner | ' + ' | '.join(methods) + ' |', file=out)
        print('|---:|---|---|---|' + '---:|'*len(methods), file=out)
        for (bits, cls), cycles in sorted(cells.items()):
            winner = min(PROVEN, key=cycles.get)
            deploy = selected[bits, 's7' if cls == 'composite' else cls]
            ratios = {m:cycles[m]/cycles[winner] for m in methods}
            records.append(dict(bits=bits, **{'class':cls}, deployed=deploy, winner=winner, **ratios))
            print(f'| {bits} | {cls} | {deploy} | {winner} | ' +
                  ' | '.join(f'{ratios[m]:.4f}' for m in methods) + ' |', file=out)
    csv_file(dest/'winner_ratios.csv', records)


def decision_table(path):
    table = {(int(r['bits']),r['class']):r['method'] for r in archive.read_csv(path)}
    if table.keys() != {(b,c) for b in SIZES for c in archive.CLASSES} or not set(table.values()) <= set(CANDIDATES):
        raise ValueError(f'incomplete deployment file {path}')
    return table


def scalar(dest, meta, calibration):
    runner = dest/'grhprime'
    if not runner.is_file():
        shutil.copy2(EXE, runner)
    if sha(runner) != meta['executable_sha256']:
        raise ValueError('pinned executable digest changed')
    series = 'calibration' if calibration else 'final'
    selected = {} if calibration else decision_table(DISPATCH)
    summary = []
    for bits in SIZES:
        shard = dest/f'bits-{bits}'
        previous = shard/'manifest.json'
        if shard.exists() and (not previous.is_file() or json.loads(previous.read_bytes())['status'] != 'complete'):
            shard.rename(dest/f'bits-{bits}-interrupted-{time.time_ns()}')
        if not shard.exists():
            meta.update(next_bits=bits, status='running')
            command(meta, dest, [runner, 'bench', '--series', series, '--bits', bits,
                                 '--out', shard, '--seed', SEED])
        state = json.loads(previous.read_bytes())
        if (state['status'] != 'complete' or state['bits'] != [bits] or
                state['methods'] != list(archive.columns(series)) or
                state.get('build_manifest_sha256') != meta['build_manifest_sha256'] or
                state['executable_sha256'] != meta['executable_sha256'] or
                state['launcher_concurrent_project_jobs'] != []):
            raise ValueError(f'incompatible scalar shard {shard}')
        hash_files(shard, state['output_sha256'])
        for r in archive.read_csv(shard/'summary.csv'):
            for f in ('minimum_cpu_ns','minimum_cycles'):
                r[f] = int(r[f])
            summary.append(r)
        if not calibration:
            for r in archive.read_csv(shard/'samples.csv'):
                if r['method'] != 'best':
                    continue
                expected = selected[bits,r['class']]
                want = r['class'] if expected == 'ours-short' else expected
                if (r['selected_method'].lower() != want or
                        r['kind'] == 'prime' and not 0 < float(r['false_pass_bound']) <= 1e-4):
                    raise ValueError(f'incorrect dispatch {r["file"]}')
        meta.setdefault('shards', {})[str(bits)] = dict(rows=state['sample_rows'],
                                                         manifest_sha256=sha(previous))
        csv_file(dest/'summary.csv', summary)
        choices = select(summary)
        csv_file(dest/'candidate_means.csv', choices)
        if not calibration:
            means = archive.class_means(summary, archive.columns(series))
            csv_file(dest/'class_means.csv', means)
            archive.tables(dest, means, archive.columns(series), archive.FINAL_GUARANTEES)
            archive.dividends(dest, summary)
            winners(dest, means, selected)
        write_manifest(dest, meta)
    if calibration:
        result = [{k:v for k,v in row.items() if k in ('bits','class','method')} for row in choices]
        temporary = DISPATCH.with_suffix('.tmp')
        csv_file(temporary, result)
        decision_table(temporary)
        temporary.replace(DISPATCH)
        meta['dispatch_sha256'] = sha(DISPATCH)
    else:
        meta['verification'] = verify_scalar(dest, meta)
        meta['validation_crossovers'] = [
            dict(bits=r['bits'], **{'class':r['class']}, calibration=selected[r['bits'],r['class']],
                 validation=r['method']) for r in choices if selected[r['bits'],r['class']] != r['method']]


def thread_tables(dest, rows):
    groups = defaultdict(list)
    for r in rows:
        groups[int(r['bits']),r['class'],int(r['k']),r['method']].append(r)
    summary = []
    for (bits, cls, k, method), group in sorted(groups.items()):
        if len(group) != 3:
            raise ValueError('a threaded cell needs three certified primes')
        summary.append(dict(bits=bits, **{'class':cls}, k=k, method=method, primes=3,
                            **{'median_'+f:median(int(r[f]) for r in group) for f in
                               ('wall_ns','total_cpu_ns','serial_cpu_ns','critical_path_ns')}))
    csv_file(dest/'decisions.csv', rows)
    csv_file(dest/'summary.csv', summary)
    with (dest/'tables.md').open('w') as out:
        print('# Threaded decisions\n', file=out)
        print(archive.FINAL_GUARANTEES + '\n', file=out)
        print('Each cell gives median wall / total process CPU / critical path in milliseconds '
              'over three primes. The critical path adds serial CPU to the longest worker interval. '
              'Individual worker CPU intervals appear in decisions.csv.\n', file=out)
        print('| Bits | Class | k | '+' | '.join(THREAD_METHODS)+' |', file=out)
        print('|---:|---|---:|'+'---:|'*len(THREAD_METHODS), file=out)
        groups = defaultdict(dict)
        for r in summary:
            groups[r['bits'],r['class'],r['k']][r['method']] = r
        for (bits, cls, k), by_method in groups.items():
            values = [' / '.join(f'{by_method[m]["median_"+f]/1e6:.4f}' for f in
                                 ('wall_ns','total_cpu_ns','critical_path_ns')) for m in THREAD_METHODS]
            print(f'| {bits} | {cls} | {k} | '+' | '.join(values)+' |', file=out)


def threaded(dest, meta):
    selected = decision_table(DISPATCH)
    settings = {(str(k),m) for k in THREAD_COUNTS for m in THREAD_METHODS}
    rows = []
    for bits in THREAD_SIZES:
        for cls in archive.CLASSES:
            for path in selected_per_class(bits, cls, 3):
                raw = dest/(path.stem+'.csv')
                command(meta, dest, [EXE, 'thread-bench', '--series', 'final', '--file', path,
                                     '--threads', '1,2,3,4,7', '--expect', 'prime', '--reps', '1',
                                     '--seed', SEED, '--max-load', '16'], raw)
                batch = archive.read_csv(raw)
                if len(batch) != len(settings) or {(r['k'], r['method']) for r in batch} != settings:
                    raise ValueError(f'threaded block incomplete in {raw}')
                for row in batch:
                    k = int(row['k'])
                    method = row['method']
                    branch = 'mr7-neon' if method == 'mr7-neon' else cls
                    if method == 'sqft3' or method.startswith('best-') and selected[bits,cls] == 'sqft3':
                        branch = 'sqft3'
                    work = list(map(int, row['worker_cpu_ns'].split()))
                    rounds = {'phi8':3,'phi4':4,'s7':7,'mr7-neon':7,'sqft3':2}[branch]
                    gated = k > 1 and method.endswith('-gated') and branch != 'sqft3'
                    if (row['verdict'] != 'probable_prime' or row['branch'].lower() != branch or
                            int(row['rounds']) != rounds or len(work) != min(k, rounds - int(gated)) or
                            min(work) <= 0 or max(work) + int(row['serial_cpu_ns']) != int(row['critical_path_ns'])):
                        raise ValueError(f'incorrect decision or worker accounting {row}')
                    rows.append(dict(**row, **{'class':cls}))
    thread_tables(dest, rows)
    meta['rows'] = len(rows)
    loads = [float(r[f]) for r in rows for f in ('load_1m_before','load_1m_after')]
    meta['observed_load_1min'] = [min(loads),max(loads)]


def run(mode):
    dest = DEST/mode
    dest.mkdir(parents=True, exist_ok=True)
    if inventory()['launcher_concurrent_project_jobs'] != []:
        raise ValueError('supply the inventory of other launcher workloads and run in isolation')
    record = DEST/'build'/('calibration.json' if mode == 'calibration' else 'final.json')
    release = release_build(EXE, record)
    manifest = dest/'manifest.json'
    if manifest.is_file():
        meta = json.loads(manifest.read_bytes())
        if meta['executable_sha256'] != sha(EXE) or meta['status'] == 'complete':
            raise ValueError('existing campaign already complete or from another build')
        if mode == 'threads' and any(dest.glob('*.csv')):
            attempt = dest/f'interrupted-{time.time_ns()}'
            attempt.mkdir()
            shutil.copy2(manifest, attempt/'manifest.json')
            for part in dest.glob('*.csv'):
                part.rename(attempt/part.name)
            meta.setdefault('interrupted_runs', []).append(attempt.name)
    else:
        extra = [Path(__file__).resolve(), ROOT/'bench/process_snapshot.py', DISPATCH]
        meta = dict(mode=mode, status='starting', start_utc=utc(), start_load_average=os.getloadavg(),
                    launcher=sys.argv, commands=[], executable_sha256=sha(EXE), **release, **inventory(),
                    corpus_manifest_sha256=sha(archive.CORPUS/'manifest.csv'),
                    source_sha256=snapshot(dest, extra, [record]))
    reading = preflight()
    meta.setdefault('host_preflight', []).append(dict(utc=utc(), **reading))
    if mode == 'threads':
        meta['critical_path'] = 'Calling-thread serial CPU plus max(worker_cpu_ns).'
        meta['load_gate'] = 'One-minute average at most 16 before campaign and before/after each visit.'
    if mode == 'threads' and reading['load_average_1_5_15'][0] > 16:
        meta.update(status='deferred_high_load')
        write_manifest(dest, meta)
        print('Thread campaign deferred at the preflight load gate.', file=sys.stderr)
        return 3
    write_manifest(dest, meta)
    try:
        if mode == 'threads':
            threaded(dest, meta)
        else:
            scalar(dest, meta, mode == 'calibration')
    except Exception as error:
        meta.update(status='interrupted', error=str(error), last_update_utc=utc())
        write_manifest(dest, meta)
        raise
    meta.update(status='complete', end_utc=utc(), end_load_average=os.getloadavg())
    meta['output_sha256'] = {p.name:sha(p) for p in dest.iterdir() if p.is_file() and p != manifest}
    write_manifest(dest, meta)
    return 0


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=('calibration','single','threads','verify'))
    mode = parser.parse_args().mode
    if mode == 'verify':
        dest = DEST/'single'
        meta = json.loads((dest/'manifest.json').read_bytes())
        hash_files(dest, meta['output_sha256'])
        print(json.dumps(verify_scalar(dest, meta)))
    else:
        sys.exit(run(mode))
