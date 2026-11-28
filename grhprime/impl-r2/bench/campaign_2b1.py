"""Run and reduce the round 2b-1 scalar, threaded and sampler measurements.

Run from the crate root. Build grhprime and the sampling_cost example first.
Set GRH_CONCURRENT_JOBS to a JSON list of other known project jobs.
"""
import argparse
from collections import defaultdict
import csv
import json
import os
from pathlib import Path
from statistics import mean, median
import shutil
import subprocess
import sys
import time

import archive_v2 as archive
from campaign_files import inventory, release_build, sha, snapshot, utc

ROOT = Path.cwd()
BENCH = ROOT/'bench'
CORPUS = BENCH/'corpus'
EXE = ROOT/'target/release/grhprime'
SIZES = list(archive.PRIMES_PER_CLASS)


def write_manifest(dest, meta):
    temp = dest/'manifest.tmp'
    temp.write_text(json.dumps(meta, indent=2) + '\n')
    temp.replace(dest/'manifest.json')


def command(meta, dest, argv, output=None):
    argv = [str(x.relative_to(ROOT)) if isinstance(x, Path) and x.is_relative_to(ROOT) else str(x) for x in argv]
    meta['commands'].append(dict(argv=argv, stdout=output.name if output else None))
    write_manifest(dest, meta)
    if output:
        with output.open('w') as stream:
            subprocess.run(argv, stdout=stream, check=True)
    else:
        subprocess.run(argv, check=True)


def write_tables(dest, summary):
    means = archive.class_means(summary)
    archive.write_csv(dest/'class_means.csv', means[0].keys(), means)
    archive.tables(dest, means)
    archive.dividends(dest, summary)


def scalar(dest, meta):
    # A later build in a gap between measured strata cannot change this runner.
    runner = dest/'grhprime'
    if not runner.exists():
        shutil.copy2(EXE, runner)
    if sha(runner) != meta['executable_sha256']:
        raise ValueError('scalar runner digest disagrees with start manifest')
    summary = []
    for bits in SIZES:
        shard = dest/f'bits-{bits}'
        result = shard/'manifest.json'
        old = json.loads(result.read_text()) if result.is_file() else {}
        if shard.exists() and old.get('status') != 'complete':
            # Retain interrupted readings. A new run must restart the full
            # shuffled stratum before its minima can enter the aggregate.
            backup = shard.with_name(f'{shard.name}-interrupted-{time.time_ns()}')
            shard.rename(backup)
            meta.setdefault('incomplete_shards', []).append(backup.name)
            old = {}
        if not old:
            # A paused boundary has no measurement child. The campaign owner
            # removes this marker only after other project work has finished.
            pause = dest/'pause-before-next-size'
            if pause.exists():
                gap = dict(before_bits=bits, start_utc=utc(), start_load_average=os.getloadavg())
                meta.setdefault('gaps_between_measurements', []).append(gap)
                meta.update(status='waiting_between_sizes', next_size=bits)
                write_manifest(dest, meta)
                while pause.exists():
                    time.sleep(5)
                inventory_file = dest/f'jobs-before-{bits}.json'
                gap.update(end_utc=utc(), end_load_average=os.getloadavg(),
                           intervening_project_jobs=json.loads(inventory_file.read_text()) if inventory_file.is_file() else None)
            meta.update(status='running', next_size=bits)
            command(meta, dest, [runner, 'bench', '--series', 'legacy', '--bits', bits, '--out', shard, '--seed', '20261127'])
            old = json.loads(result.read_text())
        if (old['status'] != 'complete' or old['bits'] != [bits] or
                old['executable_sha256'] != meta['executable_sha256'] or
                old.get('release_profile') != meta['release_profile'] or
                old.get('launcher_concurrent_project_jobs', old['concurrent_project_jobs']) != []):
            raise ValueError(f'incomplete or incompatible scalar shard {shard}')
        for key, expected in old['output_sha256'].items():
            if sha(shard/key) != expected:
                raise ValueError(f'changed result {shard/key}')
        for row in archive.read_csv(shard/'summary.csv'):
            for field in ('minimum_cpu_ns', 'minimum_cycles'):
                row[field] = int(row[field])
            summary.append(row)
        meta.setdefault('completed_shards', {})[str(bits)] = dict(
            sample_rows=old['sample_rows'], manifest_sha256=sha(result),
            load_at_start=old['start_load_average'], load_at_end=old['end_load_average'])
        # A finished size can be cited while subsequent sizes are still running.
        archive.write_csv(dest/'summary.csv', summary[0].keys(), summary)
        write_tables(dest, summary)
        if meta.get('pause_after') == bits and bits not in meta.get('pauses_reached', []):
            (dest/'pause-before-next-size').touch()
            meta.setdefault('pauses_reached', []).append(bits)
        write_manifest(dest, meta)


def selected_per_class(bits, cls, count):
    # Alternate signs. At 1024, 2048 and 4096 there are three of each sign.
    names = [f'{bits}-{cls}-{sign}-{i}.txt' for i in range(2) for sign in ('minus', 'plus')]
    return [CORPUS/'inputs'/name for name in names[:count]]


def threaded(dest, meta):
    rows = []
    for bits in (1024, 2048, 4096):
        for cls in archive.CLASSES:
            for path in selected_per_class(bits, cls, 3):
                raw = dest/(path.stem+'.csv')
                command(meta, dest, [EXE, 'thread-bench', '--series', 'legacy', '--file', path.relative_to(ROOT), '--expect', 'prime',
                                     '--threads', '1,2,3,4,7', '--reps', '1', '--seed', '20261127'], raw)
                batch = archive.read_csv(raw)
                expected = {(str(k), m) for k in (1, 2, 3, 4, 7) for m in ('ours-gated','ours-eager','mr7-neon')}
                if len(batch) != len(expected) or {(r['k'],r['method']) for r in batch} != expected:
                    raise ValueError(f'incomplete threaded file {raw}')
                for row in batch:
                    lanes = [int(s) for s in row['worker_cpu_ns'].split()]
                    rounds = 7 if row['method'] == 'mr7-neon' else {'phi8':3, 'phi4':4, 's7':7}[cls]
                    workers = int(row['k'])
                    gated_anchor = workers > 1 and row['method'] == 'ours-gated'
                    active_workers = min(workers, rounds - int(gated_anchor))
                    if (row['verdict'] != 'probable_prime' or int(row['rounds']) != rounds or
                            len(lanes) != active_workers or min(lanes) <= 0 or
                            max(lanes) + int(row['serial_cpu_ns']) != int(row['critical_path_ns'])):
                        raise ValueError(f'invalid measurements in {raw}: {row}')
                    rows.append(dict(**row, **{'class': cls}))
    archive.write_csv(dest/'decisions.csv', rows[0].keys(), rows)
    groups = defaultdict(list)
    for r in rows:
        groups[int(r['bits']),r['class'],int(r['k']),r['method']].append(r)
    summary = []
    for (bits, cls, k, method), group in sorted(groups.items()):
        if len(group) != 3:
            raise ValueError('missing prime in a threaded stratum')
        summary.append(dict(bits=bits, **{'class':cls}, k=k, method=method, primes=len(group),
                            **{'median_'+f: median(int(r[f]) for r in group) for f in
                               ('wall_ns','total_cpu_ns','serial_cpu_ns','critical_path_ns')}))
    archive.write_csv(dest/'summary.csv', summary[0].keys(), summary)
    with (dest/'tables.md').open('w') as stream:
        print('# Threaded CPU measurements under load\n', file=stream)
        print('Each cell gives median ideal-parallel latency / total process CPU in milliseconds '
              'over three certified primes. Each ideal latency is serial CPU plus the largest worker CPU. '
              'Raw wall time, individual worker CPU, serial CPU and load readings appear in decisions.csv.\n', file=stream)
        print(archive.GUARANTEES.split(' The GMP')[0]+'\n', file=stream)
        print('| Bits | Class | k | Short gated | Short eager | mr7-neon |',
              '|---:|---|---:|---:|---:|---:|', sep='\n', file=stream)
        by = defaultdict(dict)
        for r in summary:
            by[r['bits'],r['class'],r['k']][r['method']] = r
        for (bits, cls, k), group in by.items():
            cells = []
            for method in ('ours-gated','ours-eager','mr7-neon'):
                r = group[method]
                cells.append(f"{r['median_critical_path_ns']/1e6:.4f} / {r['median_total_cpu_ns']/1e6:.4f}")
            print(f'| {bits} | {cls} | {k} | ' + ' | '.join(cells) + ' |', file=stream)
    meta['rows'] = len(rows)
    loads = [float(r[f]) for r in rows for f in ('load_1m_before','load_1m_after')]
    meta['observed_load_1min'] = [min(loads), max(loads)]


def sampling(dest, meta):
    paths = [selected_per_class(bits, cls, 1)[0] for bits in SIZES for cls in archive.CLASSES]
    exe = ROOT/'target/release/examples/sampling_cost'
    meta['sampler_executable_sha256'] = sha(exe)
    draws = 10000
    output = dest/'histograms.csv'
    command(meta, dest, [exe, draws, *(p.relative_to(ROOT) for p in paths)], output)
    groups = defaultdict(dict)
    for r in archive.read_csv(output):
        key = int(r['bits']), r['class'], r['law'], r['operation']
        groups[key][int(r['ns'])] = (int(r['count']), int(r['evaluations_per_interval']))
    rows = []
    for (bits, cls, law, op), hist in sorted(groups.items()):
        sorted_hist = sorted(hist.items())
        count = sum(c*ev for c,ev in hist.values())
        if count != draws:
            raise ValueError('missing sampler evaluations')
        average = sum(ns*c for ns,(c,ev) in sorted_hist) / count
        # A batch reading estimates a mean across a set of prepared operands.
        midpoint = []
        if op != 'batch_symbol':
            targets = [(count-1)//2, count//2]
            prev = 0
            for ns,(c,ev) in sorted_hist:
                midpoint.extend(ns for i in targets if prev <= i < prev+c)
                prev += c
        rows.append(dict(bits=bits, **{'class':cls}, law=law, operation=op,
                         evaluations=count, mean_ns=average, median_ns=mean(midpoint) if midpoint else ''))
    if len(rows) != len(SIZES)*3*2*4:
        raise ValueError('missing sampler strata')
    archive.write_csv(dest/'summary.csv', rows[0].keys(), rows)
    with (dest/'tables.md').open('w') as stream:
        print('# Sampling and one-symbol costs\n', file=stream)
        print('Each cell uses 10,000 retained bases of the indicated law on one certified prime. '
              'Times are thread CPU microseconds. Retained-base intervals include production sampling '
              'and all rejection attempts. The individual symbol interval uses an already prepared candidate. '
              'The batch divides the CPU interval for 10,000 such evaluations by 10,000. '
              'Individual intervals include clock overhead, recorded separately. No decision is timed.\n', file=stream)
        print('| Bits | Class | Base law | Retained mean | Retained median | Symbol mean | Symbol median | Symbol batch mean | Clock pair mean |',
              '|---:|---|---|---:|---:|---:|---:|---:|---:|', sep='\n', file=stream)
        by = defaultdict(dict)
        for r in rows:
            by[r['bits'],r['class'],r['law']][r['operation']] = r
        for (bits, cls, law), grp in by.items():
            keys = [('retained','mean_ns'), ('retained','median_ns'), ('one_symbol','mean_ns'),
                    ('one_symbol','median_ns'), ('batch_symbol','mean_ns'), ('clock_pair','mean_ns')]
            print(f'| {bits} | {cls} | {law} | '+' | '.join(f'{grp[op][k]/1e3:.4f}' for op,k in keys)+' |', file=stream)
    meta.update(draws_per_stratum=draws, total_retained_bases=draws*len(paths)*2)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('mode', choices=('single','threads','sampling'))
    parser.add_argument('--out', type=Path)
    parser.add_argument('--pause-after', type=int, choices=SIZES[:-1],
                        help='pause a scalar campaign after this complete size. Remove '
                             'pause-before-next-size in its output directory to continue')
    options = parser.parse_args()
    mode = options.mode
    if options.pause_after is not None and mode != 'single':
        parser.error('--pause-after applies to the scalar campaign')
    dest = options.out or BENCH/'results-2b1'/mode
    dest.mkdir(parents=True, exist_ok=True)
    manifest = dest/'manifest.json'
    if mode == 'single' and inventory()['launcher_concurrent_project_jobs'] != []:
        raise ValueError('the scalar campaign needs an empty inventory of launcher-controlled workloads')
    if manifest.exists():
        meta = json.loads(manifest.read_text())
        if mode != 'single' or meta['status'] == 'complete':
            raise ValueError('output directory already contains a run; choose a fresh directory')
    else:
        meta = dict(mode=mode, status='running', start_utc=utc(), start_load_average=os.getloadavg(),
                    **release_build(EXE),
                    **inventory(), launcher=sys.argv, pause_after=options.pause_after, executable_sha256=sha(EXE), commands=[],
                    corpus_manifest_sha256=sha(CORPUS/'manifest.csv'), source_sha256=snapshot(dest))
    write_manifest(dest, meta)
    try:
        {'single':scalar, 'threads':threaded, 'sampling':sampling}[mode](dest, meta)
    except Exception as error:
        meta.update(status='interrupted', error=str(error), last_update_utc=utc())
        write_manifest(dest, meta)
        raise
    meta.update(status='complete', end_utc=utc(), end_load_average=os.getloadavg())
    meta['output_sha256'] = {p.name:sha(p) for p in dest.iterdir() if p.is_file() and p != manifest}
    write_manifest(dest, meta)


if __name__ == '__main__':
    main()
