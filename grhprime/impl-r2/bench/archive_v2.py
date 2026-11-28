"""Verify the timing corpus, archive run provenance and reduce complete v2 campaigns."""
import csv
from collections import defaultdict
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
from statistics import mean, median
import subprocess
import sys
from campaign_files import inventory, release_build, snapshot

BENCH = Path(__file__).resolve().parent
ROOT = BENCH.parent
CORPUS = BENCH / 'corpus'
DECISIONS = ('ours-short', 'ours-wide', 'ours-short-ref', 'mr7', 'mr7-neon', 'gmp24', 'gmp31', 'flint')
UNITS = ('unit-mpz-wide', 'unit-mpz-base2', 'unit-neon-wide', 'unit-neon-short', 'unit-ref-short')
METHODS = (*DECISIONS, *UNITS)
GUARANTEES = ('Worst-case false-pass bounds on a fixed composite: ours-short and ours-short-ref '
              'use GRH and give 6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4), or '
              '6.15243506890e-5 (Phi8). Ours-wide, mr7 and mr7-neon give 1/16384 '
              'unconditionally. The GMP and FLINT columns have no proven numeric bound. '
              'The five unit columns measure arithmetic and have no verdict.')


FINAL_DECISIONS = ('ours-short', 'ours-wide', 'sqft3', 'rqft', 'best', 'mr7', 'mr7-neon',
                   'gmp24', 'gmp31', 'flint')
FINAL_GUARANTEES = ('The short bounds under GRH are 6.15243506890e-5 for Phi8, '
                    '6.12169926379e-5 for Phi4 and 6.10749012242e-5 for S7. '
                    'Ours-wide, mr7 and mr7-neon give 1/16384. SQFT3 gives 16/331776 '
                    '(unrefereed) and RQFT plus one strong round gives 1/30840 (refereed). '
                    'Best inherits its selected procedure’s bound. GMP and FLINT have no '
                    'proven numerical bound. Units measure a single power.')
ROUND_ROOT = ROOT/'bench/results-2b2'


def columns(series):
    if series == 'legacy':
        return METHODS
    if series == 'calibration':
        return ('ours-short', 'sqft3')
    if series == 'final':
        return (*FINAL_DECISIONS, *UNITS)
    raise ValueError('unrecognized measurement series')


def applicable(bits, methods=METHODS):
    return tuple(m for m in methods if bits <= 4096 or m != 'ours-short-ref')


CLASSES = ('phi8', 'phi4', 's7')
PRIMES_PER_CLASS = {512: 2, 768: 2, 1024: 6, 1536: 2, 2048: 6, 3072: 2,
                    4096: 6, 8192: 4, 16384: 2}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def require(condition, message):
    if not condition:
        raise ValueError(message)


def utc():
    return datetime.now(timezone.utc).isoformat()


def read_csv(path, delimiter=','):
    with path.open(newline='') as stream:
        return list(csv.DictReader(stream, delimiter=delimiter))


def write_csv(path, fields, rows, delimiter=','):
    with path.open('w', newline='') as stream:
        writer = csv.DictWriter(stream, fields, delimiter=delimiter, lineterminator='\n')
        writer.writeheader()
        writer.writerows(rows)


def write_meta(dest, meta):
    (dest / 'manifest.json').write_text(json.dumps(meta, indent=2) + '\n')


def start(dest, selected, reps, seed, executable, profile, opt, flags, rustc, debug,
          cflags, gmp, flint, series="legacy"):
    sizes = [int(bit) for bit in selected.split(',')]
    blocks = {bit: int(reps) or (32 if bit <= 2048 else 16) for bit in sizes}
    with (dest / 'verification.txt').open('w') as stream:
        subprocess.run([sys.executable, '-B', CORPUS / 'verify.py', '--bits', selected],
                       stdout=stream, check=True)
    inputs = [row for row in read_csv(CORPUS / 'manifest.csv') if int(row['bits']) in sizes]
    for bit in sizes:
        subset = [r for r in inputs if int(r['bits']) == bit]
        expected = PRIMES_PER_CLASS[bit] // 2
        for cls in CLASSES:
            for sign in (-1, 1):
                count = sum(r['kind'] == 'prime' and r['class'] == cls and
                            int(r['jacobi5']) == sign for r in subset)
                require(count == expected, f'{bit} {cls} {sign:+} expected {expected} primes, got {count}')
        require(sum(r['kind'] == 'composite' for r in subset) == 2, f'{bit} missing composites')
    if series == 'calibration':
        inputs = [r for r in inputs if r['kind'] == 'prime']
    schedule_inputs = [dict(file=r['file'], bits=r['bits'], **{'class': r['class']},
                            symbol5=r['jacobi5'], kind=r['kind']) for r in inputs]
    require(len({r['file'] for r in inputs}) == len(inputs), 'duplicate input files')
    write_csv(dest / 'inputs.tsv', ('file','bits','class','symbol5','kind'), schedule_inputs, '\t')
    for r in inputs:
        require(sha(CORPUS / r['file']) == r['sha256'], f'input digest mismatch: {r["file"]}')
    record = ROUND_ROOT/'build'/('calibration.json' if series == 'calibration' else 'final.json')
    extra = [BENCH/'campaign_2b2.py', BENCH/'process_snapshot.py', ROUND_ROOT/'single/dispatch.csv']
    build_files = [record] if record.is_file() else []
    digests = (snapshot(dest) if series == 'legacy'
               else snapshot(dest, extra, build_files))
    meta = dict(protocol_version=2, **inventory(), status='started', start_utc=utc(),
                start_load_average=os.getloadavg(), bits=sizes, blocks_per_size=blocks,
                shuffle_seed=int(seed), series=series, methods=columns(series),
                order='One visit per applicable (input,method) in each shuffled block. '
                      'Offsets are shuffled in groups of 16 blocks.',
                clocks='thread CPU nanoseconds and process cycles/instructions, one thread',
                witnesses='Fresh OS randomness. The order seed controls scheduling only.',
                inputs=inputs, certificate_sha256={r['certificate']: sha(CORPUS / r['certificate'])
                                                   for r in inputs},
                build=dict(profile=profile, opt_level=opt, rustflags=flags, rustc=rustc,
                           debug=debug, cflags=cflags, gmp=gmp, flint=flint),
                host=dict(system=platform.system(), release=platform.release(),
                          arch=platform.machine(), macos=platform.mac_ver()[0]),
                executable_sha256=sha(Path(executable)),
                source_sha256=digests, guarantees=(GUARANTEES if series == 'legacy' else FINAL_GUARANTEES),
                command=[os.path.relpath(executable, ROOT), 'bench', '--bits', selected, '--out',
                         str(dest), '--seed', seed, '--series', series] + (['--reps', reps] if int(reps) else []),
                notes={'gmp31': 'Its seven extra bases are fixed by N. No proven per-input bound.',
                       'gmp24': 'No proven per-input bound.', 'flint': 'No proven per-input bound.',
                       'mr7': 'Seven independent uniform wide bases. False-pass bound 4^-7 in the random-bit model.'})
    if series == 'legacy':
        record = ROOT/'bench/results-2b1/build/manifest.json'
    if record.is_file() and json.loads(record.read_text())['executable_sha256'] == meta['executable_sha256']:
        meta.update(release_build(Path(executable), record))
    meta['setup_sha256'] = {name: sha(dest / name) for name in ('inputs.tsv', 'verification.txt')}
    write_meta(dest, meta)


def validate_samples(samples, meta):
    inputs = {r['file']: r for r in meta['inputs']}
    blocks = {int(bits): count for bits, count in meta['blocks_per_size'].items()}
    groups, jobs, offsets = defaultdict(list), defaultdict(dict), defaultdict(set)
    for row in samples:
        name, method = row['file'], row['method']
        r = inputs[name]
        bits, block, pos, offset = (int(row[f]) for f in ('bits','block','position','offset_bytes'))
        require((bits, row['class'], int(row['symbol5']), row['kind']) ==
                (int(r['bits']), r['class'], int(r['jacobi5']), r['kind']), f'input metadata: {name}')
        require(1 <= block <= blocks[bits] and pos > 0, f'bad block/position: {row}')
        require(0 <= offset <= 16384 and offset % 64 == 0, f'invalid offset: {offset}')
        require(pos not in jobs[bits, block], f'duplicate position: {row}')
        jobs[bits, block][pos] = (name, method)
        offsets[bits, block].add(offset)
        for metric in ('cpu_ns', 'cycles', 'instructions'):
            value = int(row[metric + '_after']) - int(row[metric + '_before'])
            require(value == int(row[metric]) and value > 0, f'invalid {metric} in {row}')
        if method in (*DECISIONS, *FINAL_DECISIONS):
            expected = ('composite',) if r['kind'] == 'composite' else ('prime','probable_prime')
            require(row['verdict'] in expected, f'wrong decision on {name}: {row["verdict"]}')
        else:
            require(row['verdict'] == 'residue_ok' and row['branch'] == 'unit',
                    f'unchecked power on {name}: {method}')
        groups[name,method].append(row)
    for bits in blocks:
        expected = {(r['file'], m) for r in inputs.values() if int(r['bits']) == bits
                    for m in applicable(bits, meta['methods'])}
        offset_seq = []
        for block in range(1, blocks[bits]+1):
            slots = jobs[bits,block]
            require(set(slots) == set(range(1,len(expected)+1)) and set(slots.values()) == expected,
                    f'incomplete {bits}-bit block {block}')
            require(len(offsets[bits,block]) == 1, f'mixed stack offsets in block {block}')
            offset_seq.append(next(iter(offsets[bits,block])))
        first = set(offset_seq[:16])
        require(len(first) == 16, f'fewer than 16 distinct offsets at {bits} bits')
        for index in range(0, len(offset_seq), 16):
            window = offset_seq[index:index+16]
            require(len(window) == len(set(window)) and set(window) <= first,
                    f'incomplete offset rotation at {bits} bits, block {index+1}')
    return groups


def check_rounds(dest, groups):
    visits = {(r['file'], r['method'], r['block']): r for rows in groups.values() for r in rows
              if r['method'] in (*DECISIONS[:5], 'best', 'sqft3', 'rqft')}
    seen, timings = defaultdict(set), defaultdict(list)
    with (dest / 'rounds.csv').open(newline='') as stream:
        for row in csv.DictReader(stream):
            key = (row['file'], row['method'], row['block'])
            visit = visits[key]
            require(all(row[f] == visit[f] for f in ('position','bits','class','offset_bytes')),
                    f'round belongs to another decision: {key}')
            index = int(row['round'])
            require(index not in seen[key], f'duplicate round: {key}')
            seen[key].add(index)
            times = [int(row[f]) for f in ('sample_cpu_ns','pow_cpu_ns','round_cpu_ns')]
            require(all(t >= 0 for t in times) and
                    (visit['method'] not in DECISIONS[:5] or times[1] > 0), f'invalid round: {key}')
            timings[key[0], key[1], index].append(times)
    for key, row in visits.items():
        require(seen[key] == set(range(1, int(row['rounds_run'])+1)), f'incomplete rounds: {key}')
    fields = ('sample_cpu_ns','pow_cpu_ns','round_cpu_ns')
    rows = []
    for (name, method, index), values in sorted(timings.items()):
        row = dict(file=name, method=method, round=index, count=len(values))
        for field, data in zip(fields,zip(*values)):
            row['minimum_' + field], row['median_' + field] = min(data), median(data)
        rows.append(row)
    write_csv(dest / 'round_summary.csv', rows[0].keys(), rows)


def summarize(dest, groups):
    summary, offset_rows = [], []
    for (name, method), rows in sorted(groups.items()):
        first = rows[0]
        info = {k: first[k] for k in ('file','bits','class','symbol5','kind','method')}
        placements = defaultdict(list)
        for r in rows:
            placements[int(r['offset_bytes'])].append(r)
        by_offset = []
        for offset, values in sorted(placements.items()):
            by_offset.append(dict(**info, offset_bytes=offset, count=len(values),
                                  minimum_cpu_ns=min(int(r['cpu_ns']) for r in values),
                                  minimum_cycles=min(int(r['cycles']) for r in values),
                                  median_instructions=median(int(r['instructions']) for r in values)))
        offset_rows.extend(by_offset)
        row = dict(**info, count=len(rows), offset_count=len(placements),
                   minimum_cpu_ns=min(x['minimum_cpu_ns'] for x in by_offset),
                   median_cpu_ns=median(int(r['cpu_ns']) for r in rows),
                   minimum_cycles=min(x['minimum_cycles'] for x in by_offset),
                   median_instructions=median(int(r['instructions']) for r in rows),
                   median_offset_min_cpu_ns=median(x['minimum_cpu_ns'] for x in by_offset),
                   median_offset_min_cycles=median(x['minimum_cycles'] for x in by_offset))
        summary.append(row)
    minima = {(r['file'], r['method']): r['minimum_cycles'] for r in summary}
    for r in summary:
        if (r['file'], 'mr7') in minima:
            r['cycles_over_mr7'] = r['minimum_cycles'] / minima[r['file'],'mr7']
            r['cycles_over_unit_wide'] = r['minimum_cycles'] / minima[r['file'],'unit-mpz-wide']
    write_csv(dest / 'summary.csv', summary[0].keys(), summary)
    write_csv(dest / 'offsets.csv', offset_rows[0].keys(), offset_rows)
    return summary


def class_means(rows, methods=METHODS):
    by = defaultdict(dict)
    for r in rows:
        cls = r['class'] if r['kind'] == 'prime' else 'composite'
        key = (int(r['bits']), cls, r['file'])
        by[key][r['method']] = r
    means = []
    for bits, cls in sorted({(b,c) for b,c,_ in by}):
        inputs = [data for (b,c,_),data in by.items() if (b,c) == (bits,cls)]
        for sign in ('all',) if cls == 'composite' else ('all', '-1', '1'):
            cohort = [data for data in inputs if sign == 'all' or
                      int(data['mr7']['symbol5']) == int(sign)]
            for method in applicable(bits, methods) if sign == 'all' else ('gmp24','gmp31'):
                cycles = mean(d[method]['minimum_cycles'] for d in cohort)
                means.append(dict(bits=bits, **{'class': cls}, symbol5=sign, method=method,
                                  inputs=len(cohort),
                                  mean_minimum_cpu_ns=mean(d[method]['minimum_cpu_ns'] for d in cohort),
                                  mean_minimum_cycles=cycles,
                                  cycles_over_unit_wide=cycles / mean(d['unit-mpz-wide']['minimum_cycles']
                                                                       for d in cohort),
                                  cycles_over_mr7=cycles / mean(d['mr7']['minimum_cycles']
                                                                for d in cohort)))
    return means


def tables(dest, means, methods=METHODS, guarantees=GUARANTEES):
    path = dest / 'tables.md'
    with path.open('w') as stream:
        def line(s=''):
            print(s, file=stream)
        line('# Single-thread timings on the certified corpus')
        line()
        line('Each input has equal weight in its class. Cycle ratios divide the class means of the '
             'per-input minima. Each unit uses exponent (N−1)/2.')
        if 'ours-short-ref' in methods:
            line('The reference decision series ends at 4096 bits.')
        for title, field, divisor in (
                ('Mean minimum thread CPU time (ms)', 'mean_minimum_cpu_ns', 1e6),
                ('Mean minimum cycles (millions)', 'mean_minimum_cycles', 1e6),
                ('Ratio to the wide unit, from cycles', 'cycles_over_unit_wide', 1)):
            line()
            line('## ' + title)
            line()
            line(guarantees)
            line()
            line('| Bits | Class | Inputs | ' + ' | '.join(methods) + ' |')
            line('|---:|---|---:|' + '---:|' * len(methods))
            data = defaultdict(dict)
            for r in means:
                if r['symbol5'] == 'all':
                    data[r['bits'],r['class'],r['inputs']][r['method']] = r[field] / divisor
            for (bits, cls, count), values in data.items():
                line(f'| {bits} | {cls} | {count} | ' +
                     ' | '.join((f'{values[m]:.4f}' if m in values else '—') for m in methods) + ' |')
        line()
        line('## GMP by symbol (5/N)')
        line()
        line('Both GMP columns have no proven numeric bound. The wide GMP unit measures one power.')
        line()
        line('| Bits | Class | (5/N) | Primes | Method | Mean min ms | Mean min Mcycles | Cycles / wide unit |')
        line('|---:|---|---:|---:|---|---:|---:|---:|')
        for r in means:
            if r['symbol5'] != 'all':
                line('| {bits} | {class} | {symbol5} | {inputs} | {method} | '.format(**r) +
                     f'{r["mean_minimum_cpu_ns"]/1e6:.4f} | {r["mean_minimum_cycles"]/1e6:.4f} | '
                     f'{r["cycles_over_unit_wide"]:.4f} |')
        line()
        line('Per-input minima, medians and counts appear in [summary.csv](summary.csv).')
        if (dest / 'samples.csv').is_file():
            line('Raw observations and offset summaries appear in [samples.csv](samples.csv) and [offsets.csv](offsets.csv).')
        else:
            line('The bits-* directories hold raw observations and offset summaries for each size.')


def dividends(dest, summary):
    fields = ['bits', 'primes', 'mpz_over_neon_wide', 'neon_wide_over_neon_short',
              'ours_wide_over_ours_short']
    rows = []
    for bits in sorted({int(r['bits']) for r in summary}):
        by_method = defaultdict(list)
        for row in summary:
            if row['kind'] == 'prime' and int(row['bits']) == bits:
                by_method[row['method']].append(row['minimum_cycles'])
        def ratio(a, b):
            return mean(by_method[a]) / mean(by_method[b])
        rows.append(dict(zip(fields, (bits, len(by_method['mr7']),
                                      ratio('unit-mpz-wide', 'unit-neon-wide'),
                                      ratio('unit-neon-wide', 'unit-neon-short'),
                                      ratio('ours-wide', 'ours-short')))))
    write_csv(dest / 'dividends.csv', fields, rows)
    with (dest / 'tables.md').open('a') as stream:
        print('\n## Dividends from cycles on certified primes\n', file=stream)
        print('Each ratio divides the means of the per-prime minimum cycles in the same size. '
              'The first two ratios compare arithmetic units. The decision ratio compares '
              'unconditional 1/16384 wide bound with the GRH short bounds of '
              '6.10749012242e-5 (S7), 6.12169926379e-5 (Phi4) and 6.15243506890e-5 (Phi8).\n', file=stream)
        print('| Bits | Primes | GMP wide / Neon wide | Neon wide / Neon short | Ours wide / ours short |',
              '|---:|---:|---:|---:|---:|', sep='\n', file=stream)
        for row in rows:
            print('| {bits} | {primes} | {mpz_over_neon_wide:.4f} | {neon_wide_over_neon_short:.4f} '
                  '| {ours_wide_over_ours_short:.4f} |'.format(**row), file=stream)


def finish(dest):
    meta = json.loads((dest / 'manifest.json').read_text())
    for r in meta['inputs']:
        require(sha(CORPUS / r['file']) == r['sha256'] and
                sha(CORPUS / r['certificate']) == meta['certificate_sha256'][r['certificate']],
                f'input or certificate changed during campaign: {r["file"]}')
    for name, digest in meta['setup_sha256'].items():
        require(sha(dest / name) == digest, f'run setup changed: {name}')
    samples = read_csv(dest / 'samples.csv')
    groups = validate_samples(samples, meta)
    check_rounds(dest, groups)
    summary = summarize(dest, groups)
    if meta.get('series') != 'calibration':
        means = class_means(summary, meta['methods'])
        write_csv(dest / 'class_means.csv', means[0].keys(), means)
        tables(dest, means, meta['methods'], meta['guarantees'])
        dividends(dest, summary)
    meta.update(status='complete', end_utc=utc(), end_load_average=os.getloadavg(),
                sample_rows=len(samples), offsets_bytes=sorted({int(r['offset_bytes']) for r in samples}))
    meta['output_sha256'] = {p.name: sha(p) for p in sorted(dest.iterdir())
                             if p.is_file() and p.name != 'manifest.json'}
    write_meta(dest, meta)


if __name__ == '__main__':
    action, destination, *params = sys.argv[1:]
    {'start': start, 'finish': finish}[action](Path(destination), *params)
