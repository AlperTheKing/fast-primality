"""Index disjoint benchmark campaigns for one release, preserving each run's raw records."""
import csv
from collections import defaultdict
import hashlib
import json
import os
from pathlib import Path
import sys
from statistics import median

SIZES = {1024,2048,4096,8192,16384}


def digest(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def check_raw(path, meta):
    cells = {(c,m) for c in meta['classes'] for m in meta['methods']}
    slots = {}
    pairs = defaultdict(set)
    times = defaultdict(list)
    stage_times = defaultdict(list)

    def require(condition, msg):
        if not condition:
            raise ValueError(f'{path}: {msg}')

    def read(name):
        with (path/name).open() as stream:
            return list(csv.DictReader(stream))

    for r in read('samples.csv'):
        b, rep, pos = (int(r[k]) for k in ('bits','block','position'))
        c,m = r['class'],r['method']
        cpu,n = int(r['cpu_ns']),int(r['rounds_run'])
        key = b,rep,pos
        require(b in meta['bits'] and 1 <= rep <= meta['blocks_per_size'] and 1 <= pos <= len(cells),
                'invalid block position')
        require(key not in slots and (c,m) in cells and (c,m) not in pairs[b,rep], 'duplicate or unexpected cell')
        require(cpu >= 0 and n >= 0, 'negative sample count or duration')
        require(m not in ('flint','gmp24','gmp31') or n == 0, 'opaque native call reports internal rounds')
        require(r['verdict'] in ('prime','probable_prime','composite') and
                (r['verdict']=='composite') == (c=='semiprime'), 'verdict disagrees with certificate')
        branch = {'phi8':'Phi8','phi4':'Phi4','s7':'S7','semiprime':'Phi4'}[c] if m.startswith('ours-') else m
        require(r['branch'] == branch, 'unexpected branch on certified input')
        rounds = {'Phi8':3,'Phi4':4,'S7':7,'mr7':7}.get(branch)
        if rounds is not None:
            require((1 <= n <= rounds) if c == 'semiprime' else (n == rounds), 'unexpected round count')
        pairs[b,rep].add((c,m))
        slots[key] = c,m,n,set()
        times[b,c,m].append(cpu)
    for b in meta['bits']:
        for rep in range(1,meta['blocks_per_size']+1):
            require(pairs[b,rep] == cells, 'incomplete block')
    require(len(slots) == meta['sample_rows'], 'sample count disagrees with manifest')

    for r in read('rounds.csv'):
        b,rep,pos,i = (int(r[k]) for k in ('bits','block','position','round'))
        require((b,rep,pos) in slots, 'round refers to missing sample')
        c,m,n,seen = slots[b,rep,pos]
        require((c,m) == (r['class'],r['method']) and 1 <= i <= n and i not in seen, 'invalid round identity')
        sample,power,total = (int(r[k]) for k in ('sample_cpu_ns','pow_cpu_ns','round_cpu_ns'))
        require(min(sample,power,total) >= 0 and sample + power <= total, 'inconsistent stage durations')
        seen.add(i)
        stage_times[b,c,m,i].append((sample,power,total))
    require(all(seen == set(range(1,n+1)) for _,_,n,seen in slots.values()), 'missing explicit round')
    require(sum(len(v) for v in stage_times.values()) == meta['round_rows'], 'round count disagrees with manifest')

    checked = set()
    for r in read('summary.csv'):
        key = int(r['bits']),r['class'],r['method']
        require(key in times and key not in checked, 'duplicate or missing decision summary')
        checked.add(key)
        values = times[key]
        require(r['guarantee'] == meta['guarantees'][key[2]], 'decision guarantee label mismatch')
        require((int(r['count']),float(r['minimum_cpu_ns']),float(r['median_cpu_ns'])) ==
                (len(values),min(values),median(values)), 'decision summary disagrees with raw times')
    require(checked == times.keys(), 'incomplete decision summary')

    checked = set()
    for r in read('round_summary.csv'):
        key = int(r['bits']),r['class'],r['method'],int(r['round'])
        require(key in stage_times and key not in checked, 'duplicate or missing stage summary')
        checked.add(key)
        values = stage_times[key]
        require(int(r['count']) == len(values), 'stage count disagrees with raw times')
        for stage, column in zip(('sample','pow','round'),zip(*values)):
            require((float(r[f'minimum_{stage}_cpu_ns']), float(r[f'median_{stage}_cpu_ns'])) ==
                    (min(column),median(column)), 'stage summary disagrees with raw times')
    require(checked == stage_times.keys(), 'incomplete stage summary')


def run(dest, runs):
    rows = []
    round_rows = []
    indexed = []
    hashes = {}
    certs = {}
    heading = None
    seed_overrides = {}
    provenance_overrides = {}
    bits = set()
    reference = None
    for p in sorted(runs, key=lambda r: min(json.loads((r/'manifest.json').read_text())['bits'])):
        manifest = p/'manifest.json'
        m = json.loads(manifest.read_text())
        overlap = bits.intersection(m['bits'])
        if m['status'] != 'complete' or overlap:
            raise ValueError(f'incomplete or overlapping input bands: {p}')
        for name, expected in m['output_sha256'].items():
            if digest(p/name) != expected:
                raise ValueError(f'output digest mismatch: {p/name}')
        check_raw(p,m)
        shared = {k:m[k] for k in ('binary_sha256','compiler','libraries','host','classes','methods',
                                    'blocks_per_size','schedule','shuffle_algorithm','fixture_seed',
                                    'witness_source','guarantees','thread_cpu_units')}
        if reference is None:
            reference = shared
        if shared != reference:
            raise ValueError('inconsistent executable or measurement configuration')
        for field, catalog in [('fixture_sha256',hashes),('certificate_sha256',certs)]:
            for key, value in m[field].items():
                if key in catalog and catalog[key] != value:
                    raise ValueError(f'certificate or integer changed between runs: {key}')
                catalog[key] = value
        bits.update(m['bits'])
        seed_overrides.update(m.get('fixture_seed_overrides', {}))
        provenance_overrides.update(m.get('fixture_provenance_overrides', {}))
        rel = os.path.relpath(p,dest)
        indexed.append({**{k:m[k] for k in ('bits','shuffle_seed','start_utc','end_utc',
                                              'start_load_average_1_5_15_minutes','end_load_average_1_5_15_minutes',
                                              'sample_rows','round_rows')},
                        'manifest':f'{rel}/manifest.json','manifest_sha256':digest(manifest),
                        'raw_samples':f'{rel}/samples.csv','raw_rounds':f'{rel}/rounds.csv',
                        'round_summary':f'{rel}/round_summary.csv'})
        with (p/'summary.csv').open() as stream:
            rows.extend(csv.DictReader(stream))
        with (p/'round_summary.csv').open() as stream:
            round_rows.extend(csv.DictReader(stream))
        if heading is None:
            heading = (p/'tables.md').read_text().split('| Bits |',1)[0]
            root = Path(__file__).resolve().parent.parent
            for proof in (root/'REVIEW_bias.md', root/'evidence/bias_review.md'):
                heading = heading.replace(f'({os.path.relpath(proof,p)})', f'({os.path.relpath(proof,dest)})')
    if bits != SIZES or len(rows) != 120:
        raise ValueError('expected 20 inputs and six policies')
    dest.mkdir()
    for name, data in [('summary.csv',rows), ('round_summary.csv',round_rows)]:
        with (dest/name).open('w',newline='') as stream:
            writer = csv.DictWriter(stream,fieldnames=list(data[0]))
            writer.writeheader()
            writer.writerows(data)
    with (dest/'tables.md').open('w') as stream:
        stream.write(heading)
        stream.write('The five sizes were measured in two runs of the same release binary. '
                     'Each run restarted the deterministic order generator.\n\n')
        stream.write('| Bits | Input | Ours short | Ours wide | mr7 | gmp24 | gmp31 | flint |\n')
        stream.write('|---:|---|---:|---:|---:|---:|---:|---:|\n')
        lookup = {(int(r['bits']),r['class'],r['method']):r for r in rows}
        for b in sorted(bits):
            for c in reference['classes']:
                cells = []
                for m in reference['methods']:
                    r = lookup[b,c,m]
                    cells.append(f"{float(r['minimum_cpu_ns'])/1e6:.3f} / {float(r['median_cpu_ns'])/1e6:.3f}")
                print('|',b,'|',c,'|',' | '.join(cells),'|',file=stream)
    index={**reference, 'indexer_sha256':digest(Path(__file__)), 'bits': sorted(bits), 'fixture_sha256':hashes,'certificate_sha256':certs,
           'fixture_seed_overrides':seed_overrides, 'fixture_provenance_overrides':provenance_overrides,
           'raw_checks':'all block positions and input/method cells, verdicts, duration inequalities, round indices, native opacity, and decision/stage minima and medians independently checked',
           'runs':indexed, 'samples':sum(r['sample_rows'] for r in indexed),
           'explicit_rounds':sum(r['round_rows'] for r in indexed),
           'output_sha256':{n:digest(dest/n) for n in ('summary.csv','round_summary.csv','tables.md')}}
    host_report = Path(__file__).resolve().parent.parent/'evidence/host.txt'
    if host_report.is_file():
        index['host_record'] = {'file':os.path.relpath(host_report,dest), 'sha256':digest(host_report),
                                'versions_and_hardware':host_report.read_text().splitlines()}
    (dest/'manifest.json').write_text(json.dumps(index,indent=2)+'\n')


if __name__ == '__main__':
    if len(sys.argv) < 3:
        raise SystemExit('python3 -B bench/index.py DEST RUN [RUN ...]')
    run(Path(sys.argv[1]), [Path(p) for p in sys.argv[2:]])
