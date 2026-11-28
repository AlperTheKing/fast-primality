"""Trace the aggregate scalar tables back to counter differences in all nine raw shards."""
from collections import defaultdict
import csv
import hashlib
import json
from pathlib import Path
from statistics import mean, median

dest = Path(__file__).resolve().parent / 'single'
manifest = json.loads((dest/'manifest.json').read_text())
assert manifest['status'] == 'complete'
assert manifest['release_profile'] == {'opt-level': 3, 'lto': 'thin', 'codegen-units': 1}


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def rows(path):
    with path.open() as stream:
        yield from csv.DictReader(stream)


def same(value, reference):
    assert abs(float(value)-reference) <= 1e-12 * max(1, abs(reference)), (value, reference)


def check_hashes(directory, hashes):
    for name, expected in hashes.items():
        assert sha(directory/name) == expected, name


def check_inventory(meta):
    assert meta['launcher_concurrent_project_jobs'] == []
    assert meta['concurrent_project_jobs'] == meta['independent_project_jobs']
    assert meta['build_manifest_sha256'] == sha(dest.parent/'build/manifest.json')
    if 'as_recorded_manifest' in meta:
        archived = dest.parent / meta['as_recorded_manifest']
        assert sha(archived) == meta['as_recorded_manifest_sha256']
        evidence = meta['sibling_activity_evidence']
        assert sha(dest.parents[2] / evidence['ledger']) == evidence['ledger_sha256']
        assert not evidence['observations_extend_past_snapshot']


check_inventory(manifest)
check_hashes(dest, manifest['output_sha256'])
summary = {(r['file'], r['method']): r for r in rows(dest/'summary.csv')}
assert set(map(int, manifest['completed_shards'])) == {512,768,1024,1536,2048,3072,4096,8192,16384}
seen = set()
samples = 0
by_class = defaultdict(list)
by_size = defaultdict(list)
for bits, shard in manifest['completed_shards'].items():
    directory = dest/f'bits-{bits}'
    assert sha(directory/'manifest.json') == shard['manifest_sha256']
    meta = json.loads((directory/'manifest.json').read_text())
    assert meta['executable_sha256'] == manifest['executable_sha256']
    assert meta['release_profile'] == manifest['release_profile']
    check_inventory(meta)
    check_hashes(directory, meta['output_sha256'])
    check_hashes(directory/'scripts', meta['source_sha256'])
    groups = defaultdict(lambda: defaultdict(list))
    count = 0
    for r in rows(directory/'samples.csv'):
        values = tuple(int(r[m+'_after']) - int(r[m+'_before']) for m in ('cpu_ns','cycles'))
        assert values == (int(r['cpu_ns']), int(r['cycles'])) and min(values) > 0
        groups[r['file'], r['method']][int(r['offset_bytes'])].append(values)
        count += 1
    assert count == meta['sample_rows']
    samples += count
    for key, offsets in groups.items():
        assert len(offsets) == 16 and key not in seen
        seen.add(key)
        r = summary[key]
        minima = []
        for idx, name in enumerate(('cpu_ns','cycles')):
            lows = [min(v[idx] for v in visits) for visits in offsets.values()]
            assert min(lows) == int(r['minimum_'+name])
            same(r['median_offset_min_'+name], median(lows))
            minima.append(min(lows))
        cls = r['class'] if r['kind'] == 'prime' else 'composite'
        by_class[bits,cls,'all',r['method']].append(minima)
        if cls != 'composite':
            by_class[bits,cls,r['symbol5'],r['method']].append(minima)
            by_size[bits,r['method']].append(minima[1])
assert seen == summary.keys()
class_rows = 0
for r in rows(dest/'class_means.csv'):
    cohort = (r['bits'], r['class'], r['symbol5'])
    values = by_class[*cohort,r['method']]
    assert len(values) == int(r['inputs'])
    cpu, cycles = map(mean,zip(*values))
    same(r['mean_minimum_cpu_ns'],cpu)
    same(r['mean_minimum_cycles'],cycles)
    same(r['cycles_over_unit_wide'],cycles/mean(v[1] for v in by_class[*cohort,'unit-mpz-wide']))
    same(r['cycles_over_mr7'],cycles/mean(v[1] for v in by_class[*cohort,'mr7']))
    class_rows += 1
for r in rows(dest/'dividends.csv'):
    bits = r['bits']
    for field, a, b in [('mpz_over_neon_wide','unit-mpz-wide','unit-neon-wide'),
                        ('neon_wide_over_neon_short','unit-neon-wide','unit-neon-short'),
                        ('ours_wide_over_ours_short','ours-wide','ours-short')]:
        assert len(by_size[bits,a]) == len(by_size[bits,b]) == int(r['primes'])
        same(r[field],mean(by_size[bits,a])/mean(by_size[bits,b]))
print(f'{samples:,} raw readings, {len(seen):,} per-input summaries, {class_rows:,} class/sign rows, '
      '27 dividends and all archived shard digests verified.')
