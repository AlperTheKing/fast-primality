"""Verify inputs, record run provenance, and reduce complete interleaved blocks."""
import csv
from collections import defaultdict
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path
import platform
import statistics
import subprocess
import sys

HERE = Path(__file__).resolve().parent
CLASSES = ('phi8', 'phi4', 's7', 'semiprime')
METHODS = ('ours-short', 'ours-wide', 'mr7', 'gmp24', 'gmp31', 'flint')
GUARANTEES = {
    'ours-short': 'GRH-conditional fixed-composite false-pass bound at most 0.000067759165; see REVIEW_bias.md and evidence/bias_review.md',
    'ours-wide': 'unconditional composite false-pass bound at most 0.000064',
    'mr7': 'unconditional composite false-pass bound at most 1/16384',
    'gmp24': 'no per-fixed-composite bound assigned to the native library policy',
    'gmp31': 'no per-fixed-composite bound assigned to the native library policy',
    'flint': 'no per-fixed-composite bound assigned to the native library policy',
}


def cmd(*args):
    return subprocess.check_output(args, text=True).strip()


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def stamp():
    return datetime.now(timezone.utc).isoformat()


def start(dest, selected, reps, seed, executable, profile, opt, flags, rustc, debug,
          cflags, gmp_version, flint_version):
    bits = [int(s) for s in selected.split(',')]
    hashes = json.loads(cmd(sys.executable, '-B', str(HERE/'fixtures.py'), '--work', str(dest),
                            '--bits', *map(str,bits)))
    base = HERE.parent
    source = [*base.joinpath('src').glob('**/*.rs'), base/'Cargo.toml', base/'Cargo.lock',
              base/'build.rs', HERE/'certify.c', HERE/'fixtures.py', HERE/'archive.py',
              *base.glob('*.c'), *base.glob('native/*.c'), base/'REVIEW_bias.md',
              base/'REVIEW_spec.md', base/'evidence/bias_review.md', base/'evidence/bias_arithmetic.py']
    source = sorted(set(path for path in source if path.is_file()))
    meta = dict(protocol_version=1, status='started', start_utc=stamp(),
                start_load_average_1_5_15_minutes=os.getloadavg(), bits=bits,
                blocks_per_size=int(reps), methods=list(METHODS), classes=list(CLASSES),
                schedule='one single-thread call for each input/method pair per shuffled block; no warmups',
                thread_cpu_units='nanoseconds, complete check after input parsing',
                witness_source='production OS generator, independently buffered; no reproducible witness seed',
                shuffle_algorithm='descending in-place shuffle, SplitMix64 indices with unsigned remainder',
                shuffle_seed=int(seed), fixture_seed='grhprime-fixtures-v1',
                certificate_verification='every input, both half-size semiprime factors, and each root checked before timing',
                fixture_sha256=hashes, certificate_sha256={k:sha(HERE/'fixtures'/f'{k}.json') for k in hashes},
                input_encoding='input digest covers the entire .txt, including 0x prefix and final LF',
                binary_sha256=sha(Path(executable)),
                source_sha256={str(p.relative_to(base)):sha(p) for p in source},
                compiler={'profile':profile,'opt_level':opt,'debug':debug,'rustflags':flags,
                          'rustc':rustc, 'cflags':cflags, 'cc':cmd('cc','--version').splitlines()[0]},
                libraries={'gmp_build':gmp_version, 'flint_build':flint_version,
                           'gmp_pkg_config':cmd('pkg-config','--modversion','gmp'),
                           'flint_pkg_config':cmd('pkg-config','--modversion','flint')},
                host={'system':platform.system(),'release':platform.release(),
                      'macos':platform.mac_ver()[0],'arch':platform.machine()},
                guarantees=GUARANTEES)
    if 16384 in bits:
        rec = json.loads((HERE/'fixtures/16384-phi4.json').read_text())
        if rec.get('type') == 'large_factor_chain':
            meta['fixture_seed_overrides'] = {'16384-phi4':rec['generator_seed']}
            meta['fixture_provenance_overrides'] = {'16384-phi4':{
                'source':'shared benchmark vector prime_16384_m5_0',
                'raw_certificate':'bench/chain/prime_16384_m5_0.txt',
                'raw_sha256':rec['raw_certificate_sha256'],
                'generator_sha256':sha(HERE/'chain/generate.c'),
                'replay':'python3 -B bench/chain/replay.py'}}
    (dest/'manifest.json').write_text(json.dumps(meta, indent=2)+'\n')


def finish(dest):
    path = dest/'manifest.json'
    meta = json.loads(path.read_text())
    with (dest/'samples.csv').open() as stream:
        samples = list(csv.DictReader(stream))
    with (dest/'rounds.csv').open() as stream:
        rounds = list(csv.DictReader(stream))
    grouped = defaultdict(list)
    seen = set()
    for row in samples:
        bits, label, method = int(row['bits']), row['class'], row['method']
        block = int(row['block'])
        key = (bits,label,method,block)
        assert key not in seen and 1 <= block <= meta['blocks_per_size']
        seen.add(key)
        grouped[bits,label,method].append(int(row['cpu_ns']))
    expected = {(b,c,m) for b in meta['bits'] for c in CLASSES for m in METHODS}
    assert set(grouped) == expected
    assert all(len(v) == meta['blocks_per_size'] for v in grouped.values())
    positions = defaultdict(set)
    expected_rounds = {}
    for row in samples:
        key = (int(row['bits']), int(row['block']))
        pos = int(row['position'])
        assert pos not in positions[key]
        positions[key].add(pos)
        if row['method'] in METHODS[:3]:
            expected_rounds[(*key, pos)] = int(row['rounds_run'])
    assert all(slots == set(range(1, 1+len(CLASSES)*len(METHODS))) for slots in positions.values())
    seen_rounds = defaultdict(set)
    timings = defaultdict(list)
    for row in rounds:
        key = int(row['bits']),row['class'],row['method'],int(row['round'])
        slot = (key[0],int(row['block']),int(row['position']))
        assert slot in expected_rounds and key[3] not in seen_rounds[slot]
        seen_rounds[slot].add(key[3])
        timings[key].append([int(row[x]) for x in ('sample_cpu_ns','pow_cpu_ns','round_cpu_ns')])
    assert all(seen_rounds[k] == set(range(1,r+1)) for k,r in expected_rounds.items())
    with (dest/'summary.csv').open('w', newline='') as stream:
        out=csv.writer(stream)
        out.writerow(('bits','class','method','count','minimum_cpu_ns','median_cpu_ns','guarantee'))
        for key in sorted(expected):
            obs=grouped[key]
            out.writerow([*key, len(obs), min(obs), statistics.median(obs), GUARANTEES[key[2]]])
    with (dest/'round_summary.csv').open('w', newline='') as stream:
        out=csv.writer(stream)
        out.writerow(('bits','class','method','round','count','minimum_sample_cpu_ns','median_sample_cpu_ns',
                      'minimum_pow_cpu_ns','median_pow_cpu_ns','minimum_round_cpu_ns','median_round_cpu_ns'))
        for key, rows in sorted(timings.items()):
            out.writerow([*key,len(rows),*(v for col in zip(*rows) for v in (min(col),statistics.median(col)))])
    with (dest/'tables.md').open('w') as stream:
        print('# Complete primality decisions\n', file=stream)
        print(f"Each cell gives the minimum / median thread CPU milliseconds over "
              f"{meta['blocks_per_size']} interleaved repetitions. The semiprimes have distinct "
              "certified factors of equal bit length.\n",file=stream)
        print("The wide procedure has an unconditional worst-case bound of 0.000064 and seven "
              "independent wide strong tests have bound 1/16384. Under GRH, the short procedure "
              "has a fixed-composite bound of 0.000067759165 using the local paper estimate "
              "for the discrete prime law. The three native library columns carry no numerical "
              "fixed-composite bound here. "
              f"[Character estimate]({os.path.relpath(HERE.parent/'REVIEW_bias.md',dest)}) · "
              f"[Independent review]({os.path.relpath(HERE.parent/'evidence/bias_review.md',dest)})\n", file=stream)
        print('| Bits | Input | Ours short | Ours wide | mr7 | gmp24 | gmp31 | flint |',file=stream)
        print('|---:|---|---:|---:|---:|---:|---:|---:|',file=stream)
        for b in meta['bits']:
            for c in CLASSES:
                cells = []
                for m in METHODS:
                    data = grouped[b,c,m]
                    cells.append(f'{min(data)/1e6:.3f} / {statistics.median(data)/1e6:.3f}')
                print('|',b,'|',c,'|',' | '.join(cells),'|',file=stream)
    meta['shuffle_algorithm'] = 'descending in-place shuffle, SplitMix64 indices with unsigned remainder'
    meta['final_archiver_sha256'] = sha(Path(__file__))
    meta.update(status='complete',end_utc=stamp(),end_load_average_1_5_15_minutes=os.getloadavg(),
                sample_rows=len(samples), round_rows=len(rounds))
    meta['output_sha256']={p:sha(dest/p) for p in ('samples.csv','rounds.csv','summary.csv','round_summary.csv','tables.md')}
    path.write_text(json.dumps(meta, indent=2)+'\n')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('verification requires normal Python mode')
    action,destination,*params = sys.argv[1:]
    {'start':start,'finish':finish}[action](Path(destination), *params)
