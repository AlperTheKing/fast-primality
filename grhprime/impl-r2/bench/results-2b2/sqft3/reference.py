"""Prepare reproducible full-decision replays and supplied round vectors."""
import collections
import hashlib
import json
import random
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[3]
OUT = Path(__file__).resolve().parent
SPEC = ROOT.parent / 'notes/frobenius'
sys.dont_write_bytecode = True
sys.path.insert(0, str(SPEC))
import sqft3_ref as ref


def vectors():
    with (OUT / 'vectors.tsv').open('w') as out:
        for line in (SPEC / 'sqft3_vectors.jsonl').read_text().splitlines():
            row = json.loads(line)
            fields = [row['id'], row['n'], row['c'], row['startup']['reason'],
                      *row['eps'], *row['eps3_in'], *row['z'], *row['T0'], *row['T'],
                      row['round_sqft3'], row['i'] if row['i'] is not None else '-',
                      *(row['eps3_out'] or ['-', '-']), row['sigma'], row['u'], row['s'],
                      row['delta'], *row['z_pow_n'], *row['w'], *row['y'], row['norm_symbol'],
                      row['round_sqft'], row['startup']['alpha'] or '-', row['bits'],
                      row['n_mod_8'], row['n_mod_24']]
            print(*fields, file=out)


def decisions():
    class Stream(ref.SplitMix64):
        def __init__(self, seed):
            super().__init__(seed)
            self.draws = []

        def randbelow(self, end):
            value = super().randbelow(end)
            self.draws.append(f'{end:x}/{value:x}')
            return value

    primes = [p for p in range(211, 24000, 2)
              if all(p % q for q in range(3, int(p**0.5) + 1, 2))]
    large = sorted({int(r['n'], 16) for line in (SPEC / 'sqft3_vectors.jsonl').read_text().splitlines()
                    if (r := json.loads(line))['bits'] in (96, 128, 192)})
    counts = collections.Counter()
    sizes = collections.Counter()
    rnd = random.Random(0x52fb312)
    with (OUT / 'decisions.tsv').open('w') as out:
        for index in range(100000):
            typ = index % 10
            if typ <= 2:
                n = rnd.choice(primes)
            elif typ == 3:
                n = rnd.choice(large)
            elif typ == 4:
                n = rnd.choice(primes) ** 2
            elif typ == 5:
                n = rnd.choice(primes) * rnd.choice(primes)
            elif typ <= 7:
                n = rnd.choice([59291, 104653, 1272721, 626459, 973241])
            else:
                n = rnd.randrange(201, 2**25, 2)
            rule = ['least', 'random'][rnd.randrange(2)]
            stream = Stream(rnd.getrandbits(64))
            verdict, why = ref.sqft3(n, 1, stream, rule)
            assert (why == 'pass') == (verdict == 'prime')
            print(f'{n:x}', rule, why, *stream.draws, file=out)
            counts[why] += 1
            sizes['multi' if n.bit_length() > 64 else 'word'] += 1
    print(json.dumps({'decisions': sum(counts.values()), 'reference_reason': counts,
                      'reference_sha256': hashlib.sha256((SPEC/'sqft3_ref.py').read_bytes()).hexdigest(),
                      'input_sizes': sizes, 'replay_sha256': hashlib.sha256((OUT/'decisions.tsv').read_bytes()).hexdigest()}, indent=2))


if __name__ == '__main__':
    vectors()
    if sys.argv[1:] != ['vectors']:
        decisions()
