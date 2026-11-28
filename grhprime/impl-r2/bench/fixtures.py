"""Create or independently recheck the frozen benchmark input files and certificates."""
import argparse
from functools import lru_cache
import hashlib
import json
from math import isqrt
import os
from pathlib import Path
import subprocess
import tempfile

HERE = Path(__file__).resolve().parent
SEED = 'grhprime-fixtures-v1'
ROOTS = {512: (127, 3), 1024: (521, 1), 2048: (1279, 1),
         4096: (2203, 1), 8192: (4253, 1), 16384: (9689, 1)}
CLASSES = {'phi8': 1, 'phi4': 5, 's7': 3}
CHAIN = HERE/'chain/prime_16384_m5_0.txt'
CHAIN_HASH = '7d6f3bda8387de8f1032a4e1905102ae7414da4afa7c3f410c7b4d0d7c868676'
CHAIN_KEY = '16384-phi4'


def chain_prime(helper):
    raw = CHAIN.read_bytes()
    assert hashlib.sha256(raw).hexdigest() == CHAIN_HASH
    lines = [row.split() for row in raw.decode().splitlines()]
    assert lines[0][:7] == ['#','cmd','tools/gen','2772659042','4','2','1']
    steps = [(int(n,16),int(q,16),int(a)) for tag,n,q,a in (r for r in lines if r[0]=='STEP')]
    [leaf] = [int(r[1],16) for r in lines if r[0]=='LEAF']
    [(top,a)] = [(int(r[1],16),int(r[2])) for r in lines if r[0]=='TOP']
    assert len(steps) == 9 and 2 <= leaf < 2**32 and all(leaf%d for d in range(2,isqrt(leaf)+1))
    q = leaf
    for parent,child,witness in reversed(steps):
        assert q == child
        command(helper, 'step', f'{parent:x}', f'{q:x}', witness)
        q = parent
    command(helper,'step',f'{top:x}',f'{q:x}',a)
    assert top.bit_length() == 16384 and top % 8 == 5
    return top


def chain_record():
    return {'bits':16384, 'class':'phi4', 'type':'large_factor_chain',
            'generator_seed':2772659042, 'raw_certificate_sha256':CHAIN_HASH}



def initial(bits, label, factor, residue):
    # Both high bits set, so two half-size factors have a full-size product.
    raw = hashlib.shake_256(f'{SEED}/{bits}/{label}'.encode()).digest((bits + 7)//8)
    target = int.from_bytes(raw, 'big') | (3 << (bits-2))
    k = target // factor
    return k + ((residue-1)*pow(factor, -1, 8)-k) % 8


def command(helper, *args):
    return subprocess.check_output([helper, *map(str, args)], text=True).strip()


def make(helper, directory):
    records = {}
    for bits, (m, power) in ROOTS.items():
        factor = ((1 << m)-1)**power
        labels = ['phi8', 'phi4'] if bits == 512 else CLASSES
        for label in labels:
            key = f'{bits}-{label}'
            path = directory/f'{key}.json'
            if path.exists():
                rec = json.loads(path.read_text())
            elif key == CHAIN_KEY:
                n = chain_prime(helper)
                rec = chain_record()
                (directory/f'{key}.txt').write_text(f'0x{n:x}\n')
                path.write_text(json.dumps(rec, indent=2)+'\n')
            else:
                start = initial(bits,label,factor,CLASSES[label])
                j = int(command(helper, 'search', m, power, f'{start:x}'))
                k = start + 8*j
                n = k*factor+1
                rec = {'bits':bits,'class':label,'root_exponent':m, 'power':power,
                       'offset':j, 'witness':2, 'k_hex':f'{k:x}'}
                print(f'{key} found at offset {j}',flush=True)
                (directory/f'{key}.txt').write_text(f'0x{n:x}\n')
                path.write_text(json.dumps(rec, indent=2)+'\n')
            records[key] = rec
        if bits >= 1024:
            # Distinct certified factors of exactly half the target bit length.
            half = bits//2
            factors = [f'{half}-phi8', f'{half}-phi4']
            n = 1
            for key in factors:
                n *= int((directory/f'{key}.txt').read_text(),0)
            key = f'{bits}-semiprime'
            (directory/f'{key}.txt').write_text(f'0x{n:x}\n')
            (directory/f'{key}.json').write_text(json.dumps(
                {'bits':bits,'class':'semiprime','factors':factors},indent=2)+'\n')


def verify(helper, directory, sizes):
    files = {}
    @lru_cache(None)
    def verify_root(m):
        command(helper,'root',m)

    @lru_cache(None)
    def verify_one(key):
        rec = json.loads((directory/f'{key}.json').read_bytes())
        path = directory/f'{key}.txt'
        n = int(path.read_text(), 0)
        bits, label = rec['bits'], rec['class']
        assert key == f'{bits}-{label}' and n.bit_length() == bits
        if label == 'semiprime':
            expected_factors = [f'{bits//2}-phi8', f'{bits//2}-phi4']
            assert rec['factors'] == expected_factors
            a,b = (verify_one(f) for f in expected_factors)
            assert a != b and a*b == n and a.bit_length() == b.bit_length() == bits//2
        elif key == CHAIN_KEY:
            assert rec == chain_record() and n == chain_prime(helper)
        else:
            m, power = ROOTS[bits]
            assert (m,power) == (rec['root_exponent'],rec['power'])
            verify_root(m)
            k = int(rec['k_hex'],16)
            factor = ((1 << m)-1)**power
            assert n == k*factor+1 and n%8 == CLASSES[label] and rec['witness']==2
            assert k == initial(bits,label,factor,CLASSES[label]) + 8*rec['offset']
            command(helper, 'verify', m, power, f'{k:x}')
        files[key] = hashlib.sha256(path.read_bytes()).hexdigest()
        return n

    for bits in sizes:
        for label in (*CLASSES, 'semiprime'):
            verify_one(f'{bits}-{label}')
    return files


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--generate', action='store_true')
    parser.add_argument('--fixtures', type=Path, default=HERE/'fixtures')
    parser.add_argument('--work', type=Path, default=HERE)
    parser.add_argument('--bits', nargs='+', type=int, choices=list(ROOTS)[1:], default=list(ROOTS)[1:])
    opt=parser.parse_args()
    # The proof checks use Python assertions; prevent disabling them with -O.
    if not __debug__:
        parser.error('verification requires normal Python mode')
    opt.fixtures.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=opt.work) as scratch:
        helper=Path(scratch)/'certify'
        flags=subprocess.check_output(['pkg-config','--cflags','--libs','gmp'],text=True).split()
        subprocess.run(['cc','-O2',str(HERE/'certify.c'),*flags,'-o',helper],check=True,env={**os.environ,'TMPDIR':scratch})
        if opt.generate:
            make(helper,opt.fixtures)
        print(json.dumps(verify(helper,opt.fixtures,opt.bits),indent=2))

if __name__ == '__main__':
    main()
