"""Differential test at large sizes (512 to 2048 bits): complete decisions on primes and
structured composites with identical random streams, and round inputs built in H.
  python3 difftest_big.py SEED"""
import os
import random
import sys
import time
from collections import Counter

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.dirname(HERE))
import sqft3_ref as R  # noqa: E402

import gen_inputs as G  # noqa: E402
import mine  # noqa: E402
from difftest import norm_verdict  # noqa: E402


def main(seed):
    rnd = random.Random(seed)
    t0 = time.time()
    mism, stats = [], Counter()
    # complete decisions
    for bits in [512, 768, 1024, 1536, 2048]:
        for _ in range({512: 24, 768: 16, 1024: 12, 1536: 6, 2048: 4}[bits]):
            if rnd.random() < 0.6:
                n = G.rand_prime(rnd, bits)
            else:
                p, q = G.structured_pair(rnd, bits // 2, 'divides')
                n = p * q
            for test in ('sqft', 'sqft3'):
                rule = rnd.choice(['least', 'random'])
                s = rnd.getrandbits(64)
                rm, rr = mine.Recorder(mine.SplitMix64(s)), mine.Recorder(mine.SplitMix64(s))
                f_m, f_r = (mine.sqft, R.sqft) if test == 'sqft' else (mine.sqft3, R.sqft3)
                vm, vr = norm_verdict(f_m(n, 2, rm, rule)), tuple(f_r(n, 2, rr, rule))
                stats[('decision', bits, vm)] += 1
                if vm != vr or rm.log != rr.log:
                    mism.append(('decision', n, test, rule, s, vm, vr))
        print(f"decisions {bits} bits done {time.time() - t0:.0f}s", flush=True)
    # round inputs in H for composites p q with p of 256 to 512 bits
    for bp in [256, 384, 512]:
        items = G.composite_round_inputs(rnd, bp, {256: 60, 384: 40, 512: 30}[bp])
        items += G.prime_round_inputs(rnd, 2 * bp, 6)
        for d in items:
            n, c, eps, eps3, z = d['n'], d['c'], d['eps'], d['eps3'], d['z']
            o3, i, new = mine.sqft3_round(n, c, eps, eps3, z)
            o1 = mine.sqft_round(n, c, eps, z)
            co3, ci, cnew, co1, info = mine.sqft3_round_chain(n, c, eps, eps3, z)
            det = {}
            ro3, rnew = R.sqft3_round(n, c, eps, eps3, z, details=det)
            ro1 = R.sqft_round(n, c, eps, z)
            fo3, fnew, finfo = R.sqft3_round_fast(n, c, eps, eps3, z, third=True)
            res = {(o3, i, new, o1), (co3, ci, cnew, co1), (ro3, det.get('i'), rnew, ro1),
                   (fo3, finfo.get('i'), fnew, o1)}
            stats[('round', 2 * bp, d['src'], o3)] += 1
            if len(res) != 1 or (finfo.get('T0') is not None and finfo['T0'] != info['T0']):
                mism.append(('round', d, res))
        print(f"rounds with p of {bp} bits done {time.time() - t0:.0f}s", flush=True)
    print("BIG mismatches:", len(mism))
    for k, v in sorted(stats.items(), key=str):
        print("  ", k, v)
    for m in mism[:10]:
        print("MISMATCH", m)


if __name__ == '__main__':
    main(int(sys.argv[1]))
