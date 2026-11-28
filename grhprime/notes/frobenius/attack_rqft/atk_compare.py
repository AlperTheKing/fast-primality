#!/usr/bin/env python3
"""Compare my outputs with the reference outputs line by line; outcome statistics by kind.

Inputs: data*/diff_{full,core}.txt from atk_gen.py (seeds 31415 -> data, 27182 -> data2), the outputs
of run_ref.sh and run_mine.sh, and data/exh_core.txt, made by
  python3 -c "print('\\n'.join('%d %d %d' % (n, b, c) for n in range(3, 152, 2) for b in range(1, n) for c in range(1, n)))" > data/exh_core.txt
The reference and C outputs were byte-identical to mine (data/checksums.txt) and were removed afterwards,
as were the exhaustive files (about 48 MB, regenerable as above)."""
import sys, collections
tot = 0; diff = 0; internal = 0
stats = collections.Counter(); bykind = collections.defaultdict(collections.Counter)
for case, kind, ref, mine in [('data/diff_full.txt', 'data/diff_full.kind', 'data/ref_full.out', 'data/mine_full.out'),
                              ('data/diff_core.txt', 'data/diff_core.kind', 'data/ref_core.out', 'data/mine_core.out'),
                              ('data2/diff_full.txt', 'data2/diff_full.kind', 'data2/ref_full.out', 'data2/mine_full.out'),
                              ('data2/diff_core.txt', 'data2/diff_core.kind', 'data2/ref_core.out', 'data2/mine_core.out'),
                              ('data/exh_core.txt', None, 'data/ref_exh.out', 'data/mine_exh.out')]:
    C = open(case).read().split('\n'); K = open(kind).read().split('\n') if kind else None
    R = open(ref).read().split('\n'); Mn = open(mine).read().split('\n')
    assert len(C) == len(R) == len(Mn)
    for i in range(len(C) - 1):
        tot += 1
        if Mn[i].startswith('DISAGREE'):
            internal += 1; print('internal', C[i], Mn[i][:200]); continue
        if R[i] != Mn[i]:
            diff += 1
            if diff < 20: print('DIFF', case, i, C[i][:120], '| ref:', R[i][:120], '| mine:', Mn[i][:120])
        f = Mn[i].split()
        st = f[1] + ('' if f[1] != 'pass' else '')
        stats[(case.startswith('data/exh'), f[0], f[1])] += 1
        if K:
            bykind[K[i].split('/')[0].split(':')[0]][f[1]] += 1
print('cases', tot, 'differences', diff, 'internal disagreements', internal)
for k, v in sorted(stats.items()): print(k, v)
print('--- outcomes by kind (random cases) ---')
for k in sorted(bykind): print(k, dict(bykind[k]))
