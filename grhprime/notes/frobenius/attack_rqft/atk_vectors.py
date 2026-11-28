#!/usr/bin/env python3
"""Check every vector of ../rqft_vectors.jsonl with the three evaluations of atk_rqft.py."""
import json, sys, collections, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import atk_rqft as A

path = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'rqft_vectors.jsonl')
stats = collections.Counter(); bad = 0; nvec = 0
for line in open(path):
    v = json.loads(line); nvec += 1
    n, b, c = int(v['n']), int(v['b']), int(v['c'])
    exp = (v['verdict'], v['stage'], v['j'],
           None if v['w'] is None else tuple(int(t) for t in v['w']),
           None if v['y'] is None else tuple(int(t) for t in v['y']))
    for m in ('plain', 'triple', 'ladder'):
        got = A.rqft_pair(n, b, c, m)
        if got != exp:
            bad += 1
            print('MISMATCH id', v['id'], m, 'expected', exp[:3], 'got', got[:3], 'w/y equal:', got[3:] == exp[3:])
    stats[(v['verdict'], v['stage'])] += 1
    if v['n_is_prime'] and v['verdict'] == 'composite':
        print('vector marks a prime as composite', v['id'])
print('vectors', nvec, 'mismatches', bad)
print(sorted(stats.items()))
