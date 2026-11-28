"""Compare mine.py with every field of sqft3_vectors.jsonl that mine.py can compute.
Usage: python3 check_vectors.py ../sqft3_vectors.jsonl"""
import json
import sys
from collections import Counter

import mine


def H(s):
    return int(s, 16)


def E(pair):
    return (H(pair[0]), H(pair[1]))


def main(path):
    mism = []
    stats = Counter()
    fields_checked = Counter()
    with open(path) as fh:
        for line in fh:
            v = json.loads(line)
            n = H(v['n'])
            vid = v['id']

            def chk(name, mine_val, vec_val):
                fields_checked[name] += 1
                if mine_val != vec_val:
                    mism.append((vid, name, mine_val, vec_val))

            chk('n_mod_8', n % 8, v['n_mod_8'])
            chk('n_mod_24', n % 24, v['n_mod_24'])
            chk('bits', n.bit_length(), v['bits'])
            if v['factors'] is not None:
                prod = 1
                for f in v['factors']:
                    prod *= H(f)
                chk('factors_product', prod, n)
            # start-up with rule least
            st = mine.mr2(n, 'least')
            sv = v['startup']
            chk('startup.verdict', st['verdict'], sv['verdict'])
            chk('startup.reason', st['reason'], sv['reason'])
            if sv['verdict'] == 'pass':
                chk('startup.c', st['c'], sv['c'])
                chk('startup.alpha', st['alpha'], H(sv['alpha']))
            else:
                # the vectors leave c and alpha null when MR2 fails (reporting convention)
                chk('startup.c_alpha_null_on_fail', (sv['c'], sv['alpha']), (None, None))
            chk('startup.eps', st['eps'], E(sv['eps']) if sv['eps'] is not None else None)
            c = v['c']
            eps = E(v['eps'])
            eps3 = E(v['eps3_in'])
            z = E(v['z'])
            # anchor sanity: eps^4 = -1
            chk('eps^4=-1', mine.rpow(eps, 4, c, n), (n - 1, 0))
            if v['anchor_source'] == 'startup':
                chk('anchor=startup.eps', eps, st['eps'])
                chk('c=startup.c', c, st['c'])
            # state sanity: 1 or a root of Phi_3
            if eps3 != (1, 0):
                chk('eps3_in root of Phi3', mine.phi3(eps3, c, n), (0, 0))
            # norm symbol
            chk('norm_symbol', mine.jacobi(mine.norm(z, c, n), n), v['norm_symbol'])
            sigma, m, u, s, delta = mine.chain_params(n)
            chk('sigma', sigma, v['sigma'])
            chk('u', u, v['u'])
            chk('s', s, H(v['s']))
            chk('delta', delta, v['delta'])
            chk('T0', mine.rpow(z, s // 8, c, n), E(v['T0']))
            chk('T', mine.rpow(z, m // 8, c, n), E(v['T']))
            chk('z_pow_n', mine.rpow(z, n, c, n), E(v['z_pow_n']))
            N2 = n * n - 1
            chk('w', mine.rpow(z, N2 // 8, c, n), E(v['w']))
            r = N2 // 3 ** mine.v3(N2)
            chk('y', mine.rpow(z, r, c, n), E(v['y']))
            # literal rounds
            o3, i, new = mine.sqft3_round(n, c, eps, eps3, z)
            o1 = mine.sqft_round(n, c, eps, z)
            chk('round_sqft3', o3, v['round_sqft3'])
            chk('i', i, v['i'])
            chk('eps3_out', new, E(v['eps3_out']) if v['eps3_out'] is not None else None)
            chk('round_sqft', o1, v['round_sqft'])
            # chain evaluation of section 4
            co3, ci, cnew, co1, info = mine.sqft3_round_chain(n, c, eps, eps3, z)
            chk('chain.round_sqft3', co3, v['round_sqft3'])
            chk('chain.i', ci, v['i'])
            chk('chain.eps3_out', cnew, E(v['eps3_out']) if v['eps3_out'] is not None else None)
            chk('chain.round_sqft', co1, v['round_sqft'])
            chk('chain.T0', info['T0'], E(v['T0']))
            chk('chain.T', info['T'], E(v['T']))
            stats[(v['kind'], v['round_sqft3'])] += 1
    print("vectors by (kind, outcome):", dict(stats))
    print("fields checked:", sum(fields_checked.values()), "over", len(fields_checked), "field names")
    print("mismatches:", len(mism))
    for x in mism[:40]:
        print("  ", x)


if __name__ == '__main__':
    main(sys.argv[1])
