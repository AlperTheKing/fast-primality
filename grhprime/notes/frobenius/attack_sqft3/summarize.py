"""Summaries of exact_driver output files.
  python3 summarize.py FILE.jsonl [FILE2.jsonl ...]"""
import json
import sys
from fractions import Fraction as F

B1 = F(1, 4096)            # 2^-12, SQFT, one round
B3 = F(16, 331776)         # 2^4 24^-4, SQFT3, one round


def load(paths):
    recs = []
    for p in paths:
        with open(p) as fh:
            recs += [json.loads(line) for line in fh]
    return recs


def top(recs, key, k=5):
    return sorted(recs, key=lambda r: -F(r[key], r['Um1']))[:k]


def show(r, key):
    pr = F(r[key], r['Um1'])
    return (f"n={r['n']} = {'*'.join(map(str, r['ps']))} c={r['c']} pattern={r['pattern']} mr2={r['mr2']} "
            f"P={pr} = {float(pr):.4e}")


def main(paths):
    recs = load(paths)
    ns = set(r['n'] for r in recs)
    print(f"{len(recs)} (n, c) records, {len(ns)} distinct n")
    print("all records: dlog formula agrees:", all(r['formula_ok'] for r in recs),
          "| compatible classes equal:", all(r['classes_equal'] for r in recs),
          "| incompatible anchors accept 0:", all(r['incompatMax'] == 0 for r in recs),
          "| max over anchors = compatible max:", all(r['sqftMax'] == r['sqftCmax'] and r['sqft3Max'] == r['sqft3Cmax'] for r in recs))
    mr = [r for r in recs if r['mr2'] == 'pass']
    print("MR2 (with this c) passes:", len(mr), "| MR2-anchor counts = compatible counts:",
          all(r['mr2Sqft'] == r['sqftCmax'] and r['mr2Sqft3'] == r['sqft3Cmax'] for r in mr))
    for lo, label in ((23, 'SQFT domain: all factors >= 23'), (211, 'SQFT3 domain: all factors >= 211')):
        sub = [r for r in recs if min(r['ps']) >= lo]
        if not sub:
            continue
        nacc = sum(1 for r in sub if r['sqftMax'] > 0)
        print(f"\n== {label}: {len(sub)} (n, c), {nacc} with accepting elements")
        r1 = top(sub, 'sqftMax', 6)
        print(" largest one-round SQFT acceptance (max over all anchors with eps^4 = -1):")
        for r in r1:
            print("   ", show(r, 'sqftMax'), f"ratio to 2^-12: {float(F(r['sqftMax'], r['Um1']) / B1):.4f}")
        if lo >= 211:
            r3 = top(sub, 'sqft3Max', 6)
            print(" largest one-round SQFT3 acceptance (state 1, max over all anchors):")
            for r in r3:
                print("   ", show(r, 'sqft3Max'), f"ratio to 16/331776: {float(F(r['sqft3Max'], r['Um1']) / B3):.4f}")
        sm = [r for r in sub if r['mr2'] == 'pass']
        if sm:
            r1 = top(sm, 'mr2Sqft', 3)
            print(f" among (n, c) where MR2 passes ({len(sm)}): largest SQFT with MR2's anchor:")
            for r in r1:
                print("   ", show(r, 'mr2Sqft'))
            if lo >= 211:
                r3 = top(sm, 'mr2Sqft3', 3)
                print("  largest SQFT3 with MR2's anchor:")
                for r in r3:
                    print("   ", show(r, 'mr2Sqft3'))
        rr = [r for r in sub if r.get('random_rule_mr2_pass')]
        if rr:
            r1 = top(rr, 'sqftCmax', 3)
            print(f" n = 1 mod 8 where some c of this pattern in [3, max(64, L^2)] passes MR2 ({len(rr)}):")
            for r in r1:
                print("   ", show(r, 'sqftCmax'))
        viol1 = [r for r in sub if F(r['sqftMax'], r['Um1']) > B1]
        print(f" exceeding 2^-12 (SQFT): {len(viol1)}")
        if lo >= 211:
            viol3 = [r for r in sub if F(r['sqft3Max'], r['Um1']) > B3]
            print(f" exceeding 16/331776 (SQFT3): {len(viol3)}")


if __name__ == '__main__':
    main(sys.argv[1:])
