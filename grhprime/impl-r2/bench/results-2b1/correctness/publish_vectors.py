"""Publish the coverage tables after checking every completed vector row and proof base count."""
from collections import Counter
import csv
import json
from campaign import METHODS, OUT, records
from check_proof_counts import verify as verify_proofs
from verify_coverage import inspect


def publish():
    inspect()
    verify_proofs()
    coverage=json.loads((OUT/'coverage.json').read_text())
    summary=json.loads((OUT/'vector-summary.json').read_text())
    cells={(r['method'],r['kind']):r for r in coverage['cells']}
    expected=Counter(); counts=Counter(); input_counts=Counter()
    for record,value,kind,bits,regression in records():
        if kind=='prime':
            input_counts[bits]+=1
            expected[bits]+=12*(20 if bits<=4096 else 3)
    for name in OUT.glob('*.tsv'):
        if name.stem=='extremal':
            continue
        with name.open() as f:
            for row in csv.DictReader(f,delimiter='\t'):
                if row['kind']=='prime':
                    counts[int(row['bits']),row['method']=='miller']+=int(row['decisions'])
    with (OUT/'vector-table.md').open('w') as out:
        def line(s=''):
            print(s,file=out)
        line('# Independent vector decisions');line()
        line('Each method has 756 requested composite decisions (63 inputs × 12 configurations). The 64 prime inputs require 10,464 decisions per method. The last column gives the number of positive verdicts on the 2,924-bit regression prime within those decisions.');line()
        line('| Method | Composite rejections / requested | Prime positive verdicts / requested | Regression prime positives |');line('|---|---:|---:|---:|')
        for m in METHODS:
            a,b=cells[m,'composite'],cells[m,'prime']; verdicts=summary['verdicts'];ref=summary['regression_passes'].get(m,0)
            line(f"| `{m}` | {verdicts.get(m+':composite:correct',0):,} / {a['planned']:,} | {verdicts.get(m+':prime:correct',0):,} / {b['planned']:,} | {ref:,} |")
        line();line('The size breakdown counts actual calls across both requested kernels and base laws, with serial gated, three-worker gated and three-worker eager scheduling. Each non-Miller method has the same requested denominator.');line()
        line('| Bits | Certified primes | Requested per method | Six non-Miller calls completed | Deterministic calls completed |');line('|---:|---:|---:|---:|---:|')
        for bits in sorted(expected):
            line(f'| {bits} | {input_counts[bits]} | {expected[bits]:,} | {counts[bits,False]:,} | {counts[bits,True]:,} |')
        line();line('| Reported rejection branch | Composite verdicts |');line('|---|---:|')
        for branch,n in sorted(summary['rejections_by_branch'].items()):
            line(f'| `{branch}` | {n:,} |')
        errors=sum(r['errors'] for r in coverage['disagreements'])
        line();line(f'Completed decisions had {errors:,} label disagreements.')

if __name__=='__main__':
    publish()
