"""Independently check the prime-base count of every completed deterministic prime decision."""
from decimal import Decimal, localcontext, ROUND_CEILING, ROUND_FLOOR
import csv
import ctypes
import ctypes.util
from collections import Counter
from campaign import OUT, records


def cutoff(n):
    with localcontext() as ctx:
        ctx.prec=64
        # Decimal.ln is correctly rounded to nearest. Adjacent values enclose the exact logarithm.
        value=Decimal(n).ln()
        lo,hi=value.next_minus(),value.next_plus()
        ctx.rounding=ROUND_FLOOR
        lower=(lo*lo).to_integral_value(rounding=ROUND_CEILING)
        ctx.rounding=ROUND_CEILING
        upper=(hi*hi).to_integral_value(rounding=ROUND_CEILING)
        assert lower==upper
        return int(upper)


def verify():
    values={record:int(n,16) for record,n,kind,bits,_ in records() if kind=='prime'}
    prime_pi=ctypes.CDLL(ctypes.util.find_library('flint')).n_prime_pi
    prime_pi.argtypes=[ctypes.c_ulong]
    prime_pi.restype=ctypes.c_ulong
    totals=Counter()
    limits={}
    for file in sorted(OUT.glob('*.tsv')):
        if file.stem=='extremal':
            continue
        for row in csv.DictReader(file.open(),delimiter='\t'):
            if row['kind']!='prime' or row['method']!='miller':
                continue
            record=row['id']
            if record not in limits:
                upper=cutoff(values[record]);limits[record]=(upper,prime_pi(upper))
            _,expected=limits[record]
            assert expected==int(row['min_rounds'])==int(row['max_rounds'])
            assert int(row['prime'])==int(row['decisions'])
            totals[record,row['kernel'],row['workers']]+=int(row['prime'])
    with (OUT/'proof-counts.csv').open('w') as f:
        w=csv.writer(f); w.writerow(['record','bits','kernel','workers','cutoff','prime_bases','verified_prime_decisions'])
        for (record,kernel,workers),n in sorted(totals.items()):
            w.writerow([record,values[record].bit_length(),kernel,workers,*limits[record],n])

if __name__=='__main__':
    verify()
