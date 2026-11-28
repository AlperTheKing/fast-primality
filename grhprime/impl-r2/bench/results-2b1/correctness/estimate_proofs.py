"""Count a conservative minimum of bases in the requested deterministic vector matrix."""
from collections import Counter
import csv
import ctypes
import ctypes.util
from fractions import Fraction
from campaign import OUT, records

# The positive series ln(2) = 2 sum (1/3)^(2j+1)/(2j+1) proves the rational lower bound.
assert sum(Fraction(2, (2*j+1)*3**(2*j+1)) for j in range(6)) > Fraction(693,1000)
pi = ctypes.CDLL(ctypes.util.find_library('flint')).n_prime_pi
pi.argtypes = [ctypes.c_ulong]
pi.restype = ctypes.c_ulong
counts = Counter(r[3] for r in records() if r[2]=='prime')
with (OUT/'deterministic-work.csv').open('w') as f:
    w = csv.writer(f)
    w.writerow(['bits','prime_records','requested_scans','lower_cutoff','lower_bases_per_scan','lower_total_powers'])
    for bits, count in sorted(counts.items()):
        lo = ((bits-1)*693)**2//1_000_000
        minimum = pi(lo)
        calls = count*12*(20 if bits<=4096 else 3)
        w.writerow([bits,count,calls,lo,minimum,calls*minimum])
