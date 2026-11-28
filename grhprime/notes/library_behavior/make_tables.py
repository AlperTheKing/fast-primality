#!/usr/bin/env python3
"""make_tables.py -- the tables of notes/library_behavior.md, generated from the raw samples of bench.c.

usage: python3 -I make_tables.py raw/raw_1024.csv raw/raw_2048.csv raw/raw_4096.csv raw/raw_8192.csv > out/tables.md

Estimators, per input and routine X, with U = one mpz_powm (wide base, exponent (n-1)/2) for the same input:
  t-min : min thread CPU time of X / min thread CPU time of U
  t-med : median thread CPU time of X / median thread CPU time of U
  cyc   : min cycles of X / min cycles of U        (= ratio of CPU times at one fixed core frequency)
  ins   : median retired instructions of X / median retired instructions of U   (work done, not time)
"""
import csv
import statistics as st
import sys
from collections import defaultdict

CLASS = {0: "1 mod 8", 1: "1 mod 8", 2: "5 mod 8", 3: "5 mod 8", 4: "3 mod 4", 5: "3 mod 4", 6: "semiprime"}
JAC = {0: "-1", 1: "+1", 2: "-1", 3: "+1", 4: "-1", 5: "+1", 6: ""}
U = "unit_mpz_powm_wide"

data = defaultdict(lambda: defaultdict(list))
for fn in sys.argv[1:]:
    with open(fn) as f:
        for row in csv.DictReader(f):
            inner = int(row["inner"])
            data[(int(row["bits"]), int(row["id"]))][row["routine"]].append(
                (float(row["cpu_ns"]) / inner, float(row["cycles"]) / inner, float(row["instructions"]) / inner, int(row["result"])))

def est(key, r):
    S, Us = data[key][r], data[key][U]
    return dict(tmin=min(s[0] for s in S) / min(s[0] for s in Us), tmed=st.median(s[0] for s in S) / st.median(s[0] for s in Us),
                cyc=min(s[1] for s in S) / min(s[1] for s in Us), ins=st.median(s[2] for s in S) / st.median(s[2] for s in Us),
                ms_min=min(s[0] for s in S) / 1e6, ms_med=st.median(s[0] for s in S) / 1e6, n=len(S))

keys = sorted(data)
sizes = sorted(set(k[0] for k in keys))

print("### Table 1. Absolute thread CPU time per call, milliseconds (minimum / median)\n")
print("| bits | class of n | (5/n) | samples U / other | `mpz_powm` (unit) | `mpz_probab_prime_p(n,24)` | `mpz_probab_prime_p(n,31)` | `fmpz_is_probabprime` | `fmpz_powm` |")
print("|---:|---|---:|---:|---:|---:|---:|---:|---:|")
for k in keys:
    e = {r: est(k, r) for r in (U, "mpz_probab_prime_p_24", "mpz_probab_prime_p_31", "fmpz_is_probabprime", "fmpz_powm_wide")}
    print(f"| {k[0]} | {CLASS[k[1]]} | {JAC[k[1]]} | {e[U]['n']} / {e['mpz_probab_prime_p_24']['n']} | " + " | ".join(
        f"{e[r]['ms_min']:.4g} / {e[r]['ms_med']:.4g}" for r in e) + " |")

print("\n### Table 2. The same routines in units of one `mpz_powm` (four estimators: t-min / t-med / cyc / ins)\n")
print("| bits | class of n | (5/n) | `mpz_probab_prime_p(n,24)` | `mpz_probab_prime_p(n,31)` | `fmpz_is_probabprime` | `fmpz_powm` |")
print("|---:|---|---:|---:|---:|---:|---:|")
for k in keys:
    cells = []
    for r in ("mpz_probab_prime_p_24", "mpz_probab_prime_p_31", "fmpz_is_probabprime", "fmpz_powm_wide"):
        e = est(k, r)
        cells.append(f"{e['tmin']:.2f} / {e['tmed']:.2f} / **{e['cyc']:.2f}** / {e['ins']:.2f}")
    print(f"| {k[0]} | {CLASS[k[1]]} | {JAC[k[1]]} | " + " | ".join(cells) + " |")

print("\n### Table 3. Components, in units of one `mpz_powm` (estimator cyc; in parentheses ins)\n")
comp = [("mpz_powm_base2", "`mpz_powm`, base 2"), ("mpz_powm_base_1limb", "`mpz_powm`, 64-bit base"), ("strong_test_wide_base", "strong test, wide base"),
        ("gmpz_millerrabin_24", "`__gmpz_millerrabin(n,24)`"), ("gmpz_stronglucas", "`__gmpz_stronglucas`"),
        ("fmpz_is_strong_probabprime_2", "`fmpz_is_strong_probabprime(n,2)`"), ("fmpz_is_probabprime_lucas", "`fmpz_is_probabprime_lucas`"),
        ("fmpz_is_probabprime_BPSW", "`fmpz_is_probabprime_BPSW`"), ("flint_mpn_factor_trial", "`flint_mpn_factor_trial`")]
print("| bits | class of n | (5/n) | " + " | ".join(c[1] for c in comp) + " |")
print("|---:|---|---:|" + "---:|" * len(comp))
for k in keys:
    print(f"| {k[0]} | {CLASS[k[1]]} | {JAC[k[1]]} | " + " | ".join(f"{est(k, c[0])['cyc']:.3f} ({est(k, c[0])['ins']:.3f})" for c in comp) + " |")

print("\n### Table 4. Summary per size: range over the primes of each group (estimator cyc; in brackets t-min)\n")
print("| bits | `mpz_probab_prime_p(n,24)`, (5/n) = -1 | `mpz_probab_prime_p(n,24)`, (5/n) = +1 | `mpz_probab_prime_p(n,31)` | `fmpz_is_probabprime` | `fmpz_powm` | `mpz_powm`, base 2 |")
print("|---:|---:|---:|---:|---:|---:|---:|")
def rng(vals):
    return f"{min(vals):.2f}-{max(vals):.2f}"
for bits in sizes:
    P = [k for k in keys if k[0] == bits and k[1] < 6]
    def col(r, ids):
        c = [est(k, r)["cyc"] for k in P if k[1] in ids]
        t = [est(k, r)["tmin"] for k in P if k[1] in ids]
        return f"{rng(c)} [{rng(t)}]"
    print(f"| {bits} | {col('mpz_probab_prime_p_24', (0, 2, 4))} | {col('mpz_probab_prime_p_24', (1, 3, 5))} | {col('mpz_probab_prime_p_31', range(6))} | "
          f"{col('fmpz_is_probabprime', range(6))} | {col('fmpz_powm_wide', range(6))} | {col('mpz_powm_base2', range(6))} |")

print("\n### Table 5. Balanced semiprimes, in units of one `mpz_powm` (t-min / t-med / cyc / ins)\n")
print("| bits | `mpz_probab_prime_p(n,24)` | `mpz_probab_prime_p(n,31)` | `fmpz_is_probabprime` | `fmpz_powm` | `mpz_powm`, base 2 | `flint_mpn_factor_trial` |")
print("|---:|---:|---:|---:|---:|---:|---:|")
for bits in sizes:
    k = (bits, 6)
    cells = []
    for r in ("mpz_probab_prime_p_24", "mpz_probab_prime_p_31", "fmpz_is_probabprime", "fmpz_powm_wide", "mpz_powm_base2", "flint_mpn_factor_trial"):
        e = est(k, r)
        cells.append(f"{e['tmin']:.3f} / {e['tmed']:.3f} / {e['cyc']:.3f} / {e['ins']:.3f}")
    print(f"| {bits} | " + " | ".join(cells) + " |")

print("\n### Table 6. Consistency of the decomposition (estimator ins, which is additive)\n")
print("| bits | class of n | (5/n) | gmp24 | base-2 powm + strong Lucas | gmp31 - gmp24 | 7 x strong test, wide base | flint | trial + sprp(2) + Lucas |")
print("|---:|---|---:|---:|---:|---:|---:|---:|---:|")
for k in keys:
    if k[1] == 6:
        continue
    g = lambda r: est(k, r)["ins"]
    print(f"| {k[0]} | {CLASS[k[1]]} | {JAC[k[1]]} | {g('mpz_probab_prime_p_24'):.3f} | {g('mpz_powm_base2') + g('gmpz_stronglucas'):.3f} | "
          f"{g('mpz_probab_prime_p_31') - g('mpz_probab_prime_p_24'):.3f} | {7 * g('strong_test_wide_base'):.3f} | {g('fmpz_is_probabprime'):.3f} | "
          f"{g('flint_mpn_factor_trial') + g('fmpz_is_strong_probabprime_2') + g('fmpz_is_probabprime_lucas'):.3f} |")

print("\n### Table 7. Return values (every sample)\n")
print("| bits | input | gmp24 | gmp31 | flint | `__gmpz_stronglucas` | `fmpz_is_probabprime_lucas` | strong test, wide base |")
print("|---:|---|---|---|---|---|---|---|")
for k in keys:
    rs = lambda r: ",".join(str(v) for v in sorted(set(s[3] for s in data[k][r])))
    print(f"| {k[0]} | {CLASS[k[1]]} {JAC[k[1]]} | {rs('mpz_probab_prime_p_24')} | {rs('mpz_probab_prime_p_31')} | {rs('fmpz_is_probabprime')} | "
          f"{rs('gmpz_stronglucas')} | {rs('fmpz_is_probabprime_lucas')} | {rs('strong_test_wide_base')} |")
