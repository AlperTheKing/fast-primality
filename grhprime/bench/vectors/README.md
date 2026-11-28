# grhprime test-vector corpus

This corpus was built independently of the implementation: nothing under `grhprime/impl/` was read or used. It is meant to exercise SPEC.md sections 2, 5 and 6: the three branches (Phi8 for N = 1 mod 8, Phi4 for N = 5 mod 8, S7 for N = 3 mod 4), the exact pre-screens, the rule that a prime is never rejected, and composites with many strong liars.

**Status:** `verify_vectors.py` passes on the whole corpus (see `verify_output.txt`). It covers 127 records.

## Counts

| file | records | contents |
|---|---:|---|
| `primes.jsonl` | 64 | 63 certified primes plus the Proth prime P (below) |
| `semiprimes.jsonl` | 10 | balanced semiprimes, 2 at each size 1024, 2048, 4096, 8192, 16384 |
| `families.jsonl` | 12 | p(2p-1) and p(4p-3), 2 of each at 1024, 2048, 4096 |
| `kfamily.jsonl` | 6 | p*q with q-1 = k(p-1), k = 3, 5, 7, at 1024 and 2048 |
| `carmichael.jsonl` | 14 | 4 Chernick, 3 large with every factor 3 mod 4, the 6 smallest with every factor 3 mod 4, and Arnault's 397-digit number |
| `prime_powers.jsonl` | 8 | p^2 and p^3, 2 of each at 1024 and 2048 |
| `psi.jsonl` | 13 | psi_1 .. psi_13 (least strong pseudoprimes to the first k prime bases) |
| **total** | **127** | |

Each record also has a file `dec/<id>.txt`: the decimal value and one newline. There are 127 such files.

### The primes, in detail

All primes have their top bit set, so `bits` is exactly the size. Three primes per size and class:

| class (id tag) | condition | branch | 1024 | 2048 | 4096 | 8192 | 16384 |
|---|---|---|---:|---:|---:|---:|---:|
| `v3` | N = 1 mod 8, v2(N-1) = 3 exactly | Phi8 | 3 | 3 | 3 | 3 | 3 |
| `m5` | N = 5 mod 8 | Phi4 | 3 | 3 | 3 | 3 | 3 |
| `m3` | N = 3 mod 8 | S7 | 3 | 3 | 3 | 3 | 3 |
| `m7` | N = 7 mod 8 | S7 | 3 | 3 | 3 | 3 | 3 |

At 2048 bits there are three more Phi8 primes, with v2(N-1) = 4, 6 and 10 (`prime_2048_v4_0`, `_v6_0`, `_v10_0`).

The last entry is `proth_653M_2e1536`: P = 653 * M * 2^1536 + 1, where M is the product of the odd primes from 3 to 997 (every odd prime up to 1004). It has 2924 bits and N = 1 mod 8. Its certificate is Proth's theorem with base 1019: 1019^((P-1)/2) = -1 (mod P), and 653*M < 2^1536. An earlier program wrongly rejected this prime.

All 12 primes at 16384 bits were produced, so nothing at that size had to be cut.

## Record format

Every line of a `.jsonl` file is one JSON object with these fields:

- `id`, `bits`, `mod8`, `kind`.
- `hex`: lowercase hex, no prefix.
- `sha256_hex`: SHA-256 of the `hex` string.
- For primes: `certificate` and `v2_nm1`.
- For composites: `factors`, a list of `{p, e, certificate}`, plus `strong_liar_count` (an exact integer, stored as a decimal string), `strong_liar_density` and its definition.
- Extra fields where they apply: `family`, `relation`, `k`, `carmichael`, `all_factors_3mod4`, `strong_pseudoprime_to_bases`, `minimality`, `source`.
- For generated items: `seed`, `gen_cmd`, `gen_stats` and `gen_wall_seconds`.

**Strong-liar density.** This is the number of bases a in [1, N-1] for which N passes the strong probable-prime test, divided by N-1. The count is exact, from Monier's formula applied to the factorization. Above about 1000 bits the float density underflows to 0.0, so use `strong_liar_count` for those records. For N < 2*10^6 the verifier also counts the liars by brute force over every base.

Some values of note: the large Carmichael numbers whose factors are all 3 mod 4 have density 1/4 (`carm3m4_*`, and Arnault's number too). The k-family has density 1/(2k), and p(2p-1) with p = 3 mod 4 has 1/4.

## Certificates

Certificates are nested JSON (see the docstring of `verify_vectors.py`):

- **`pocklington`**: q | n-1, F = prod q^e with F^2 > n, and each q is itself certified. For each q there is a witness a with a^(n-1) = 1 and gcd(a^((n-1)/q) - 1, n) = 1.
  - The generated primes use Maurer's form: n - 1 = A * c * Q, where Q is a certified prime with Q^2 > n and c is a random cofactor of about n/2 bits that is never factored. So N-1 is not smooth: it has one prime factor slightly above sqrt(N), and the rest is generic.
  - Each Q is certified recursively the same way, down to a prime below 2^32. A chain at 16384 bits has about 10 levels.
- **`trial_division`**: n < 2^40, and no divisor up to isqrt(n). The generated chains end below 2^32. This type is also used for the small factors of psi_k and of the small Carmichael numbers. Factors of psi_12 and psi_13 above 2^40 get a full-factorization Pocklington certificate instead.
- **`proth`**: used only for P.
- **`flint_is_prime`**: used only for the three factors of Arnault's number (see below). This is a library proof: FLINT 3.5.0 `fmpz_is_prime` returned 1. It is **not** a certificate that `pow()` alone can re-check. It is the only place in the corpus that relies on a library primality routine.

## How it was generated

Fixed seeds are used throughout. Every generator seed is the first 4 bytes of SHA-256 of the job name, and each record stores its seed and the exact command. The machine load average was 170 to 220 during the build, and at most 4 of these processes ran at once.

1. Build the helpers:

   ```
   cc -O2 -o tools/gen tools/gen.c $(pkg-config --cflags --libs gmp)
   cc -O2 -o tools/psi_search tools/psi_search.c
   cc -O2 -o tools/factor_smooth tools/factor_smooth.c $(pkg-config --cflags --libs flint gmp)
   cc -O2 -o tools/flint_prove tools/flint_prove.c $(pkg-config --cflags --libs flint gmp)
   ```

2. Run `python3 tools/build_corpus.py --only primes,semiprimes,families,kfamily,carmichael,prime_powers`.
   - It runs `tools/gen` with 4 workers, caches each run in `raw/<job>.txt`, then assembles the JSONL and `dec/` files. `--assemble-only` repeats just the assembly step.
   - `tools/gen` (C/GMP) finds a certified Q, then sieves c (primes up to min(256*bits, 2^22)) so that every linear form n_i = A*u_i*c*Q + 1 is prime. Each candidate gets a Fermat test and Pocklington witnesses, with the same Q certifying every form. The families are built as follows:

   | family | how it is built |
   |---|---|
   | p(2p-1) | forms (1, 2) with p = A*m+1 |
   | p(4p-3) | forms (1, 4) |
   | k-family | forms (1, k), p = 3 mod 4 |
   | Chernick | A = 6, forms (1, 2, 3) |
   | Carmichael, all factors 3 mod 4 | (M+1)(3M+1)(5M+1) with M = 2m and m = 21 mod 30. This is Carmichael whenever all three factors are prime, and each factor is then 3 mod 4 |

   - For p(2p-1) and p(4p-3), variant `_0` has p = 3 mod 4 and variant `_1` has p = 9 mod 16. So `p4p3_*_1` has N = 1 mod 8 and is caught by the 16N+9 screen. Every p(2p-1) is triangular, so the 8N+1 screen catches it.
   - The 6 smallest Carmichael numbers with all factors 3 mod 4 (8911, 1024651, 1152271, 1773289, 5481451, 8830801) come from an exhaustive smallest-prime-factor sieve below 10^7.

3. Arnault's number: N = p1 * (313(p1-1)+1) * (353(p1-1)+1), 397 digits.
   - p1 is the 131-digit prime 2967449566...3168782883. Its digits come from factordb.com entry 1100000000708879917, the 131-digit factor of entry 1100000000708885054.
   - Source of the construction: F. Arnault, *Constructing Carmichael numbers which are strong pseudoprimes to several bases*, J. Symbolic Comput. 20 (1995) 151-161.
   - Verified by computation:
     - all three factors are prime, by FLINT `fmpz_is_prime` (`tools/flint_prove`, output in `raw/arnault_flint_output.txt`);
     - the Korselt criterion holds;
     - N is a strong pseudoprime to every prime base below 307. The verifier re-checks this with `pow()`, and also records that base 307 fails.
   - A pow()-checkable N-1 certificate was attempted with `tools/prove_arnault.py`. p1-1 = 2*3*7*19*31*733*Q with Q of 121 digits, and Q-1 has a 95-digit cofactor. ECM on the next level did not finish in 80 minutes, so that attempt was stopped and the FLINT proof was used instead.

4. psi_k values are from OEIS A014233 and the literature (Jaeschke 1993; Zhang and Tang 2003; Sorenson and Webster 2017). For every psi_k, the verifier checks by computation:
   - the factorization;
   - that N is a strong pseudoprime to each of the first k prime bases;
   - whether it passes the (k+1)-th base.

   Minimality is handled as follows:
   - **psi_1 and psi_2:** the verifier itself re-checks minimality exhaustively in pure Python.
   - **psi_1, psi_2 and psi_3:** `tools/psi_search` (all odd n, base-2 strong test, then trial division, then bases 3, 5, 7, ...) confirmed minimality in three ranges. Output: `raw/psi_part*.txt`, combined in `raw/psi_search.txt`.
   - **psi_4: not fully verified.** The search covered every odd n < 2941343634 and found no composite passing bases 2, 3, 5 and 7. The last range was stopped at the time limit before reaching psi_4 = 3215031751.
   - **psi_5 to psi_13:** minimality is cited, not verified.

5. Run `python3 verify_vectors.py > verify_output.txt`. It uses only built-in integers and `pow`, plus re-running `tools/flint_prove` for the Arnault factors if it is built.

## Timings

All times are wall clock under load average 170 to 220.

- **Generator runs:** about 72 minutes for all 116 runs, with 4 workers in parallel. The runs add up to 15430 s of wall time.
- **Each 16384-bit prime:** 250 to 1950 s wall, or 41 to 357 s of CPU time, over 270 to 1210 Fermat/Pocklington tests.
- **Each 8192-bit prime:** about 1 to 3 minutes.
- **Everything at 4096 bits or less:** under 1 minute per item.
- **psi search:** about 2 hours on 3 processes.
- **Verifier:** 682 s for the full corpus. Its summary line: `SUMMARY: 127 records, 1005 pow()-checkable primality certificates verified, 3 library proofs (FLINT, Arnault factors), 0 failures`.

## Not produced, or only partly

- **A Carmichael number above 4096 bits with all factors 3 mod 4.** A 6144-bit attempt (job `carm3m4_6144_0`, seed 2995832027) was stopped after its 30-minute limit, so the largest such number in the corpus has 4096 bits.
- **A pow()-checkable certificate for Arnault's factors.** A FLINT library proof is used instead, as described above.
- **Minimality of psi_4:** only partly checked, as described above. Minimality of psi_5 to psi_13 is not checked by computation.
- **The j(4j+3) family** was not requested and is not included.

## Layout

| path | contents |
|---|---|
| `tools/gen.c` | C/GMP prime generator |
| `tools/build_corpus.py` | job list, runs the generator, assembles the files |
| `tools/psi_search.c` | psi minimality search |
| `tools/factor_smooth.c`, `tools/prove_arnault.py` | the abandoned ECM certificate attempt |
| `tools/flint_prove.c` | FLINT primality proof for the Arnault factors |
| `raw/` | generator outputs and logs |
| `dec/` | decimal files |
| `verify_vectors.py`, `verify_output.txt` | the verifier and its output |
