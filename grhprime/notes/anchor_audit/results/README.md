# Raw results of the anchor audit

Produced on 27 Nov 2026 by the programs in the parent directory. Report: `notes/anchor_audit.md`.

| file | produced by | content |
|---|---|---|
| `brute_lt200000.txt.gz`, `brute_200000_500000.txt.gz` | `run_brute.sh` (`brute LO HI`) | one line per odd composite N, brute force over every unit |
| `brute_selected.txt` | `brute N N+1` for seven N | same format |
| `brute_summary_lt500000.txt` | `brute_summary.py` on the two brute files | maxima per procedure |
| `crosschecks.txt` | shell | SHA-256 of the brute files and of the identical `structsweep dump` outputs, line counts, timings |
| `structsweep_lt1e9/summary.txt` | `structsweep sum` on four ranges, merged by `postprocess.py` | counters (`C`) and maxima (`T`) for all odd composites below 10^9 |
| `structsweep_lt1e9/records.txt` | same | every composite whose applicable procedure accepts with probability >= 1e-7, and every Carmichael number |
| `structsweep_lt1e9/tables.md` | `postprocess.py` | tables derived from the two files above |
| `carm3_p1009_20000.txt.gz` | `carm3 1009 20000` | all Carmichael numbers pqr with smallest prime factor in [1009, 19997]: `p q r N` |
| `families.md` | `families.py carm3_1009_20000.txt` (the gunzipped list above) | structured families |
| `rough_carmichael.txt` | `rough_carmichael.py 100`, `rough_carmichael.py 1000` | Carmichael numbers whose (p_i - 1)/2 have no small odd prime factor |
| `prime_certification.txt` | `trialdiv` | trial-division certificates for the prime factors quoted in `families.md` and `rough_carmichael.txt` |
| `coset_checks.txt` | `naive_check.py --cosets 5000 8911 18721 29341 31417` | explicit coset and subgroup checks |
| `phi_exact_selftest.txt` | `phi_exact.py` on the brute output below 20000 | agreement of the Python counting methods with `brute.c` |
| `transfer_check.txt` | `transfer_check.py` | transfer inequalities, extremal laws, numerical bounds |
| `limit_check.txt` | `limit_check.py` | constants of `limit.md`, image sizes, rounds table, the example 8911 |
| `simulate.txt` | `simulate.py` | Monte Carlo acceptance frequencies of the procedures as worded in SPEC 2.4 against the exact values |

## Line formats

`brute` and `structsweep dump` (identical):

    N s phi L M F Fp [ | k nanch W cmin cmax S2 S3 S4 ]...

with N - 1 = 2^s d; phi = number of units; L = number of strong liars; M = number of units with Jacobi symbol -1; F (Fp) = number of units with Jacobi symbol -1 (+1) and a^((N-1)/2) = -1. When F > 0, one block per level k = min(s, 10), ..., 2 for the anchored test with z = a^((N-1)/2^k) over the units with Jacobi symbol -1: nanch = number of distinct anchors; W = sum of cnt(z1) over anchors (equals F); cmin, cmax = smallest and largest size of the later-round accepting set over the anchors; S_m = sum over anchors of cnt(z1) c(z1)^(m-1). The exact acceptance probability of the m-round level-k test is S_m / M^m (Phi4: level 2, m = 4; Phi8: level 3, m = 3).

`structsweep sum`, merged:

    R N (N mod 8) r factorisation spf sq tri q16 carm s phi L M F c2 c3 P
    T procedure trial-division-bound level eligible maximum firstN count
    C counter value

In `R` lines sq, tri, q16 flag "N is a square", "8N+1 is a square", "16N+9 is a square"; carm flags Carmichael numbers; c2, c3 are the later-round accepting-set sizes at levels 2 and 3; P is the acceptance probability of the applicable procedure as a decimal. In `T` lines the trial-division bound 1 means none; level 0 = square screen only, 1 = also 8N+1, 2 = also 16N+9 for N = 1 (mod 8); for S7 the maximum is the liar density per round, for Phi4 and Phi8 the full acceptance probability.
