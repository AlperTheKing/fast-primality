# speedup: a faster primality test for one large odd N (not tied to RH)

Started 27 Nov 2026 from the end state of `../grhprime` (read-only here; its final report is `../grhprime/impl-r2/REPORT_2b2.md`). Work in progress.

## Goal

A primality test for a single odd N of 512 to 16384 bits that is faster than today's libraries and literature, measured, with the guarantee of every method stated. Targets on this machine (Apple M4 Max, single P-core), in units of one `mpz_powm` with a full-width base:

| Method | Guarantee | Units |
|---|---|---|
| grhprime combined (`impl-r2 --method best`) | worst case <= 1e-4: short-base branches assuming GRH, SQFT3 branch by an unrefereed preprint | 2.3-2.7 (N = 1 mod 8), 2.9-3.4 otherwise |
| SQFT3 (Seysen 2005, unrefereed preprint) | worst case 4.8e-5, unconditional | 2.9-3.7 |
| 7 Miller-Rabin rounds | worst case 6.1e-5 | 7.0-7.2 |
| FLINT `fmpz_is_probabprime` (BPSW) | none proven; no counterexample known | 2.4-3.1 |
| GMP `mpz_probab_prime_p(N, 24)` (BPSW) | same | 3.2-4.9 |

The ranges are over the prime rows, 512 to 16384 bits, of `../grhprime/impl-r2/bench/results-2b2/single/tables.md` (section "Ratio to the wide unit, from cycles"). The title of this file and the factor of ten below are targets, not results.

The target was raised on 27 Nov: a jump of the order of 10x over the libraries, by any route (not only RH).

## Hardware facts measured here (27 Nov)

The figures of this section are from single runs of the programs in `micro/` while other jobs were running; their outputs were not stored, so treat them as indicative.

- P-core integer multiply: `mul` and `umulh` each 3 per cycle, latency 3 cycles. Peak 1.5 64x64->128 products per cycle (0.667 cycles per limb product).
- Integer add throughput about 7 per cycle; a serial carry chain 1 cycle per `adcs`.
- GMP 6.3 on this core: `mpn_sqr` 16 limbs 253 cycles, 32: 846, 64: 2653; `mpn_mul_n` 16: 320 (1.25 c/product), 64: 3102; `redc_1` 16: 367, 32: 1266, 64: 5581 (1.36 c/product, twice the squaring at 64 limbs); `sqr + redc_1` 16: 609, 32: 2102, 64: 8334. So GMP and the grhprime kernel run at 45-55 % of the multiplier peak.
- Naive C prototype of fused multi-stream CIOS (`micro/ilp.c`), cycles per Montgomery product: n = 16 limbs 911 (1 stream) -> 693 (2) -> 619 (3) -> 608 (4); n = 32: 4819 -> 2576 -> 2450. Interleaving independent products with the same modulus recovers idle multiplier capacity.
- SME (streaming, SVL 512 bits): `smstart`/`smstop` 36 cycles; UMOPA u16->u64 4-way: 1 per cycle (256 16x16 MACs per cycle, about 10x the scalar multiplier), latency 4; FMOPA f64 1 per cycle; streaming SVE vector ALU ops (add, lsr, and, ext, tbl) 1 per cycle, latency 3; MOVA ZA->Z 0.5 per cycle single, 1 vector per cycle multi-vector; ADD into ZA array 4 vectors per cycle; LD1D x4 4 vectors per cycle; STR ZA 36 cycles. First estimate from these rates: no gain at <= 2048 bits, about 1.7x at 4096, 3-4x at 16384. The prototypes below showed that this estimate was too low.

## Work packages

| WP | Who | Folder | What |
|---|---|---|---|
| A | Neon | `neon-ilp/` | kernel r3: multi-stream Montgomery arithmetic and exponentiation on the SME2 unit, with the scalar kernel as fallback |
| B | Codex | `codex-tests/` | BPSW-type tests and the 2^-128 validator on the kernel, decision-level harness vs FLINT/GMP/SQFT3/combined, correctness corpus, guarantees |
| C | Claude | `notes/`, `claude-check/` | guarantees and literature, adversarial checks, an independent checker for the kernel |
| E | Codex (second run) | `codex-lit/` | literature scan beyond RH and the search for a route to 10x: `SURVEY.md`, `FLOOR.md`, `IDEAS.md` |

## Measurement protocol (from grhprime)

Process cycle counters (`proc_pid_rusage`, `ri_cycles`) next to thread CPU time; methods interleaved; 16 stack offsets; minima and medians; release profile opt-level 3, thin LTO, codegen-units 1 in the root crate; avoid scratch buffers straddling 16 KiB pages; record the load average, because other jobs run on the machine.

## SME2 prototypes (27 Nov, 18:00)

Prototypes in `neon-ilp/micro_bench/`, checked against GMP; single runs at a load average of about 5:

- A k-limb product through the SME2 outer-product unit ("Mapping B", checked against `mpn_mul_n`), cycles in steady state inside streaming mode, the Toeplitz build of one operand not included: k = 16: 165 (GMP `mpn_mul_n` 320); 32: 342 (1057); 64: 921 (3106); 128: 2350 (10598); 256: 6739 (32493). That is 1.9x at 1024 bits, 3.1x at 2048, 3.4x at 4096, 4.8x at 16384.
- The multiplier itself is far from the limit: a Montgomery squaring needs 24 k^2 digit products (8 k^2 for the square by symmetry, 16 k^2 for the reduction), 0.094 k^2 cycles at the UMOPA rate, against 2.0 k^2 (k = 16) to 1.1 k^2 (k = 256) cycles in GMP. The prototype spends most of its time in the streaming vector ALU (one operation per cycle).
- A shared-modulus reduction for 8 residues at once ("Mapping A", one residue per lane). Working cost model for a step of m <= 8 products: m P(k) + R(k).
- Crossing between the scalar core and the SME unit is expensive (round trip about 270 cycles; a scalar load of bytes the SME unit just stored 140 to 165 cycles), so only whole loops can run in streaming mode.
- Capacity of the SME units of the whole machine (`micro/sme_load.c`, raw output in `micro/sme_load_results.txt`; k = 64, 6 million products per process): 1 process 241 ns per product; 2 processes 238 ns each; 3: 318; 4: 364 on average; 6: 492; 8: 626; 12: 887. Total throughput saturates at about 3.3 times one process, so SME work spreads over at most about three units, not over twelve cores.

Consequences: SME2 is the main engine of kernel r3 (scalar code is the fallback for small sizes and for hosts without SME2), and only whole-loop functions (`pow_limb_multi`, `pow_wide_multi`, `lucas_v_q1`, `bpsw_core`) can be fast.

## Kernel r3, first snapshot (27 Nov, 19:20)

`neon-ilp/snapshots/p1/` is the first frozen state of kernel r3: `pow_limb_multi`, `pow_wide_multi`, `mont_sqr_multi`, `mont_mul_multi` for 1 to 8 residues modulo the same N. `neon-ilp/READY_P1` has its status and its end-to-end table (whole calls from Rust, including entering and leaving streaming mode, operand transforms and conversions; a quick run at a load average of 8 to 9). Cycles per exponentiation relative to `mpz_powm` (full-width base), with one-limb bases and eight residues at once: 1.4x at 1024 bits, 2.7x at 2048, 4.7x at 4096, 6.1x at 8192 and at 16384; with one residue 1.3x, 1.2x, 2.0x, 2.9x, 3.4x. With full-width bases and eight residues: 1.4x, 2.7x, 4.5x, 5.7x, 5.7x.

Independent checks of that snapshot (`claude-check/`):

- `r3check` with `--features p1`: 10568 records with adversarial moduli against Python-integer results, no failure (output in `claude-check/r3check_p1.txt`); six copies at once on the two larger files, 20400 records, no failure.
- `time_multi` (wall-clock minima, load average about 6, output in `claude-check/time_multi_p1.txt`): with 64-bit bases, eight residues at once are 1.2x, 2.3x, 4.4x, 5.4x, 5.6x faster per exponentiation than `mpz_powm` with a full-width base at 1024, 2048, 4096, 8192, 16384 bits; one residue 1.2x, 1.1x, 1.6x, 2.4x, 2.9x.

No primality decision has been measured on this kernel yet.
