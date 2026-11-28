# Measurements on an Apple M5 Max

The measurements elsewhere in this repository were taken on an Apple M4 Max. This folder holds runs of the same programs on an Apple M5 Max (Mac17,10: 6 "Super" and 12 "Performance" cores, Darwin 27.2.0, rustc 1.100.1, GMP 6.3.0) on 27 November 2026, so that the two chips can be compared.

Other jobs were running on the machine during every run; the load averages are written in each file. Each figure comes from one or two runs, so differences of a few percent mean nothing.

## What the chip reports

`hw.optional.arm.FEAT_SME2`, `FEAT_SME2p1`, `FEAT_SME_I16I64` and `FEAT_SME_F64F64` are 1, and `hw.optional.arm.sme_max_svl_b` is 64 (512-bit streaming vectors). The SME2 path of kernel p1 is therefore active on this machine (`sme2_available() = true`).

## Comparison

The M4 Max column is taken from files of this repository: the rates per instruction from `../README.md` (single runs whose output was not stored), the rest from `../micro/sme_load_results.txt` and `../claude-check/time_multi_p1.txt`. The M4 Max was not measured again.

| | M4 Max | M5 Max |
|---|---|---|
| UMOPA u16 to u64, highest core tier | 1 per cycle, latency 4 | 1.00 cycles, latency 4.0 |
| FMOPA f64 | 1 per cycle | 1.00 cycles |
| vector add in streaming mode | 1 per cycle, latency 3 | 1.00 cycles, latency 3.0 |
| SMSTART and SMSTOP together | 36 cycles | 36 cycles |
| scalar `mul` | 3 per cycle, latency 3 | 3 per cycle, latency 3 |
| clock while in streaming mode | 3.83 GHz (922.7 cycles in 241.0 ns) | 4.19 to 4.26 GHz |
| `sme_load 64 6000000`, one process | 241.0 ns per product | 227.4 ns |
| the same, two processes at once | 237 and 239 ns: 2.02 times one process | 313 and 324 ns: 1.43 times |
| the same, twelve processes at once | 3.30 times one process, 13.7 products per microsecond | 2.47 times, 10.9 products per microsecond (2.54 times with eighteen) |

`time_multi` (`pow_limb_multi` with eight residues, 64-bit bases, wall-clock minimum, per exponentiation):

| Bits | 1024 | 2048 | 4096 | 8192 | 16384 |
|---|---|---|---|---|---|
| M4 Max, ms | 0.160 | 0.554 | 2.27 | 10.99 | 60.97 |
| M5 Max, ms | 0.172 | 0.512 | 2.07 | 9.98 | 55.59 |
| M4 Max, `mpz_powm`, ms | 0.195 | 1.292 | 9.86 | 59.09 | 342.2 |
| M5 Max, `mpz_powm`, ms | 0.191 | 1.286 | 7.73 | 50.64 | 293.0 |
| M4 Max, times faster than `mpz_powm` | 1.21 | 2.33 | 4.35 | 5.38 | 5.61 |
| M5 Max, times faster than `mpz_powm` | 1.11 | 2.51 | 3.74 | 5.07 | 5.27 |

What this shows:

- Counted in cycles, the SME2 unit of the highest core tier behaves as on the M4 Max. In time, one process is 6 percent faster in the load test and 8 to 9 percent faster in `pow_limb_multi` from 2048 bits up.
- GMP's scalar `mpz_powm` gained more than that at 4096 bits and above (14 to 22 percent), so the ratio to `mpz_powm` is a little lower there than on the M4 Max.
- The machine as a whole delivers less SME2 work than the M4 Max. Two processes do not both run at full speed, and twelve reach 2.47 times one process against 3.30. A reading that fits these numbers is one full-speed unit for the six Super cores and slower units for the two clusters of Performance cores; this is an inference from the timings, not something taken from documentation.
- At background quality of service the thread runs on the lowest core tier at about 2 GHz, and the outer products take 4 cycles each instead of 1 (`sme_probe_results.txt`). SME2 work has to run at a high quality of service.
- The 1024-bit column of `time_multi` moved between the two runs on this machine (see `time_multi_p1.txt`); it should not be read closely.

## Tests

The test suites of the two kernel crates pass on this machine at commit 500bdda, which contains the fix of `mont_sqr_multi` and `mont_mul_multi` described in `../neon-ilp/READY_P1`: `../neon-ilp/snapshots/p1` 5 of 5 and 5 of 5, `../../grhprime/neon-kernel-r2` 5 of 5 (`tests.txt`). The program `grhprime/impl-r2` was not built here, because FLINT and `pkg-config` are not installed on this machine.

## Files

| File | Content |
|---|---|
| `sme_load_results.txt` | output of `../micro/sme_load 64 6000000`, started 1 to 18 times at once, in the layout of `../micro/sme_load_results.txt` |
| `time_multi_p1.txt` | output of `time_multi` from `../claude-check/r3check`, two runs |
| `sme_probe.c`, `sme_probe.S` | a small probe written for this comparison: rates of single instructions, and N processes running an outer-product loop at once |
| `sme_probe_results.txt` | its output at the highest and at the lowest core tier, and for 1 to 18 processes |
| `tests.txt` | results of the test suites |

## Running the same on another machine

```sh
# load test (see the header of ../micro/sme_load.c)
cc -O2 -march=armv9-a+sme2+sme-i16i64 -c ../neon-ilp/micro_bench/proto_sme_nobr.S -o proto_sme_nobr.o
cc -O2 -march=armv9-a+sme2+sme-i16i64 ../micro/sme_load.c proto_sme_nobr.o -o sme_load
for i in 1 2; do ./sme_load 64 6000000 & done; wait

# timing of pow_limb_multi
(cd ../claude-check/r3check && cargo build --release --offline --locked --features p1 && target/release/time_multi)

# probe
cc -O2 -c sme_probe.c -o sme_probe_c.o
cc -c -march=armv8.5-a+sme2+sme-i16i64+sme-f64f64 sme_probe.S -o sme_probe_s.o
cc sme_probe_c.o sme_probe_s.o -o sme_probe
./sme_probe single
PROBE_QOS=bg ./sme_probe single
./sme_probe load 8
```

Running `sme_probe` on the M4 Max would give its rates per instruction in stored form, which this repository does not have yet.
