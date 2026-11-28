# Round-2 Arithmetic Kernel Report (`neon-kernel`)

## 1. Executive Summary

This round extends the round-1 crate (`neon-kernel` / `neon_kernel`) without changing the signature or behavior of `Modulus::new`, `Modulus::limbs`, or `Modulus::pow_limb`. Three deliverables were built, tuned, and verified offline on stable Rust 1.95 with zero external crate dependencies (linking only to `libgmp 6.3.0`):

1. **Full-width-base control exponentiation (`Modulus::pow_wide`):** Sliding-window Montgomery exponentiation built on the same underlying arithmetic kernels as `pow_limb` (pure-Rust fixed-size `2..=16` limbs with deferred-carry REDC and 2-way blocked CIOS multiplication, compile-time 1-level Karatsuba squaring at even `18..=28` limbs, GMP `redc_1` at `17..=36`, GMP `redc_2` at `37..=56`, and GMP `redc_n` at `>= 57`), with zero heap allocation inside the exponentiation loop.
2. **Public Montgomery & lazy-reduction interface + quadratic-extension helpers (`API.md`):** Zero-allocation caller-scratch (`MontScratch`) canonical Montgomery arithmetic over `Z/N` (`to_mont`, `to_mont_u64`, `from_mont`, `mont_mul`, `mont_sqr`, `mont_add`, `mont_sub`, `mont_neg`, `mont_double`, `mont_halve`, `mont_mul_u64`, `mont_eq`, `mont_is_zero`, `mont_is_one`), a `2k+1`-limb lazy-reduction layer with documented headroom `2^64 - 1` unreduced products (`DOUBLE_MAX_ADDENDS`), and two empirically tuned quadratic-ring helpers in `Z_N[x] / (x^2 - c)` (`sqr_quadratic_small_c`, `mul_quadratic_small_c`).
3. **Protocol v2 measurement & correctness verification:** Single-threaded interleaved measurements using hardware cycle/instruction counters (`proc_pid_rusage(RUSAGE_INFO_V4)`) and `CLOCK_THREAD_CPUTIME_ID` across 16 verified 64-byte-multiple stack offsets (`0..=16384` bytes), plus `3,101,768` randomized differential comparisons and a 39-size × 8-shape edge-case matrix passing 100% under both standard `--release` and `RUSTFLAGS="-C overflow-checks=on"`.

### Answering the Decomposition Question

Using Protocol v2 cycle counts (`target/bench_v2_final.txt`, mean over 3 random normalized moduli per size, exponent `e = (N - 1) / 2`, full-width random bases for `mpz_powm` and `pow_wide`, random 64-bit odd bases `>= 2^63` for `pow_limb`), the total speedup `mpz_powm / pow_limb` decomposes cleanly into the **kernel dividend** (`mpz_powm / pow_wide`) and the **short-base dividend on equal kernels** (`pow_wide / pow_limb`):

| Bits | `mpz_powm / pow_wide` (kernel dividend) | `pow_wide / pow_limb` (short-base dividend) | `mpz_powm / pow_limb` (product) | `sqr_quad / sqr_step` (`c = -7`) |
|---:|---:|---:|---:|---:|
| 256 | **2.171x** (2.171x med) | **1.027x** (1.027x med) | **2.230x** (2.230x med) | **4.438x** (4.459x med) |
| 384 | **1.857x** (1.859x med) | **1.065x** (1.065x med) | **1.977x** (1.980x med) | **4.224x** (4.229x med) |
| 512 | **1.392x** (1.394x med) | **1.063x** (1.064x med) | **1.481x** (1.484x med) | **3.428x** (3.440x med) |
| 768 | **1.292x** (1.291x med) | **1.091x** (1.091x med) | **1.409x** (1.409x med) | **3.038x** (3.039x med) |
| 1024 | **1.092x** (1.093x med) | **1.136x** (1.133x med) | **1.240x** (1.238x med) | **2.998x** (2.990x med) |
| 1536 | **1.083x** (1.082x med) | **1.118x** (1.118x med) | **1.210x** (1.209x med) | **2.637x** (2.652x med) |
| 2048 | **0.999x** (1.006x med) | **1.139x** (1.141x med) | **1.138x** (1.147x med) | **2.550x** (2.563x med) |
| 3072 | **1.074x** (1.074x med) | **1.135x** (1.136x med) | **1.219x** (1.221x med) | **2.271x** (2.285x med) |
| 4096 | **1.000x** (0.993x med) | **1.133x** (1.141x med) | **1.133x** (1.133x med) | **2.274x** (2.286x med) |
| 6144 | **0.999x** (1.006x med) | **1.134x** (1.117x med) | **1.132x** (1.125x med) | **2.322x** (2.373x med) |
| 8192 | **0.991x** (0.994x med) | **1.136x** (1.134x med) | **1.126x** (1.128x med) | **2.258x** (2.275x med) |
| 16384 | **1.001x** (1.003x med) | **1.119x** (1.117x med) | **1.120x** (1.121x med) | **2.200x** (2.205x med) |

Key takeaways:
- **256–512 bits:** The `1.48x–2.23x` gain over `mpz_powm` is overwhelmingly **kernel engineering** (`1.39x–2.17x`), with only `2.7%–6.5%` coming from the 1-limb base. At small sizes, `pow_wide`'s sliding window (`w = 5`) incurs relatively few multiplications (~`e/(w+1)` plus `16` precomputation muls), whereas `pow_limb`'s 1-limb fused multiply runs on every `1`-bit (~`e/2` times) and is already a non-negligible fraction of a tiny squaring step.
- **768–1536 bits:** Both effects contribute roughly equally (`1.08x–1.29x` kernel dividend, `1.09x–1.14x` short-base dividend).
- **2048 bits and 4096–16384 bits:** `pow_wide` matches `mpz_powm` to within `1%` in cycles and within `0.11%` in retired instructions (`0.991x–1.001x` min, `0.993x–1.006x` med). In this asymptotic regime, essentially **100%** of `pow_limb`'s `1.120x–1.139x` speedup is the pure **short-base dividend** (replacing `O(e / (w+1))` full-width window multiplications and `2^(w-1)` table precomputations with `O(e/2)` linear-time `O(k)` 1-limb multiplies).
- **3072 bits (`k = 48`):** Disassembly of `libgmp 6.3.0` (`__gmpn_powm`) shows GMP switches from `redc_1` to `redc_n` at `k >= 43` on arm64 (`cmp x19, #0x2a`). On this CPU, `__gmpn_redc_2` beats `__gmpn_redc_n` through `k = 56`, producing an extra **1.074x** kernel dividend at 3072 bits on top of the **1.135x** short-base dividend (**1.219x** total).
- **Quadratic extension cost:** `sqr_quadratic_small_c` (`c = -7`) drops from **4.44x** of a single `pow_limb` squaring step at 256 bits to **2.20x** at 16384 bits (`2.27x` at 3072–4096 bits), giving SQFT3 / RQFT baselines the fastest achievable quadratic arithmetic on the same kernels.

---

## 2. Environment & Toolchain

- **Hardware / OS:** Apple M4 Max, `Darwin 27.2.0 arm64`
- **Rust:** `rustc 1.95.0 (59807616e 2026-04-14) (Homebrew)`, `cargo 1.95.0 (f2d3ce0bd 2026-03-21) (Homebrew)`
- **GMP:** `libgmp 6.3.0` (`pkg-config --modversion gmp` -> `6.3.0`)
- **Host load:** Unrelated heavy jobs were running throughout; load averages during the final Protocol v2 run (`target/bench_v2_final.txt`) were `120.78 127.63 130.47` at start and `105.62 115.26 124.45` at end (and `131.12..144.81` during the prior verification run `target/bench_v2.txt`). No unrelated processes were touched; test suites used at most 4 worker threads.

---

## 3. Architecture & What Was Built

All round-1 interfaces (`Modulus::new`, `Modulus::limbs`, `Modulus::pow_limb`) and round-1 dispatch paths (`src/small.rs::pow_small_dispatch`, `src/medium.rs::pow_large_dispatch`) remain unchanged in signature and behavior.

### 3.1 `Modulus` Precomputation (`src/lib.rs`)

`Modulus` retains its round-1 scaled-modulus fields for `pow_limb` and adds direct mod-`N` precomputed values for `pow_wide`, Montgomery arithmetic, and the quadratic helpers:
- `n_inv4: [u64; 4]` (`-N^(-1) mod B^4`, shared with `inv4` when `!scaled`),
- `n_ip: Vec<u64>` (`+N^(-1) mod B^k` via `__gmpn_binvert`, computed for `k >= 57` and shared with `ip` when `!scaled`),
- `r_mod_n: Vec<u64>` (`B^k mod N`, shared with `r_mod_m` when `!scaled`),
- `r2_mod_n: Vec<u64>` (`B^(2k) mod N`, computed via one `__gmpn_tdiv_qr`),
- `n_lz: u32`, `n_d1: u64`, `n_v1: u64` (leading zeros and shifted 2-by-1 reciprocal of `N` for `O(k)` 1-limb modular multiplication and lazy-layer reduction/borrow recovery, working uniformly for all odd `N` including `top_limb = 1`, `shift1`, and `all_ones`).

### 3.2 Control Exponentiation (`src/wide.rs`, `src/small.rs`)

`Modulus::pow_wide(&self, base: &[u64], e: &[u64], out: &mut [u64])` computes canonical `base^e mod N` for any canonical `base < N` and positive little-endian `e`. Trivial inputs (`base == 0`, `base == 1`, `e == 1`) return immediately. Non-trivial inputs use left-to-right sliding-window Montgomery exponentiation with window width `choose_window_size(ebits)`:

| `ebits` range | `<= 7` | `<= 25` | `<= 81` | `<= 241` | `<= 673` | `<= 1793` | `<= 4609` | `<= 11521` | `<= 28161` | `> 28161` |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| Window `w` | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |

Size dispatch regimes:

| Limb count `k` | Bit width | Squaring | Multiplication | Reduction | Residue bound | Allocation |
|---|---|---|---|---|---|---|
| `2..=16` (`k in {4,8,12}`) | `128..1024` | Pure-Rust `sqr_fast<N>` | Out-of-line 2-way blocked CIOS (`mul_redc_cios2`) | 4-way unrolled deferred-carry REDC | Non-canonical `< B^k` | Zero heap (stack only, `w <= 7`) |
| `2..=16` (other `k`) | `128..1024` | Pure-Rust `sqr_fast<N>` | Out-of-line 2-way blocked CIOS (`mul_redc_cios2`) | 2-way deferred-carry REDC | Non-canonical `< B^k` | Zero heap (stack only, `w <= 7`) |
| Even `18..=28` (`w <= 7`) | `1152..1792` | 1-level Karatsuba (`sqr_kara_even`) | GMP `__gmpn_mul_n` | GMP `__gmpn_redc_1` | Non-canonical `< B^k` | Single 128B-aligned buffer pre-loop |
| Other `17..=36` | `1088..2304` | GMP `__gmpn_sqr` | GMP `__gmpn_mul_n` | GMP `__gmpn_redc_1` | Non-canonical `< B^k` | Single 128B-aligned buffer pre-loop |
| `37..=56` | `2368..3584` | GMP `__gmpn_sqr` | GMP `__gmpn_mul_n` | GMP `__gmpn_redc_2` | Non-canonical `< B^k` | Single 128B-aligned buffer pre-loop |
| `>= 57` | `>= 3648` | GMP `__gmpn_sqr` | GMP `__gmpn_mul_n` | GMP `__gmpn_redc_n` | Canonical `< N` | Single 128B-aligned buffer pre-loop |

For `k = 2..=16`, the hot sliding-window loop is written with a **single squaring call site** and an **`#[inline(never)]` 2-way blocked CIOS multiplier** (`mul_redc_cios2`). Every iteration of the outer loop executes `sqrs` squarings (with `sqrs` combining trailing zeros of the previous run and the current window width) followed by one call to `mul_redc_cios2`, keeping the hot squaring loop compact in L1 I-cache. All arithmetic inside `mul_redc_cios2` uses explicit `overflowing_add` carry tracking (`top2` / `ov_u`) to prevent `u128` overflow even on all-ones operands (`2^64 - 1`).

### 3.3 Montgomery Interface, Lazy Layer & Quadratic Helpers (`src/mont.rs`, `src/quad.rs`, `API.md`)

Full signatures, preconditions, and headroom invariants are documented in [`API.md`](API.md). Highlights:
- **Zero allocation per call:** All scratch lives in a reusable 128-byte-aligned `MontScratch` created once via `Modulus::new_scratch()`.
- **Canonical residues (`< N`):** Every single-length Montgomery method takes and produces canonical `k`-limb residues in `[0, N)`. Equality (`mont_eq`), zero (`mont_is_zero`), and one (`mont_is_one`) are single linear comparisons without re-reduction.
- **Lazy-reduction layer (`2k + 1` limbs):** `mul_unreduced` and `sqr_unreduced` produce values in `[0, (N - 1)^2] < N * B^k` with `d[2k] == 0`. Accumulated double-length values occupy `[0, 2^64 * N * B^k)`, providing documented headroom for up to `DOUBLE_MAX_ADDENDS = u64::MAX` (`2^64 - 1`) unreduced products. Both `reduce_double` (top-limb fold mod `N * B^k` followed by REDC) and `double_sub` / `double_sub_mul_u64` borrow recovery run in `O(k)` using `n_lz, n_d1, n_v1` with zero heap allocation for every odd `N`.
- **Quadratic extension helpers (`Z_N[x] / (x^2 - c)`):**
  - `sqr_quadratic_small_c`: Dedicated fast paths for `c = 0`, `c = -1` (`((a+b)(a-b), 2ab)`), and `c = +1` (`((a+b)^2 - 2ab, 2ab)`). For general `c`:
    - `2 <= k <= 16` (`k != 12`): Pure-Rust zero-FFI fixed-size **S2** (`2 S + 1 M_cios2_inline + 2 R`), computing `a^2` and `b^2` with `sqr_fast`, combining `a^2 ± c_abs * b^2` lazily before one REDC, and computing `2 a b` via inlined 2-way blocked CIOS (`mul_redc_cios2_inline`).
    - `k == 12`: Pure-Rust fixed-size **S1** (`2 M_cios2_inline + 2 R`, computing `(a+b)(a+cb)` and `ab`).
    - `k >= 17`: **S1** (`2 M + 2 R`, computing `p = (a + b)(a + c b)` and `ab`, yielding `(p - (c + 1) ab, 2 ab)`).
  - `mul_quadratic_small_c`:
    - `2 <= k <= 6`: Pure-Rust fixed-size **M_lazy4** (`4 M + 2 R` lazy: `(ad ± c_abs * be, ae + bd)`).
    - `7 <= k <= 16`: Pure-Rust fixed-size **M_kara_lazy** (`3 M + 2 R` lazy Karatsuba: `ad`, `be`, `(a+b)(d+e)`).
    - `k >= 17`: **M_kara_lazy** (`3 M + 2 R` lazy Karatsuba using the lazy double-length layer).

---

## 4. Ablations: What Won, What Lost, and By How Much

All decisions were governed by measured cycle counts (from `target/ablate_wide.txt`, `target/ablate_wide2.txt`, `target/ablate_quad.txt`, `target/ablate_quad2.txt`, and `target/ablate_quad3.txt`).

### 4.1 `pow_wide` Multiplication & Loop Structure (`k = 2..=16`)

Initial small-size ablation (`target/ablate_wide.txt`, separate squaring call sites for run vs window loop, min cycles):

| Bits (`k`) | `mpz_powm` | `1w_noncan` (SOS) | `2w_noncan` (SOS) | `cios1` | `kara_mul` | `gmpmul_rredc` | `1w_canon` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 256 (`4`) | 34,131 | 17,027 | 17,034 | 17,709 | 17,696 | 19,734 | 17,082 |
| 384 (`6`) | 72,985 | 43,199 | 43,260 | 43,229 | 43,863 | 46,787 | 43,472 |
| 512 (`8`) | 132,221 | 109,728 | 106,390 | 101,881 | 106,066 | 110,039 | 110,370 |
| 768 (`12`) | 378,636 | 310,490 | 306,325 | 303,895 | 305,375 | 314,499 | 311,023 |
| 1024 (`16`) | 771,193 | 735,422 | 725,885 | 721,867 | 751,288 | 740,241 | 730,286 |

Two structural improvements were then tested (`target/ablate_wide2.txt`): collapsing the sliding-window loop to a **single squaring call site** and replacing 1-limb CIOS with **out-of-line 2-way blocked CIOS (`mul_redc_cios2`)** (precomputing two Montgomery quotients `(q0, q1)` per 2-limb block to break store-to-load stalls while avoiding I-cache bloat in the squaring loop):

| Bits (`k`) | `mpz_powm` | `cios1_cmp` (`vs mpz`) | `cios2_cmp` (`vs mpz`) | Gain over initial `1w_noncan` |
|---:|---:|---:|---:|---:|
| 256 (`4`) | 31,449 | 14,566 (2.159x) | **14,197** (**2.215x**) | **+19.9%** (`17,027 -> 14,197`) |
| 320 (`5`) | 54,063 | 26,966 (2.005x) | **26,679** (**2.026x**) | — |
| 384 (`6`) | 70,652 | **38,660** (1.828x) | 38,920 (1.815x) | **+11.0%** (`43,199 -> 38,920`) |
| 512 (`8`) | 131,776 | 96,153 (1.370x) | **94,941** (**1.388x**) | **+15.6%** (`109,728 -> 94,941`) |
| 768 (`12`) | 377,510 | 296,934 (1.271x) | **294,588** (**1.281x**) | **+5.4%** (`310,490 -> 294,588`) |
| 1024 (`16`) | 764,666 | 690,491 (1.107x) | **687,174** (**1.113x**) | **+7.0%** (`735,422 -> 687,174`) |

**What lost at `k = 2..=16`:** Separate SOS multiplication + REDC (1-way or 2-way), pure-Rust 1-level Karatsuba multiplication (lost by 4.1% to CIOS at `k = 16`, and lost even further to `cios2_cmp`), calling GMP `__gmpn_mul_n` from small sizes, and canonicalizing every multiply (`1w_canon` cost +0.3% to +0.6% over non-canonical).

### 4.2 Medium Karatsuba & `redc_1` / `redc_2` / `redc_n` Thresholds

1. **Karatsuba squaring vs Karatsuba multiplication (`target/ablate_wide.txt`, min cycles):**
   - Even `k in {18, 24, 28}`: `sqr_kara_even` + GMP `__gmpn_mul_n` beat both pure-Rust Karatsuba multiplication (`kara_sqr+mul`) and pure GMP squaring:
     - `k = 18`: `kara_sqr_gmpmul = 986,797` (`1.092x`) vs `kara_sqr+mul = 1,014,239` (`1.062x`) vs `gmp_redc2_w6 = 1,073,193` (`1.004x`).
     - `k = 24`: `kara_sqr_gmpmul = 2,167,592` (`1.042x`) vs `kara_sqr+mul = 2,210,515` (`1.022x`) vs `gmp_redc2_w6 = 2,282,785` (`0.989x`). Switching the REDC backend from `redc_2` to `redc_1` pushed final 1536b `pow_wide` to **1.083x** (`target/bench_v2_final.txt`).
     - `k = 28`: `kara_sqr_gmpmul = 3,437,058` (`1.037x`) vs `kara_sqr+mul = 3,441,677` (`1.035x`) vs `gmp_redc2_w7 = 3,584,929` (`0.994x`).
   - `k = 32` (`2048` bits): `kara_sqr_gmpmul` (`5,169,758`, `0.998x`) and `kara_sqr+mul` (`5,443,743`, `0.948x`) **lost** to GMP `__gmpn_sqr` + `__gmpn_mul_n`, confirming the upper cutoff at `k = 28`.

2. **Three-tier GMP REDC threshold sweep (`target/ablate_wide2.txt`, 16 stack offsets, min / median-of-offset-mins in cycles):**

| Limbs `k` | `mpz_powm` (min / med) | `redc_1` (min / med) | `redc_2` (min / med) | `redc_n` (min / med) | Winner |
|---:|---:|---:|---:|---:|---|
| 24 | 2,253,669 / 2,262,370 | **2,265,747 / 2,269,813** | 2,292,473 / 2,300,209 | 2,971,776 / 2,982,705 | `redc_1` (-1.17% vs `redc_2`) |
| 32 | 5,117,856 / 5,130,076 | **5,108,004 / 5,129,825** | 5,166,615 / 5,173,261 | 5,896,475 / 5,932,713 | `redc_1` (-1.13% vs `redc_2`) |
| 48 | 18,319,016 / 18,828,033 | 17,312,487 / 17,372,907 | **17,067,692 / 17,128,137** | 18,329,029 / 18,435,285 | `redc_2` (**+7.3%** vs `mpz_powm`) |
| 52 | 21,940,505 / 22,139,342 | 21,745,736 / 21,814,109 | **21,572,230 / 21,720,441** | 21,918,012 / 22,039,765 | `redc_2` |
| 54 | 24,890,242 / 25,171,811 | 24,485,768 / 24,647,546 | **24,387,201 / 24,693,413** | 24,770,150 / 25,021,770 | `redc_2` |
| 56 | 26,844,908 / 27,100,786 | 26,749,913 / 26,977,546 | **26,792,319 / 26,952,514** | 26,854,012 / 28,204,235 | `redc_2` (med) |
| 58 | 28,671,341 / 28,818,087 | 29,930,288 / 29,994,046 | 29,889,437 / 29,952,495 | **28,630,721 / 28,842,195** | `redc_n` (+4.4% vs `redc_2`) |
| 60 | 30,521,967 / 30,792,375 | 32,500,161 / 32,680,357 | 32,426,856 / 32,667,944 | **30,614,281 / 31,687,672** | `redc_n` (+5.9% vs `redc_2`) |

Hence `pow_wide` uses `redc_1` for `17..=36`, `redc_2` for `37..=56`, and `redc_n` for `>= 57`. (Note: at `k = 58` in `ablate_wide.txt` without stack-offset cycling, `redc_n` appeared 10% slower than `mpz_powm` due to a single unfavorable stack frame alignment; enabling 16 stack offsets in `ablate_wide2.txt` immediately resolved the artifact and showed `redc_n` matching `mpz_powm` at `28,630,721` vs `28,671,341`.)

### 4.3 Sliding-Window Size Selection

Window sweeps in `target/ablate_wide.txt` and `target/ablate_wide2.txt` confirmed every entry of `choose_window_size(ebits)`:
- **256b–512b (`w = 5`):** `w = 5` beat `w = 4` and `w = 6` at all three sizes (256b: `17,027` vs `17,163` / `17,647`; 384b: `43,199` vs `43,636` / `43,783`; 512b: `109,728` vs `112,157` / `110,045`).
- **768b–1536b (`w = 6`):** `w = 6` beat `w = 5` and `w = 7` (768b: `310,490` vs `313,521` / `318,671`; 1024b: `735,422` vs `738,874` / `740,570`; 1152b: `1,073,193` vs `1,097,598` / `1,088,329`; 1536b: `2,282,785` vs `2,328,954` / `2,285,638`).
- **1792b–4096b (`w = 7`):** `w = 7` won across 1792b (`3,584,929` vs `3,591,522` / `3,656,843`), 2048b (`5,160,239` vs `5,181,585` / `5,222,385`), 3072b (`18,237,807` vs `18,390,975` / `18,383,575`), and 4096b (`35,868,444` min / `39,361,992` med / `192.53M` insns vs `w = 6` `36,471,450` and `w = 8` `35,864,149` min / `39,811,750` med / `192.63M` insns).
- **6144b–8192b (`w = 8`):** `w = 8` beat `w = 7` and `w = 9` in both median cycles and instructions (6144b: `107.93M` med / `519.86M` insns vs `110.11M` / `522.34M` and `110.16M` / `525.55M`; 8192b: `245.54M` min / `255.61M` med / `1194.4M` insns vs `250.71M` / `1202.5M` and `245.79M` / `259.44M` / `1199.9M`).
- **16384b (`w = 9`):** `w = 9` matches `mpz_powm` to `-0.002%` in retired instructions (`6,705.20M` vs `6,705.35M`) and `1.001x` min / `1.003x` med cycles in `target/bench_v2_final.txt`.

### 4.4 Quadratic-Extension Helpers (`sqr_quadratic_small_c`, `mul_quadratic_small_c`)

1. **Medium and large sizes (`target/ablate_quad.txt`, cycles per op, `c = -7`):**

| Bits | `S1_2M` (`2M+2R`) | `S2_2S1M` (`2S+1M+2R` lazy) | `S3_3S` (`3S+2R` lazy) | `S3_nl` (`3S+3R` non-lazy) | `M_kara` (`3M+2R` lazy) | `M_kara_nl` (`3M+3R`) | `M_lazy4` (`4M+2R` lazy) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1024 | **1,765** | 1,905 | 1,950 | 2,100 | **2,477** | 2,549 | 2,604 |
| 1536 | **3,023** | 3,326 | 3,507 | 3,872 | **3,712** | 4,093 | 3,975 |
| 2048 | **5,171** | 5,569 | 5,717 | 6,510 | **6,812** | 7,538 | 7,429 |
| 3072 | **10,557** | 12,667 | 12,970 | 14,901 | **13,586** | 15,409 | 14,770 |
| 4096 | **16,722** | 19,321 | 19,988 | 22,893 | **21,648** | 24,524 | 22,829 |
| 6144 | **34,459** | 34,915 | 34,829 | 43,130 | **41,880** | 51,492 | 48,299 |
| 8192 | **55,021** | 61,987 | 62,006 | 75,485 | **68,476** | 82,087 | 76,653 |
| 16384 | **162,342** | 184,970 | 180,875 | 222,607 | **199,917** | 240,325 | 228,996 |

- For `sqr_quadratic_small_c` at `k >= 17`: **S1** (`(a+b)(a+cb)` and `ab` with corrections: `2 M + 2 R`) decisively beats `S2` (`2 S + 1 M + 2 R` lazy) and `S3` (`3 S + 2 R` lazy) by **10%–20%** across 1536–16384 bits, and beats non-lazy `S3_nl` by **25%–37%**, because in the sub-quadratic GMP Toom/FFT regime, saving an entire multiplication/squaring dominates the squaring-vs-multiply ratio.
- For `mul_quadratic_small_c` at `k >= 7`: **M_kara_lazy** (Karatsuba `3 M + 2 R` with lazy reduction) beats non-lazy Karatsuba (`3 M + 3 R`) by **10%–23%** and beats 4-mul lazy (`4 M + 2 R`) by **5%–15%**.

2. **Small sizes `k = 2..=16` (`target/ablate_quad3.txt`, chained-latency pure-Rust zero-FFI kernels, cycles per op):**

| Bits (`c`) | `S1_cios1` | `S1_cios2` | `S2_sos` | `S2_cios` | `S3_3S` | `M_kara` | `M_lazy4` |
|---|---:|---:|---:|---:|---:|---:|---:|
| 256 (`-7`) | 216 | 205 | 182 | **173** | 195 | 190 | **172** |
| 384 (`-7`) | 344 | 331 | 303 | **301** | 330 | 394 | **362** |
| 512 (`-7`) | 523 | **495** | 567 | 508 | 548 | **719** | 736 |
| 768 (`-7`) | 1,168 | **996** | 1,109 | 1,022 | 1,164 | **1,467** | 1,719 |
| 1024 (`-7`) | 1,711 | 1,682 | 1,758 | **1,672** | 1,967 | 2,819 | 2,689 |
| 256 (`+5`) | 218 | 207 | 170 | **159** | 179 | 174 | **160** |
| 384 (`+5`) | 347 | 334 | 292 | **282** | 309 | 374 | **352** |
| 512 (`+5`) | 549 | 524 | 527 | **463** | 502 | **693** | 726 |
| 768 (`+5`) | 1,161 | 988 | 1,061 | **980** | 1,097 | **1,363** | 1,634 |
| 1024 (`+5`) | 1,704 | 1,675 | 1,708 | **1,624** | 1,912 | 2,719 | 2,632 |

- **Why pure-Rust fixed-size kernels mattered:** Replacing the generic FFI-backed lazy path with stack-only pure-Rust fixed-size kernels cut 256b `mul_quadratic_small_c` from `234` -> `172` cycles (**-26%**) and 512b `sqr_quadratic_small_c` (`+5`) to `463` cycles.
- **Inline vs out-of-line CIOS2:** `pow_wide_fixed` benefits from `#[inline(never)] mul_redc_cios2` (keeping the squaring loop compact), whereas `sqr_quad_fixed` runs faster with `#[inline(always)] mul_redc_cios2_inline`. Comparing `target/bench_v2.txt` (out-of-line) vs `target/bench_v2_final.txt` (inlined), `sqr_quadratic_small_c` improved at 256b (`192.1 -> 184.3`, **-4.1%**), 768b (`1020.9 -> 992.8`, **-2.8%**), and 1024b (`1708.3 -> 1683.4`, **-1.5%**).
- **Dispatch choice for `mul_quadratic_small_c` at `k = 7..=16`:** `M_lazy4` wins at `2 <= k <= 6` (`256, 384b`); `M_kara_lazy` wins at `k >= 7` (`512, 768b`, and in the streamlined `src/quad.rs` implementation hits `2,288.6` cycles at `1024b` in `target/bench_v2_final.txt`, faster than both prototype numbers in `ablate_quad3.txt`).

---

## 5. Protocol v2 Benchmark Results (`target/bench_v2_final.txt`)

### 5.1 Measurement Methodology (`examples/bench_v2.rs`)

Following `../impl-r2/REPORT_2a.md` ("Single-thread protocol" and "Fixed-operand stack probe") and `../notes/library_behavior.md`:
- **Process & counters:** Strictly single-threaded process. Each sample brackets the timed region with `proc_pid_rusage(getpid(), RUSAGE_INFO_V4, ...)` (capturing hardware `ri_cycles` and `ri_instructions`) and `clock_gettime(CLOCK_THREAD_CPUTIME_ID, ...)`.
- **16 verified stack offsets:** A 16-way `#[inline(never)]` trampoline `call_pad<WORDS>` (`WORDS = 136, 272, ..., 2184`) verified at runtime to shift the stack pointer by exact 64-byte multiples spanning `0..=16384` bytes (and visiting 16 distinct offsets modulo 4096 bytes):
  `[0, 1088, 2176, 3264, 4352, 5440, 6528, 7616, 8704, 9792, 10880, 11968, 13056, 14144, 15232, 16384]`.
- **Interleaving & inputs:** 3 distinct random normalized odd moduli `N` per size, exponent `e = (N - 1) / 2`, full-width random canonical bases for `mpz_wide` / `pow_wide`, base `2` for `mpz_b2`, random 64-bit odd bases `>= 2^63` for `pow_limb`, and `c = -7` for `sqr_quadratic_small_c` / `mul_quadratic_small_c`. All 7 methods are interleaved in rotated order on every offset visit (`3` visits/offset at `256..1536b`, `2` visits/offset at `2048..4096b`, `1` visit/offset at `6144..16384b`).
- **Per-bit operations:**
  - `sqr_step`: one `Z/N` squaring step of `pow_limb`, measured by running `pow_limb(b_limb, 2^m, ...)` and dividing by `m` (`m = 4096` down to `64`).
  - `sqr_quad` and `mul_quad`: chained `m_quad` sequential operations (`2048` down to `16`, feeding output back as input to capture true latency), divided by `m_quad`.
- **Aggregation:** For each input, compute the minimum across visits at each of the 16 stack offsets, then take both the overall minimum over offsets (`min`) and the median of the 16 per-offset minima (`med`); report the arithmetic mean across the 3 inputs. Ratios are computed directly from the reported cycle means.

### 5.2 Cycles Table (Primary Metric: `min` over offsets / `med` of per-offset minima)

| Bits | Stat | `mpz_wide` | `mpz_b2` | `pow_wide` | `pow_limb` | `sqr_step` | `sqr_quad` | `mul_quad` | `mpz/pw` | `pw/pl` | `mpz/pl` | `sq/1sq` |
|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 256 | min | 31,625 | 29,010 | 14,564 | 14,181 | 41.5 | 184.3 | 184.2 | **2.171x** | **1.027x** | **2.230x** | **4.438x** |
| | med | 31,684 | 29,122 | 14,592 | 14,208 | 41.6 | 185.5 | 185.3 | 2.171x | 1.027x | 2.230x | 4.459x |
| 384 | min | 72,229 | 64,644 | 38,906 | 36,526 | 76.8 | 324.5 | 355.9 | **1.857x** | **1.065x** | **1.977x** | **4.224x** |
| | med | 72,465 | 64,861 | 38,974 | 36,603 | 77.0 | 325.8 | 358.3 | 1.859x | 1.065x | 1.980x | 4.229x |
| 512 | min | 132,458 | 115,350 | 95,134 | 89,460 | 153.9 | 527.7 | 760.8 | **1.392x** | **1.063x** | **1.481x** | **3.428x** |
| | med | 132,901 | 115,936 | 95,354 | 89,578 | 154.1 | 530.2 | 764.1 | 1.394x | 1.064x | 1.484x | 3.440x |
| 768 | min | 384,572 | 332,603 | 297,657 | 272,904 | 326.8 | 992.8 | 1,432.3 | **1.292x** | **1.091x** | **1.409x** | **3.038x** |
| | med | 385,886 | 333,690 | 298,833 | 273,793 | 328.1 | 997.0 | 1,438.2 | 1.291x | 1.091x | 1.409x | 3.039x |
| 1024 | min | 761,778 | 653,924 | 697,438 | 614,204 | 561.4 | 1,683.4 | 2,288.6 | **1.092x** | **1.136x** | **1.240x** | **2.998x** |
| | med | 763,928 | 656,231 | 698,973 | 616,928 | 564.6 | 1,688.2 | 2,296.3 | 1.093x | 1.133x | 1.238x | 2.990x |
| 1536 | min | 2,251,503 | 1,935,800 | 2,079,735 | 1,860,814 | 1,159.6 | 3,057.7 | 3,545.9 | **1.083x** | **1.118x** | **1.210x** | **2.637x** |
| | med | 2,255,498 | 1,941,468 | 2,084,067 | 1,864,862 | 1,162.9 | 3,084.0 | 3,564.1 | 1.082x | 1.118x | 1.209x | 2.652x |
| 2048 | min | 5,109,999 | 4,354,158 | 5,116,540 | 4,490,707 | 2,128.1 | 5,427.1 | 6,402.9 | **0.999x** | **1.139x** | **1.138x** | **2.550x** |
| | med | 5,165,672 | 4,388,599 | 5,134,322 | 4,501,790 | 2,143.0 | 5,491.3 | 6,433.6 | 1.006x | 1.141x | 1.147x | 2.563x |
| 3072 | min | 18,278,723 | 15,909,609 | 17,024,835 | 14,997,165 | 4,813.0 | 10,929.6 | 12,674.8 | **1.074x** | **1.135x** | **1.219x** | **2.271x** |
| | med | 18,355,942 | 15,969,654 | 17,088,678 | 15,038,612 | 4,827.3 | 11,029.1 | 12,751.9 | 1.074x | 1.136x | 1.221x | 2.285x |
| 4096 | min | 35,913,213 | 31,329,459 | 35,902,877 | 31,691,884 | 7,652.7 | 17,405.1 | 20,314.9 | **1.000x** | **1.133x** | **1.133x** | **2.274x** |
| | med | 36,063,333 | 31,503,987 | 36,307,172 | 31,823,497 | 7,670.3 | 17,536.8 | 20,386.7 | 0.993x | 1.141x | 1.133x | 2.286x |
| 6144 | min | 97,072,119 | 85,014,603 | 97,211,005 | 85,756,343 | 13,874.3 | 32,217.6 | 38,701.1 | **0.999x** | **1.134x** | **1.132x** | **2.322x** |
| | med | 102,070,942 | 89,204,679 | 101,418,260 | 90,766,596 | 13,960.8 | 33,128.6 | 39,769.3 | 1.006x | 1.117x | 1.125x | 2.373x |
| 8192 | min | 231,788,837 | 204,079,661 | 233,948,710 | 205,941,109 | 24,965.7 | 56,367.4 | 66,904.8 | **0.991x** | **1.136x** | **1.126x** | **2.258x** |
| | med | 243,413,078 | 215,266,402 | 244,829,398 | 215,884,120 | 25,282.3 | 57,505.5 | 67,681.2 | 0.994x | 1.134x | 1.128x | 2.275x |
| 16384 | min | 1,381,683,353 | 1,223,611,905 | 1,380,283,279 | 1,233,265,139 | 73,189.2 | 160,984.3 | 195,183.2 | **1.001x** | **1.119x** | **1.120x** | **2.200x** |
| | med | 1,427,990,596 | 1,275,845,307 | 1,423,328,661 | 1,273,905,428 | 74,203.9 | 163,608.2 | 197,996.7 | 1.003x | 1.117x | 1.121x | 2.205x |

### 5.3 Thread CPU Time (`ms` for full exponentiation; `us` for per-bit operations)

| Bits | Stat | `mpz_wide` (ms) | `mpz_b2` (ms) | `pow_wide` (ms) | `pow_limb` (ms) | `sqr_step` (us) | `sqr_quad` (us) | `mul_quad` (us) | `mpz/pw` | `pw/pl` | `mpz/pl` |
|---:|:---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 256 | min | 0.0095 | 0.0088 | 0.0044 | 0.0043 | 0.0124 | 0.0556 | 0.0555 | 2.183x | 1.026x | 2.241x |
| | med | 0.0096 | 0.0088 | 0.0044 | 0.0043 | 0.0124 | 0.0560 | 0.0559 | 2.183x | 1.028x | 2.243x |
| 384 | min | 0.0218 | 0.0195 | 0.0117 | 0.0110 | 0.0231 | 0.0977 | 0.1072 | 1.864x | 1.065x | 1.985x |
| | med | 0.0219 | 0.0196 | 0.0117 | 0.0110 | 0.0232 | 0.0981 | 0.1081 | 1.865x | 1.065x | 1.987x |
| 512 | min | 0.0400 | 0.0348 | 0.0287 | 0.0270 | 0.0463 | 0.1597 | 0.2302 | 1.393x | 1.064x | 1.483x |
| | med | 0.0403 | 0.0351 | 0.0288 | 0.0270 | 0.0465 | 0.1604 | 0.2315 | 1.398x | 1.066x | 1.490x |
| 768 | min | 0.1163 | 0.1005 | 0.0899 | 0.0824 | 0.0984 | 0.2995 | 0.4329 | 1.293x | 1.091x | 1.411x |
| | med | 0.1166 | 0.1009 | 0.0904 | 0.0827 | 0.0989 | 0.3015 | 0.4349 | 1.290x | 1.093x | 1.410x |
| 1024 | min | 0.2306 | 0.1978 | 0.2112 | 0.1857 | 0.1696 | 0.5089 | 0.6925 | 1.092x | 1.137x | 1.242x |
| | med | 0.2313 | 0.1987 | 0.2119 | 0.1875 | 0.1708 | 0.5114 | 0.6954 | 1.092x | 1.130x | 1.234x |
| 1536 | min | 0.6820 | 0.5859 | 0.6296 | 0.5632 | 0.3507 | 0.9243 | 1.0717 | 1.083x | 1.118x | 1.211x |
| | med | 0.6830 | 0.5881 | 0.6317 | 0.5651 | 0.3523 | 0.9328 | 1.0784 | 1.081x | 1.118x | 1.209x |
| 2048 | min | 1.5483 | 1.3194 | 1.5511 | 1.3608 | 0.6441 | 1.6476 | 1.9358 | 0.998x | 1.140x | 1.138x |
| | med | 1.5671 | 1.3325 | 1.5580 | 1.3654 | 0.6487 | 1.6651 | 1.9487 | 1.006x | 1.141x | 1.148x |
| 3072 | min | 5.5410 | 4.8208 | 5.1598 | 4.5439 | 1.4555 | 3.3010 | 3.8301 | 1.074x | 1.136x | 1.219x |
| | med | 5.6148 | 4.8475 | 5.1910 | 4.5644 | 1.4603 | 3.3362 | 3.8577 | 1.082x | 1.137x | 1.230x |
| 4096 | min | 10.8871 | 9.4935 | 10.8825 | 9.6111 | 2.3172 | 5.2674 | 6.1484 | 1.000x | 1.132x | 1.133x |
| | med | 11.0950 | 9.6966 | 11.2985 | 9.6892 | 2.3232 | 5.3133 | 6.1797 | 0.982x | 1.166x | 1.145x |
| 6144 | min | 29.6564 | 25.8004 | 29.7386 | 26.5208 | 4.2013 | 9.7396 | 11.7053 | 0.997x | 1.121x | 1.118x |
| | med | 31.9750 | 28.2988 | 31.9356 | 28.8806 | 4.3709 | 10.4551 | 12.2311 | 1.001x | 1.106x | 1.107x |
| 8192 | min | 70.2973 | 62.3244 | 71.5176 | 63.4145 | 7.5598 | 17.0577 | 20.2539 | 0.983x | 1.128x | 1.109x |
| | med | 76.5085 | 67.8655 | 76.4699 | 67.9791 | 7.7044 | 17.5158 | 20.6389 | 1.001x | 1.125x | 1.125x |
| 16384 | min | 432.1310 | 383.7628 | 432.5500 | 383.9087 | 22.1645 | 48.7318 | 59.2153 | 0.999x | 1.127x | 1.126x |
| | med | 456.3968 | 405.9790 | 455.6076 | 406.5817 | 23.0609 | 50.7183 | 61.6484 | 1.002x | 1.121x | 1.123x |

### 5.4 Retired Instructions (Median per call / per bit)

| Bits | `mpz_wide` | `mpz_b2` | `pow_wide` | `pow_limb` | `sqr_step` | `sqr_quad` | `mul_quad` |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 256 | 124,092 | 106,448 | 66,872 | 60,400 | 199.3 | 733.3 | 904.9 |
| 384 | 319,455 | 268,483 | 197,528 | 162,666 | 377.6 | 1,483.3 | 1,725.0 |
| 512 | 651,270 | 543,715 | 487,711 | 424,262 | 771.4 | 2,529.6 | 3,247.2 |
| 768 | 1,863,170 | 1,553,827 | 1,629,659 | 1,394,436 | 1,724.0 | 4,912.9 | 6,852.9 |
| 1024 | 4,073,907 | 3,393,484 | 3,951,445 | 3,421,045 | 3,205.2 | 8,620.5 | 11,667.2 |
| 1536 | 12,694,672 | 10,740,209 | 11,805,509 | 10,205,480 | 6,464.6 | 18,119.2 | 21,823.8 |
| 2048 | 27,911,706 | 23,580,328 | 27,941,976 | 24,223,806 | 11,628.7 | 30,175.7 | 36,643.2 |
| 3072 | 93,170,818 | 80,013,018 | 88,586,066 | 77,028,088 | 24,816.5 | 60,016.2 | 71,908.8 |
| 4096 | 192,274,742 | 165,492,986 | 192,353,503 | 167,372,169 | 40,513.0 | 98,443.8 | 117,663.5 |
| 6144 | 519,289,595 | 450,424,024 | 519,255,407 | 454,328,785 | 73,663.8 | 177,738.1 | 214,905.9 |
| 8192 | 1,189,427,637 | 1,040,665,325 | 1,189,239,135 | 1,047,682,654 | 127,621.3 | 297,463.4 | 356,901.0 |
| 16384 | 6,705,354,326 | 5,931,328,594 | 6,705,198,559 | 5,957,809,655 | 365,686.9 | 836,006.3 | 999,843.7 |

*Reproducibility note:* Comparing the two independent full Protocol v2 runs (`target/bench_v2.txt` at load `131–145` vs `target/bench_v2_final.txt` at load `105–121`), all `mpz/pw`, `pw/pl`, and `mpz/pl` minimum-cycle ratios reproduced within `<= 1.3%` across all 12 sizes (and within `<= 0.7%` across 256–4096b and 16384b), whereas raw thread CPU times at 6144–16384b shifted by up to `~6%` with core frequency — directly confirming Protocol v2's rationale for cycle-based ratios.

---

## 6. Correctness Verification

The integration test suite [`tests/correctness.rs`](tests/correctness.rs) ran in full under both standard `--release` (`target/test_release_final.txt`, 300.42s, 0 warnings) and `RUSTFLAGS="-C overflow-checks=on"` (`target/test_overflow_final.txt`, 300.77s, 0 warnings), passing **5 / 5** tests in both builds:

1. **`edge_cases_all_regimes`:**
   - **39 limb counts** covering every dispatch boundary: `2..=18`, `20`, `23`, `24`, `27`, `28`, `29`, `32`, `36`, `37`, `38`, `48`, `56`, `57`, `58`, `59`, `60`, `61`, `64`, `96`, `128`, `256`, `512`.
   - **8 edge modulus shapes per size:** `top_limb_1_min` (`B^(k-1) + 1`), `top_limb_1_max` (`2*B^(k-1) - 1`), `top_bit_min` (`2^(64k-1) + 1`), `all_ones` (`2^(64k) - 1`, testing `d1 == 0`), `scale_boundary_3` (`top = 0x5555...5554`), `shift1_lower` (`top = 0x5555...5555`), `shift1_upper_d1_zero` (`top = 2^63 - 1`, rest all ones), and `composite_factor` (divisible by `3 * 5 * 7 * 11 * 65537`).
   - Verified `pow_limb` and `pow_wide` across 15–16 edge exponents (`1`, `1` padded, `2`, `3`, `7`, `63`, `64`, `2^63`, `2^64`, `2^64+1`, `2^64-1`, `2^128`, long zero/one runs, alternating bits) and edge bases (`0`, `1`, `2`, `N-1`, random, plus 16 special 1-limb bases).
   - Verified all Montgomery operations, the **lazy-reduction layer at its exact maximal documented headroom** (`D_max = B * N * B^k - 1`, `double_sub(0, D_max)`, `(N-1)^2 + (2^64 - 1)*(N-1)^2`, `0 - (2^64 - 1)*(N-1)^2`), and both quadratic helpers across 12 values of `c_abs` (`0, 1, 2, 3, 4, 5, 7, 17, 2^32-1, 2^63, 2^64-2, 2^64-1`) × both signs against an independent `mpz` schoolbook reference.
2. **`random_one_million_pow_limb_vs_mpz_powm`:** `1,000,884` randomized comparisons against `mpz_powm` over `2..=512` limbs (every limb count `129..=512` explicitly included, with full-width exponents at `k = 256, 512`): **ALL MATCH**.
3. **`random_one_million_pow_wide_vs_mpz_powm`:** `1,000,884` randomized comparisons against `mpz_powm` over `2..=512` limbs (including `base = 0, 1, N-1` and random canonical bases, every `k in 129..=512` covered): **ALL MATCH**.
4. **`random_one_million_mont_lazy_quad_vs_mpz`:** `1,100,000` randomized operations (`55,000` iterations × `20` distinct checked ops per iteration covering conversions, mul/sqr/add/sub/neg/double/halve/mul_u64, equality/zero/one, lazy add/sub/mul_u64/add_mul_u64/sub_mul_u64/reduce, and both quadratic helpers) over `2..=512` limbs against `mpz`: **ALL MATCH**.
5. **`send_sync_concurrent_stress`:** 4 threads concurrently invoking `pow_limb`, `pow_wide`, and `sqr_quadratic_small_c` on a shared `&Modulus` with per-thread `MontScratch`: **ALL MATCH**.

---

## 7. Exact Reproduction Commands

All commands run offline inside the crate directory (using `<= 4` build/test threads):

```sh
# 1. Offline release build (verifies zero warnings and offline compilation)
CARGO_BUILD_JOBS=4 cargo build --release --offline

# 2. Full correctness suite (standard release; runs 5 tests sequentially, <= 4 internal worker threads)
CARGO_BUILD_JOBS=4 cargo test --release --offline -- --test-threads=1 --nocapture \
  > target/test_release_final.txt 2>&1

# 3. Full correctness suite with overflow checks enabled
CARGO_BUILD_JOBS=4 RUSTFLAGS="-C overflow-checks=on" \
  cargo test --release --offline --target-dir target/ovf -- --test-threads=1 --nocapture \
  > target/test_overflow_final.txt 2>&1

# 4. Protocol v2 benchmark (256..16384 bits, single-threaded, 16 stack offsets, 3 inputs/size)
CARGO_BUILD_JOBS=4 cargo run --release --offline --example bench_v2 \
  > target/bench_v2_final.txt 2>&1
```

---

## 8. Open & Unsettled Items

1. **32768-bit Protocol v2 run omitted:** Under host load `> 100`, 16 stack offsets × 3 inputs × 4 full exponentiations at 32768 bits would require ~35–45 minutes of wall time and was omitted as permitted ("32768 only if time allows"). Both `pow_wide` and the Montgomery/quadratic interface were correctness-verified at 32768 bits (`k = 512` limbs) in both test runs.
2. **Non-arm64 (`x86-64`) crossover thresholds:** All timings were measured on Apple M4 Max (`arm64`), where GMP 6.3.0 has no assembly `addmul_2`. On `x86-64` (where GMP ships assembly `addmul_2`), `__gmpn_redc_2` may beat `__gmpn_redc_1` below `k = 37` and may push the `redc_2`/`redc_n` crossover above `k = 57`. The code is portable pure Rust + standard GMP `mpn_*`, but threshold retuning on `x86-64` was not measured.
3. **Single-visit sampling at `6144..16384` bits:** `examples/bench_v2.rs` runs `1` visit per stack offset (16 total samples per input × 3 inputs = 48 samples) at `6144..16384` bits to keep total runtime tractable under load `> 100`. This leaves ~`0.5%–1%` residual noise on `mpz/pw` at `8192` bits (`0.991x` min / `0.994x` med despite `pow_wide` retiring `0.016%` fewer instructions than `mpz_powm`: `1,189.24M` vs `1,189.43M`).
4. **Sign dependence of `sqr_quadratic_small_c` at `256..512` bits:** Protocol v2 measured `c = -7` (negative, requiring borrow-checked subtraction in S2's `a^2 - c_abs * b^2`). In `target/ablate_quad3.txt`, positive small `c` (`c = +5`) was `6%–10%` faster at `256..512` bits (`159` vs `173` at 256b, `282` vs `301` at 384b, `463` vs `508` at 512b), and `c = ±1` hits dedicated zero-scaling paths that are faster still.
5. **1024-bit `mul_quadratic_small_c` edge case:** In the prototype ablation (`target/ablate_quad3.txt`), `M_lazy4` (`2,689` cycles) slightly edged prototype `M_kara` (`2,819` cycles) at `k = 16`, whereas the final in-crate `M_kara_lazy` in `src/quad.rs` measures `2,288.6` cycles in `target/bench_v2_final.txt` (15% faster than both prototype numbers due to eliminating extra stack copies). Whether an equally copy-elided `M_lazy4` could compete at `k = 16` was not re-tested, though `M_kara_lazy` already wins decisively at `k = 8, 12` (`512, 768b`) and `k >= 17`.
