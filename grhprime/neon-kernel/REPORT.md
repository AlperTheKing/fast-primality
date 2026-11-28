# One-Limb-Base Modular Exponentiation Kernel (`neon-kernel`) — Engineering Report

## 1. Executive Summary

This crate (`neon-kernel` / `neon_kernel`) implements the normative interface in `../SPEC.md` Section 3 (`Modulus::new`, `Modulus::limbs`, `Modulus::pow_limb`) for computing canonical modular exponentiation `b^e mod N` with a one-limb (`u64`) base `b`, arbitrary positive exponent `e`, and any odd modulus `N` of at least 2 limbs (`>= 128` bits). It compiles offline on stable Rust 1.95 with zero external crate dependencies, linking directly to `libgmp` 6.3.0 via `build.rs` and `pkg-config`.

Measured on Apple M4 Max (`Darwin 27.2.0 arm64`, `rustc 1.95.0`, `libgmp 6.3.0`, interleaved `CLOCK_THREAD_CPUTIME_ID` under heavy unrelated host load `119–160`):

- **Small sizes (256–1024 bits, where the C reference ladder lost at 256–512 bits and barely won at 768–1024 bits):** Pure-Rust fixed-size symmetric squaring, deferred-carry 2-way/4-way Montgomery reduction, non-canonical `< B^k` arithmetic, and a one-pass fused reciprocal base multiply deliver **2.35x** (256b, warmed P-core), **1.98x** (384b), **1.50x** (512b), **1.37x** (768b), and **1.25x** (1024b) speedups over `mpz_powm` (and **2.87x, 2.26x, 1.54x, 1.34x, 1.17x** over the reference ladder).
- **Medium sizes (1536–3072 bits):** Compile-time-specialized 1-level Karatsuba squaring for even limb counts `18..=28` (giving **1.20x** vs `mpz_powm` and **1.10x** vs the reference ladder at 1536 bits) and GMP `__gmpn_sqr` + `__gmpn_redc_2` with non-canonical zero-copy buffer swapping up to `k = 59` limbs (giving **1.14x** at 2048b and **1.22x** at 3072b vs `mpz_powm`, beating the reference ladder by **2.5%** at 3072b).
- **Large sizes (4096–32768 bits, `k >= 60`):** GMP `__gmpn_sqr` + `__gmpn_redc_n` + precomputed reciprocal base multiply yields **1.06x–1.12x** over `mpz_powm` across 4096–32768 bits.
- **Unnormalized moduli & small bases:** Odd-multiple scaling (`M = scale * N` for `N < B^k / 3`) plus a specialized `shift1` path (`B^k / 3 <= N < B^k / 2`) preserves **2.22x–2.27x** (256b), **1.41x** (512b), **1.22x–1.24x** (1024b), and **1.06x–1.14x** (2048–4096b) speedups over `mpz_powm`. One-limb sliding windows (`w = 2..=6`) for small bases (`b <= 2,642,245`) push `b = 3` to **2.66x** (256b), **1.54x** (512b), **1.28x** (1024b), **1.16x** (2048b), and **1.15x** (4096b).
- **Correctness:** Verified against `mpz_powm` across **1,000,896** randomized inputs spanning every limb count `2..=512`, an exhaustive edge-case matrix across 33 limb counts, and a 4-thread `Send + Sync` concurrency test, passing **100%** in both standard `--release` and `RUSTFLAGS="-C overflow-checks=on"` builds.

---

## 2. Environment & Toolchain

- **Hardware / OS:** Apple M4 Max, `Darwin 27.2.0 arm64`
- **Rust:** `rustc 1.95.0 (59807616e 2026-04-14) (Homebrew)`, `cargo 1.95.0 (f2d3ce0bd 2026-03-21) (Homebrew)`
- **C compiler:** `Apple clang version 21.0.0 (clang-2100.4.1.1)`
- **GMP:** `libgmp 6.3.0` (`pkg-config --modversion gmp` -> `6.3.0`)
- **Host load:** Unrelated heavy jobs were running throughout; load averages stayed between `119` and `200`. No unrelated processes were touched. All timings use `CLOCK_THREAD_CPUTIME_ID`.

---

## 3. Reference Reproduction (`../notes/ladder_bench2.c`)

The reference file `../notes/ladder_bench2.c` was copied verbatim into `target/ladder_bench2.c`, compiled with `cc -O3`, and run across all 12 sizes (`target/ref_ladder_bench2.txt`):

```sh
cc -O3 target/ladder_bench2.c $(pkg-config --cflags --libs gmp) -o target/ladder_bench2
./target/ladder_bench2 | tee target/ref_ladder_bench2.txt
```

| bits | `powm_wide` (ms) | `powm_1limb` (ms) | `lad_redc1` (ms) | `lad_redcn` (ms) | `chain_best` (ms) | `powm/lad` | `lad/chn` | check |
|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| 256 | 0.0098 | 0.0098 | 0.0110 | — | 0.0079 | 0.891x | 1.395 | OK |
| 512 | 0.0393 | 0.0391 | 0.0411 | — | 0.0316 | 0.955x | 1.301 | OK |
| 768 | 0.1150 | 0.1150 | 0.1075 | 0.1590 | 0.0956 | 1.069x | 1.125 | OK |
| 1024 | 0.2302 | 0.2309 | 0.2127 | 0.2912 | 0.1916 | 1.082x | 1.110 | OK |
| 1536 | 0.6796 | 0.6808 | 0.6109 | 0.8027 | 0.5705 | 1.112x | 1.071 | OK |
| 2048 | 1.4747 | 1.4790 | 1.2915 | 1.5064 | 1.2475 | 1.142x | 1.035 | OK |
| 3072 | 5.5048 | 5.5024 | 4.6216 | 4.8813 | 4.5077 | 1.191x | 1.025 | OK |
| 4096 | 10.7858 | 10.5110 | 10.1522 | 9.3658 | 9.1975 | 1.152x | 1.018 | OK |
| 6144 | 29.0610 | 29.2547 | 33.1112 | 25.4443 | 25.0472 | 1.142x | 1.016 | OK |
| 8192 | 72.0118 | 75.1529 | 81.4739 | 66.4798 | 62.3196 | 1.083x | 1.067 | OK |
| 16384 | 440.5603 | 440.6142 | 681.4918 | 385.9002 | 388.8930 | 1.142x | 0.992 | OK |
| 32768 | 2418.6397 | 2468.7064 | 5318.6329 | 2206.7811 | 2299.3972 | 1.096x | 0.960 | OK |

This reproduces the baseline behavior: the C binary ladder is slower than `mpz_powm` at 256 (`0.891x`) and 512 (`0.955x`) bits, and `1.07x–1.19x` faster from 768 to 32768 bits.

---

## 4. Final Architecture (`src/`)

`Modulus` (`src/lib.rs`) is immutable after construction and statically verified `Send + Sync`.

### 4.1 Precomputation (`Modulus::new`)
1. **Unnormalized modulus handling:**
   - If `N[k-1] >= 2^63`, work directly with `M = N` (`scaled = false, shift1 = false`).
   - Otherwise compute `c_est = floor((2^128 - 1) / (N[k-1] * B + N[k-2] + 1))`.
   - If `c_est >= 3` (`N < B^k / 3`), choose the largest odd `scale <= c_est` and set `M = scale * N` (`scaled = true, shift1 = false`). Then `M` is odd, `M < B^k`, and `M[k-1] >= 2^63` (fully normalized). All exponentiation runs mod `M` with a single `mpn_tdiv_qr` mod `N` at the end.
   - If `c_est < 3` (`B^k / 3 <= N < B^k / 2`), then `N[k-1].leading_zeros() == 1` is guaranteed. Work directly with `M = N` (`scaled = false, shift1 = true`), shifting the top two limbs left by 1 bit during quotient estimation.
2. **Montgomery inverses:** Compute `-M^(-1) mod B^4` via 4-limb 2-adic Newton lifting (supplying 1-limb, 2-limb, and 4-limb inverses for `redc_1`, `redc_2`, and 4-way REDC). For `k >= 60`, also compute `ip = +M^(-1) mod B^k` via `__gmpn_binvert`.
3. **Montgomery identity & reciprocal:** Precompute `R mod M = B^k mod M` via one `__gmpn_tdiv_qr` (so Montgomery entry is just one 1-limb multiply by `b`) and `v1 = __gmpn_invert_limb(d1)` where `d1 = m_norm_hi.wrapping_add(1)` (`d1 == 0` handled explicitly when `m_norm_hi == u64::MAX`).

### 4.2 Size & Base Regimes (`src/small.rs`, `src/medium.rs`)
Trivial inputs (`b == 0`, `b == 1`, `e == 1`) return immediately in `Modulus::pow_limb`. Otherwise:

| Limb count `k` | Bit width | Squaring | Reduction | Base multiply | Residue bound |
|---|---|---|---|---|---|
| `2..=16` (`k in {4, 8, 12}`) | `128..1024` | Pure-Rust `sqr_fast<N>` | Pure-Rust explicitly unrolled 4-way deferred-carry REDC | 1-pass fused `mul1_fixed` (reciprocal) | Non-canonical `< B^k` |
| `2..=16` (other `k`) | `128..1024` | Pure-Rust `sqr_fast<N>` | Pure-Rust 2-way deferred-carry REDC | 1-pass fused `mul1_fixed` (reciprocal) | Non-canonical `< B^k` |
| Even `k in {18..=28}` (binary) | `1152..1792` | Pure-Rust 1-level Karatsuba (`sqr_fast<k/2>`) | GMP `__gmpn_redc_2` | Zero-copy swap `mul1_recip_noncanon` | Non-canonical `< B^k` |
| Odd `17..=27`, all `29..=59` | `1088..3776` | GMP `__gmpn_sqr` | GMP `__gmpn_redc_2` | Zero-copy swap `mul1_recip_noncanon` | Non-canonical `< B^k` |
| `k >= 60` | `>= 3840` | GMP `__gmpn_sqr` | GMP `__gmpn_redc_n` | Canonical `mul1_recip_canon` (compact `k`-limb `x`) | Canonical `< M` |

- **Binary vs small-base sliding window split:** When `b <= 2_642_245` (`b^3 < 2^64`), odd powers `[b, b^3, ..., b^(2^w - 1)]` fit in single `u64` limbs with window size `w = 6` (`b = 2`), `w = 5` (`b = 3`), `w = 4` (`b <= 17`), `w = 3` (`b <= 565`), `w = 2` (`b <= 2,642,245`). The binary and small-base loops are separated into distinct `#[inline(never)]` functions so the hot binary path stays compact in L1 I-cache.
- **Portable scratch alignment (`src/medium.rs`):** Dynamic scratch buffers (`pow_redc2_bin`, `pow_redcn_bin`, `pow_gmp_win`) use a single 128-byte-aligned `Vec<CacheLine>` with an odd-cache-line stride separating `x` and `t`, preventing 4K/16K aliasing between `x` and `t` on both arm64 (128B cache lines) and x86-64 (64B cache lines).

---

## 5. Ablations: What Won, What Lost, and By How Much

Five ablation suites (`target/ablation1.txt` through `target/ablation5.txt`) tested every candidate optimization on interleaved thread CPU times (`min_ms`, `med_ms` vs `mpz_powm`).

### 5.1 What Won

1. **Precomputed 2-by-1 reciprocal (`__gmpn_invert_limb`) replacing 128-bit division (`__udivti3`):**
   - `ablation1.txt`: `noncanon_recip_gmp` beat `noncanon_div128` across every size:
     - 256b: `0.0118 -> 0.0104 ms` (**+13.5%**)
     - 384b: `0.0224 -> 0.0198 ms` (**+13.1%**)
     - 512b: `0.0381 -> 0.0363 ms` (**+5.0%**)
     - 768b: `0.1125 -> 0.1059 ms` (**+6.2%**)
     - 1024b: `0.2065 -> 0.1984 ms` (**+4.1%**)
     - 1536b: `0.5918 -> 0.5813 ms` (**+1.8%**)
   - On isolated `mul1` at 4096 bits (`k = 64`), `mul1_rec` took `0.1150 ms` vs `mul1_div` `0.1388 ms` (**+20.7%** on the multiply step).

2. **Non-canonical residues (`< B^k`) + zero-copy pointer swapping (`redc_2` regime):**
   - Eliminating per-bit `mpn_cmp` + `sub_n` (`noncanon_div128` vs `ref_lad_redc1`, `ablation1.txt`) gained **+1.5% to +3.1%** at 256–512b, and swapping `(xp, tp)` pointers instead of `mpn_copyi` in `mul1_recip_noncanon` (`gmp_redc2+swap`, `ablation2.txt` / `ablation3.txt`) pushed GMP-based 768b–3072b from `1.07x–1.19x` to `1.14x–1.22x`.
   - At `k >= 60` (`redc_n`), keeping `x < M` canonical allows `__gmpn_redc_n` to output `< M` directly and keeps `x` in a compact `k`-limb region (half the footprint of a `2k`-limb swap buffer).

3. **Pure-Rust fixed-size symmetric squaring + deferred-carry 2-way / unrolled 4-way REDC (`k = 2..=16`):**
   - Inspecting `libgmp.dylib` showed that on arm64, `__gmpn_sqr` has ~2 KB stack setup + stack canary and dispatches `n <= 17` to generic C `__gmpn_sqr_basecase`, while `__gmpn_redc_1` and `__gmpn_redc_2` loop over `addmul_1` with per-call FFI/function overhead.
   - Replacing GMP calls with monomorphized pure-Rust `sqr_fast<N>` + deferred-carry REDC (storing each step's carry in `t[i]` and deferring carry propagation to one `redc_finish` pass) + precomputed 2-way/4-way quotients broke store-to-load forwarding stalls (`ablation3.txt`, `ablation4.txt`, `ablation5.txt`):
     - 256b (`N = 4`): GMP `0.0093 ms` -> 1-way `0.0047` -> 2-way `0.0040` -> 4-way `0.0041` (**2.45x** vs `mpz_powm`).
     - 384b (`N = 6`): GMP `0.0198 ms` -> 1-way `0.0113` -> 2-way `0.0106` (**2.00x** vs `mpz_powm`).
     - 512b (`N = 8`): GMP `0.0370 ms` -> 1-way `0.0462` (stalled) -> 2-way `0.0296` -> 4-way unrolled `0.0261–0.0268` (**1.44x–1.48x** vs `mpz_powm`).
     - 768b (`N = 12`): GMP `0.1017 ms` -> 2-way `0.0850` -> 4-way unrolled `0.0818` (**1.41x** vs `mpz_powm`).
     - 1024b (`N = 16`): GMP `0.1982 ms` -> 2-way `0.1886` (**1.23x–1.25x** vs `mpz_powm`).
   - **Code-size hygiene:** Splitting small-base sliding windows out of `pow_N_bin` into separate `#[inline(never)]` `pow_N_win` functions prevented `pow_16` from bloating from ~10 KB to ~25 KB, recovering a `0.94x -> 1.25x` regression at 1024 bits.

4. **Compile-time-specialized 1-level Karatsuba squaring + GMP `redc_2` (`even k in 18..=28`):**
   - `ablation4.txt` / `ablation5.txt`: At 1536 bits (`k = 24`), `kara_gredc2_24` (three `sqr_fast<12>` leaves + `__gmpn_redc_2`) ran in `0.5673 ms` vs `gmp_redc2+swap` `0.6108 ms` (**+7.7% faster**, **1.201x** vs `mpz_powm`).

5. **`redc_2` vs `redc_1` vs `redc_n` thresholds (`ablation3.txt`, `ablation4.txt`):**
   - `redc_2` outperformed `redc_1` at almost every size below 60 limbs even on arm64 (where GMP 6.3.0 has no native `addmul_2`), by precomputing `(q0, q1)` up front to shorten the serial dependency chain; on x86-64 GMP additionally provides native `addmul_2`.
   - Fine threshold sweep (`ablation4.txt`, 19 reps):

| limbs `k` | `redc_2` min (ms) | `redc_2` med (ms) | `redc_n` min (ms) | `redc_n` med (ms) | faster |
|---:|---:|---:|---:|---:|:---:|
| 52 | 5.7068 | 5.8894 | 5.8085 | 6.0860 | `redc_2` |
| 56 | 7.1800 | 7.7760 | 7.2031 | 7.9482 | `redc_2` |
| 58 | 7.9774 | 8.4777 | 8.5250 | 9.0755 | `redc_2` |
| 60 | 8.7323 | 10.2568 | 8.7470 | 9.9589 | tie (`redc_n` med) |
| 62 | 9.6158 | 11.2590 | 9.7188 | 11.3025 | tie |
| 64 | 10.3880 | 11.3882 | 10.1496 | 11.0373 | `redc_n` |

   - `ablation3.txt` also showed `redc_n` winning at `k = 60` (`8.6697 ms` vs `redc_2` `8.7178 ms`), setting `REDC_N_THRESHOLD = 60`.

6. **1-limb sliding windows (`w = 2..=6`) for small bases (`b <= 2,642,245`):**
   - `ablation1.txt`: `win2_b3_small` gained **+8–11%** over `redc2_gmp+1pass` across 256–1024 bits. Generalizing to `w = 2..=6` (keeping all odd powers in 1 limb) yielded up to **2.66x** vs `mpz_powm` for `b = 3` at 256 bits (`target/final_bench.txt`).

7. **128-byte-aligned non-aliasing scratch pairs (`alloc_aligned_pair`):**
   - Eliminated a stack-buffer aliasing regression at 2048 bits (`1.415 ms -> 1.285–1.354 ms`, ~10% recovery) and improved 6144-bit median (`31.96 ms -> 28.96 ms` in direct A/B comparison).

### 5.2 What Lost (Tested and Discarded)

1. **Multi-limb small windows (`b, b^2, b^3`) for full 64-bit bases (`win2_b3_big64`, `ablation1.txt`):**
   - **Why it loses mathematically:** A binary ladder does `0.5` multiplications per bit by a 1-limb base `b`, costing `0.5n` limb multiplies plus `0.5n` reduction multiplies = `1.0n` limb-muls/bit. A `w = 2` sliding window (`{b, b^3}`) does `1/3` multiplications per bit, half by 1-limb `b` (`1/6 * 2n`) and half by 3-limb `b^3` (`1/6 * 6n`), totaling `(2 + 6)/6 * n = 1.333n` limb-muls/bit — strictly worse than binary!
   - **Measured loss (`ablation1.txt`):** Slower than `noncanon_recip_gmp` at every size: 256b `0.0111 vs 0.0104 ms` (-6.7%), 384b `0.0214 vs 0.0198 ms` (-8.1%), 512b `0.0386 vs 0.0363 ms` (-6.3%), 768b `0.1092 vs 0.1059 ms` (-3.1%), 1024b `0.2067 vs 0.1984 ms` (-4.2%), 1536b `0.6235 vs 0.5813 ms` (-7.3%), 2048b `1.3749 vs 1.3484 ms` (-2.0%).

2. **Folding `b` multiplication into `redc_finish` (`sos_fold_*`, `2w_fold_*`, `4w_fold_*`, `ablation3.txt`, `ablation4.txt`):**
   - Helped 1-way `sos_def_4` (`0.0047 -> 0.0044 ms`, +6.8%) and `2w_12` (`0.0865 -> 0.0829 ms`, +4.3%), but **hurt** `4w_4` (`0.0041 -> 0.0045 ms`, -9.8%), `2w_6` (`0.0112 -> 0.0119 ms`, -6.3%), `4w_8` (`0.0261 -> 0.0262 ms`), and `2w_16` (`0.1886 -> 0.1928 ms`, -2.2%) due to register pressure and extra control flow. Explicitly unrolled 4-way REDC (`4wu_12` `0.0818 ms`) beat `2w_fold_12` (`0.0829 ms`) cleanly without folding.

3. **Branchless `mul_b = if bit { b } else { 1 }` (`rust_comba_*_bl`, `ablation1.txt`):**
   - Lost **8–12%** (256b `0.0063 vs 0.0056 ms`, 384b `0.0192 vs 0.0178 ms`, 512b `0.0453 vs 0.0434 ms`). Branch misprediction (~5 ns) is far cheaper than executing `mul1` unnecessarily on 50% of bits.

4. **Product-scanning Comba at `N >= 8` (`rust_comba_8..16`, `ablation1.txt`):**
   - Won at 256b (`1.80x`) and 384b (`1.15x`), but collapsed at 512b (`0.860x`), 768b (`0.894x`), and 1024b (`0.830x`) due to register spills and serial 3-limb accumulator chains. Superseded everywhere by deferred-carry SOS.

5. **Independent-carry 2-way/4-way blocked REDC and squaring (`indep2`, `indep4`, `ablation2.txt`):**
   - Maintained separate carry arrays to expose ILP, but the extra carry-propagation pass made it slower than GMP's assembly `addmul_1` for all `k >= 8` (`0.86x–1.01x` at 512–1024b, `0.76x–0.93x` at 1536–4096b).

6. **1-way deferred SOS at `N >= 8` (`sos_def_8..32`, `ablation3.txt`):**
   - Store-to-load forwarding stalls on `t[i+1]` between consecutive iterations slowed 512b to `0.0462 ms` (`0.816x`) vs 2-way `0.0296 ms` (`1.273x`) and 4-way `0.0261 ms` (`1.443x`).

7. **Direct `__gmpn_sqr_basecase` vs `__gmpn_sqr` (`ablation1.txt`, `ablation2.txt`):**
   - Saved `< 1%` (`0.0355 -> 0.0350 ms` at 512b, `0.0971 -> 0.0968 ms` at 768b, `0.1899 -> 0.1892 ms` at 1024b); superseded by pure-Rust `sqr_fast<N>` for all `k <= 16`.

8. **`leading_zeros` zero-run bit scanning (`2w_zrun_*`, `ablation4.txt`):**
   - Neutral or slightly slower than simple MSB-first word shifting (`w <<= 1; (w as i64) < 0`): 256b `0.0047 vs 0.0046 ms`, 384b `0.0113 vs 0.0112 ms`, 512b `0.0298 vs 0.0296 ms`.

9. **2-level Karatsuba at `k = 32` (`kara2_gredc2_32`, `ablation5.txt`):**
   - Lost to GMP `__gmpn_sqr` (`1.4077 ms` vs `1.3627 ms`, -3.3%).

10. **Generic 4-way loop at `N = 12, 16` (`4w_12`, `4w_16`, `ablation4.txt`):**
    - Looping over `q_arr = [q0, q1, q2, q3]` prevented LLVM from keeping `q0..q3` in registers, collapsing to `0.1331 ms` at 768b; explicitly unrolling the 4 passes (`redc_4way_unrolled`, `ablation5.txt`) recovered it to `0.0818 ms` (**1.409x**). At `N = 16`, unrolled `4wu_16` (`0.1991 ms`) still trailed `2w_16` (`0.1886 ms`) due to register pressure, so `4wu` is used strictly for `N in {4, 8, 12}` and `2w` for all other `N <= 16`.

---

## 6. Final Benchmark Results

Measured with `examples/bench.rs`: 3 distinct random normalized `(N, e=(N-1)/2, b)` inputs per bit size (with full 64-bit random odd `b >= 2^63`), rotating the invocation order `(powm, ref, ours)`, `(ref, ours, powm)`, `(ours, powm, ref)` on every repetition, verifying bit-for-bit equality against `mpz_powm` before timing, and recording `CLOCK_THREAD_CPUTIME_ID` min and median in milliseconds.

### 6.1 Full 13-Size Comparison (`target/final_bench.txt`, plus warmed 256b `target/final_bench_256_warm.txt`)

Host load average during full run: start `125.48 149.69 160.32`, end `119.35 121.33 132.62`.

| bits | reps | `powm` min (ms) | `powm` med (ms) | `ref` min (ms) | `ref` med (ms) | `ours` min (ms) | `ours` med (ms) | `powm/ours` min | `powm/ours` med | `ref/ours` min | `ref/ours` med |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 256* | 105 | 0.0104 | 0.0108 | 0.0127 | 0.0130 | 0.0044 | 0.0046 | **2.349x** | **2.364x** | **2.868x** | **2.827x** |
| 256 (cold) | 105 | 0.0146 | 0.0151 | 0.0188 | 0.0190 | 0.0107 | 0.0107 | **1.367x** | **1.407x** | **1.766x** | **1.764x** |
| 384 | 105 | 0.0215 | 0.0223 | 0.0245 | 0.0252 | 0.0109 | 0.0112 | **1.977x** | **2.000x** | **2.257x** | **2.258x** |
| 512 | 105 | 0.0401 | 0.0424 | 0.0412 | 0.0450 | 0.0267 | 0.0292 | **1.501x** | **1.451x** | **1.541x** | **1.542x** |
| 768 | 45 | 0.1130 | 0.1155 | 0.1108 | 0.1138 | 0.0824 | 0.0835 | **1.371x** | **1.383x** | **1.344x** | **1.363x** |
| 1024 | 45 | 0.2319 | 0.2341 | 0.2164 | 0.2175 | 0.1852 | 0.1913 | **1.252x** | **1.224x** | **1.168x** | **1.137x** |
| 1536 | 45 | 0.6765 | 0.6898 | 0.6192 | 0.6219 | 0.5639 | 0.5711 | **1.200x** | **1.208x** | **1.098x** | **1.089x** |
| 2048 | 21 | 1.5447 | 1.5886 | 1.3508 | 1.3768 | 1.3542 | 1.3687 | **1.141x** | **1.161x** | 0.998x | **1.006x** |
| 3072 | 21 | 5.5177 | 5.6462 | 4.6342 | 5.1189 | 4.5190 | 4.5563 | **1.221x** | **1.239x** | **1.025x** | **1.123x** |
| 4096 | 21 | 11.0833 | 12.2719 | 9.6435 | 11.3379 | 10.4633 | 11.1276 | **1.059x** | **1.103x** | 0.922x | **1.019x** |
| 6144 | 15 | 30.1704 | 32.1560 | 28.2715 | 33.1901 | 28.1686 | 33.1031 | **1.071x** | 0.971x | **1.004x** | **1.003x** |
| 8192 | 15 | 73.4142 | 88.1004 | 66.8741 | 73.5880 | 68.5644 | 77.2006 | **1.071x** | **1.141x** | 0.975x | 0.953x |
| 16384 | 9 | 455.0526 | 472.6489 | 414.5675 | 430.1100 | 421.8800 | 434.6266 | **1.079x** | **1.087x** | 0.983x | 0.990x |
| 32768 | 9 | 2531.9576 | 2559.3865 | 2209.3910 | 2246.3510 | 2259.9496 | 2291.5486 | **1.120x** | **1.117x** | 0.978x | 0.980x |

*\*Note on 256 bits:* In the cold-start full run (`target/final_bench.txt`), 256 bits was the very first block (~5 ms total wall time) and ran on an efficiency core before macOS migrated the thread to a performance core (`powm 0.0146 ms`, `ref 0.0188 ms`, `ours 0.0107 ms`). Running `bench -- 1024 256` (`target/final_bench_256_warm.txt`, load average `120.01 120.99 131.96`) warms the thread onto a performance core first and yields `powm 0.0104 ms`, `ref 0.0127 ms`, `ours 0.0044 ms` (**2.349x** vs `mpz_powm`, **2.868x** vs `ref`), consistent with all 256-bit secondary-table and ablation measurements (`0.0032–0.0044 ms`).

### 6.2 Unnormalized Moduli & Small Bases (`target/final_bench.txt`)

| scenario | bits | `powm` min (ms) | `powm` med (ms) | `ours` min (ms) | `ours` med (ms) | `powm/ours` min | `powm/ours` med |
|---|---:|---:|---:|---:|---:|---:|---:|
| `unnorm_top1_big64` | 256 | 0.0071 | 0.0072 | 0.0032 | 0.0032 | **2.221x** | **2.218x** |
| `unnorm_shift1_big64` | 256 | 0.0090 | 0.0091 | 0.0040 | 0.0040 | **2.274x** | **2.247x** |
| `norm_base2` | 256 | 0.0086 | 0.0092 | 0.0035 | 0.0037 | **2.464x** | **2.456x** |
| `norm_base3` | 256 | 0.0099 | 0.0100 | 0.0037 | 0.0037 | **2.663x** | **2.655x** |
| `unnorm_top1_big64` | 512 | 0.0331 | 0.0550 | 0.0234 | 0.0490 | **1.415x** | **1.122x** |
| `unnorm_shift1_big64` | 512 | 0.0368 | 0.0374 | 0.0261 | 0.0263 | **1.410x** | **1.419x** |
| `norm_base2` | 512 | 0.0337 | 0.0340 | 0.0241 | 0.0242 | **1.400x** | **1.406x** |
| `norm_base3` | 512 | 0.0373 | 0.0379 | 0.0242 | 0.0245 | **1.543x** | **1.548x** |
| `unnorm_top1_big64` | 1024 | 0.2117 | 0.2129 | 0.1740 | 0.1761 | **1.217x** | **1.209x** |
| `unnorm_shift1_big64` | 1024 | 0.2264 | 0.2398 | 0.1826 | 0.1875 | **1.240x** | **1.279x** |
| `norm_base2` | 1024 | 0.1971 | 0.1980 | 0.1780 | 0.1789 | **1.107x** | **1.107x** |
| `norm_base3` | 1024 | 0.2291 | 0.2304 | 0.1785 | 0.1809 | **1.284x** | **1.274x** |
| `unnorm_top1_big64` | 2048 | 1.4673 | 1.4776 | 1.3108 | 1.3177 | **1.119x** | **1.121x** |
| `unnorm_shift1_big64` | 2048 | 1.5287 | 1.6335 | 1.3360 | 1.4304 | **1.144x** | **1.142x** |
| `norm_base2` | 2048 | 1.3113 | 1.4034 | 1.3320 | 1.4258 | 0.984x | 0.984x |
| `norm_base3` | 2048 | 1.5375 | 1.5905 | 1.3300 | 1.3743 | **1.156x** | **1.157x** |
| `unnorm_top1_big64` | 4096 | 10.8874 | 12.6758 | 10.2828 | 11.0127 | **1.059x** | **1.151x** |
| `unnorm_shift1_big64` | 4096 | 11.6810 | 11.9961 | 10.4048 | 11.1117 | **1.123x** | **1.080x** |
| `norm_base2` | 4096 | 10.1995 | 10.7953 | 9.8116 | 10.7762 | **1.040x** | **1.002x** |
| `norm_base3` | 4096 | 11.3067 | 13.0139 | 9.8216 | 10.7356 | **1.151x** | **1.212x** |

---

## 7. Correctness Verification (`tests/correctness.rs`)

Three integration tests compare `Modulus::pow_limb` against GMP's `mpz_powm` and additionally assert that every output is strictly canonical (`< N`, overwriting a `0xDEAD_BEEF_DEAD_BEEF`-poisoned output buffer):

1. **`edge_cases_all_regimes`**: 33 limb counts (`2..=16, 17, 18, 20, 23, 24, 27, 28, 29, 32, 48, 59, 60, 61, 64, 96, 128, 256, 512`) covering every dispatch boundary x 8 modulus shapes (`top_limb_1_min = B^(k-1)+1`, `top_limb_1_max = 2*B^(k-1)-1`, `top_bit_min = 2^(64k-1)+1`, `all_ones = 2^(64k)-1` exercising `d1 == 0`, `scale_boundary_3` with top limb `0x5555_5555_5555_5554`, `shift1_lower` with top limb `0x5555_5555_5555_5555`, `shift1_upper_d1_zero` with top limb `2^63-1` and all lower limbs `u64::MAX`, and a composite modulus divisible by `3*5*7*11*65537 = 75,695,235`) x 15 exponent shapes (`1`, zero-padded `1`, `2`, `3`, `63`, `64`, `2^63`, `2^64`, `2^64+1`, `2^64-1`, `2^128`, long zero runs, long one runs, alternating bits, and full-width runs for `k <= 64`) x 16 bases (`0, 1, 2, 3, 5, 17, 565, 566, 2_642_245, 2_642_246, 2^32-1, 2^32, 2^63-1, 2^63, 2^64-2, 2^64-1`, plus factor multiples `3, 5, 7, 11, 65537, 75_695_235, 3*75_695_235` on the composite modulus).
2. **`send_sync_concurrent_stress`**: Static compile-time `Send + Sync` assertion plus 4 concurrent threads executing 800 randomized 1024-bit exponentiations against one shared `&Modulus`.
3. **`random_one_million_vs_mpz_powm`**: **1,000,896** randomized comparisons against `mpz_powm` across 8 worker threads spanning every limb count `2..=512` (including guaranteed coverage of every `k in 129..=512`, full-width exponents at `k = 256` and `512`, mixed normalized / `top_limb=1` / `shift1` / `all-ones-top` / random moduli, and mixed small/window-boundary/full-64-bit bases).

**Results:**
- Standard release (`target/test_release.txt`): `3 passed; 0 failed` (`1,000,896` random comparisons: `ALL MATCH`, 0 compiler warnings).
- Overflow checks enabled (`RUSTFLAGS="-C overflow-checks=on"`, `target/test_overflow_checks.txt`): `3 passed; 0 failed` (`1,000,896` random comparisons: `ALL MATCH`, 0 panics in kernel). Running with overflow checks enabled caught one non-wrapping multiply in the test-harness RNG seeding (`tests/correctness.rs:356`), which was fixed with `.wrapping_mul`; zero overflows occurred inside `src/`.

---

## 8. GMP 6.3.0 Symbols Used

Listed in `src/gmp.rs`:

- **Exported internal `libgmp` 6.3.0 symbols used by the production kernel:**
  - `__gmpn_redc_1` (final Montgomery exit for `k >= 17`)
  - `__gmpn_redc_2` (Montgomery reduction for `17 <= k < 60`)
  - `__gmpn_redc_n` (subquadratic Montgomery reduction for `k >= 60`)
  - `__gmpn_binvert`, `__gmpn_binvert_itch` (`n`-limb 2-adic inverse for `__gmpn_redc_n`)
  - `__gmpn_invert_limb` (precomputed 2-by-1 reciprocal limb in `Modulus::new`)
- **Public `libgmp` 6.3.0 symbols used by the production kernel:**
  - `__gmpn_sqr`, `__gmpn_mul_1`, `__gmpn_submul_1`, `__gmpn_sub_n`, `__gmpn_tdiv_qr`, `__gmpn_copyi`, `__gmpn_cmp`
- **Additional public symbols bound only for tests and benchmarks (`tests/correctness.rs`, `examples/bench.rs`):**
  - `__gmpz_init`, `__gmpz_clear`, `__gmpz_import`, `__gmpz_export`, `__gmpz_powm`, `__gmpn_zero`

---

## 9. Exact Commands

```sh
# Build library offline
cargo build --release --offline

# Run full correctness suite (1,000,896 random + edge cases + concurrent stress)
cargo test --release --offline -- --nocapture | tee target/test_release.txt

# Re-run full correctness suite with overflow checks enabled
RUSTFLAGS="-C overflow-checks=on" cargo test --release --offline --target-dir target/ovf -- --nocapture | tee target/test_overflow_checks.txt

# Run full 13-size interleaved benchmark + unnormalized/small-base suite
cargo run --release --offline --example bench | tee target/final_bench.txt

# Warmed-up P-core 256-bit verification
cargo run --release --offline --example bench -- 1024 256 | tee target/final_bench_256_warm.txt

# Reference C reproduction
cc -O3 target/ladder_bench2.c $(pkg-config --cflags --libs gmp) -o target/ladder_bench2
./target/ladder_bench2 | tee target/ref_ladder_bench2.txt
```

---

## 10. Open / Unsettled Items

1. **Direct x86-64 measurement:** Only Apple M4 Max (`arm64`) was measured here. The implementation avoids any machine-specific intrinsics or tuning: 128-byte scratch alignment covers both 64B x86-64 and 128B arm64 cache lines, and pure-Rust `u128` multiply-add lowers cleanly to `mul`/`adc` on x86-64 and `mul`/`umulh`/`adds`/`adc` on arm64. Because GMP 6.3.0 ships native `addmul_2` assembly on x86-64 (absent on arm64), `__gmpn_redc_2` should be relatively stronger on x86-64, so the exact `redc_2 -> redc_n` crossover (`REDC_N_THRESHOLD = 60`) could shift slightly upward on x86-64.
2. **2% gap vs reference ladder at `k in {64, 128, 256, 512}` (`redc_n` regime):** At 4096–32768 bits, our kernel beats `mpz_powm` by `6–12%` and matches/beats the reference ladder at `6144` bits (`k = 96`, `1.004x`), yet trails the reference ladder by `1.7–2.5%` on power-of-two limb counts (`64, 128, 256, 512`). Controlled probing at `k = 64` showed that shifting only the stack pointer by 32 bytes (`pad4` vs `pad8`) changes the *identical* `__gmpn_sqr + __gmpn_redc_n` loop by **12%** (`9.66 ms` to `10.84 ms`) on M4 Max due to L1/memory-disambiguation aliasing against GMP's internal `alloca` scratch buffers. We intentionally did not add M4-specific stack-offset padding.
3. **Base `b = 2` at 2048 bits (`0.984x` vs `mpz_powm`):** GMP 6.3.0 includes a dedicated `_mpn_2powm` fast path for base 2 (left-shift reduction instead of `mul_1`), which edges out our generic 1-limb sliding window (`w = 6`) by 1.6% at 2048 bits (our kernel still wins for `b = 2` at 256, 512, 1024, and 4096 bits, and wins for `b = 3` and full 64-bit bases at every size).
4. **Heavy host load:** All timings were collected under host load averages of `119–200`, adding jitter to larger-size medians and causing E-core cold start on the very first 5 ms block (256 bits) of the full run.
