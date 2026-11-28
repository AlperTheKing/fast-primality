# Independent Speed and Correctness Referee Report (`grhprime`, `../impl-r2`)

## Executive Summary

An independent audit of `../impl-r2` (`grhprime`, vendoring `neon-kernel-r2`) was conducted on Apple M4 Max (`Darwin arm64`, `rustc 1.95.0`, `libgmp 6.3.0`, `flint 3.5.0`) using a clean workspace copy (`crate/`), an independent measurement and adversarial harness (`harness/`), and an optimized competitor prototype (`crate_opt/`, `harness_opt/`).

**Correctness verdict:** **No critical correctness defects found.** Across **20,442 prime decisions** (covering all 64 certified primes in `../bench/vectors/`, all 96 certified primes in `../impl-r2/bench/corpus/`, and 49 adversarial special primes), **0 primes were rejected**. Across **16.44 million trials** on extremal Carmichael, semiprime (`p(2p-1)`, `p(4p-3)`), and prime-power composites, every method respected its proven worst-case error bound. Boundary routing at `2^64`, `131071`, `131072`, and `131073` bits, 300 exact/edge cases, 240 multi-thread verdict checks (`k = 1, 2, 3, 7`), and 851 CLI checks passed without a wrong verdict.

**Speed, measurement, and fairness verdict:** **Five substantive findings affect the paper's tables or competitor comparisons:**

1. **[High — Table Data Corruption]** `REPORT_2b2.md` contains a corrupted 1536-bit `unit-neon-wide` entry (`1536-s7-minus-0.txt` stuck at `+61.9%` slower / IPC `3.50` across all 32 blocks), distorting the 1536-bit `s7` row (`1.2127` vs true `0.9266`) and Dividends table (`0.9797` vs true `1.080`). Reproduced live in our own run (`orig` at 1536b `phi8`: `1.208` units) and eliminated by copying the 24-limb modulus into the aligned scratch buffer in `pow_wide_kara_even` (`opt`: `0.923` units, `-23.62%`).
2. **[High — Unfair Competitor (Composites)]** `rqft` executes its 3-unit quadratic iteration *before* its 1-unit independent strong round, making `rqft` **2.84×–3.38× slower on composites** (`2.76–3.06` units) than necessary. Running the independent strong round first preserves the exact same acceptance event and proven `1/30840` bound while cutting composite cost by **-64.8% to -70.5%** (`0.85–1.01` units).
3. **[High — Unfair Competitor (Multi-Threading)]** `rqft` ignores `cfg.threads` and is omitted from `thread-bench` and `REPORT_2b2.md`'s threaded tables, whereas `sqft3` receives 2-thread parallelism. Implementing the 2-thread split specified in `../notes/frobenius/rqft_spec.md` §5.7 cuts 2-thread `rqft` wall time by **-44.5% to -47.5%** at `1024..4096` bits (`428 µs` at 1024b, `2.71 ms` at 2048b, `18.48 ms` at 4096b), **beating 2-thread `sqft3` by 10%–24%** across `768..4096` bits.
4. **[Medium-High — Unfair Competitor (Small-Size SQFT3, Flips 512b `phi4` Winner)]** `sqft3` incurs avoidable per-bit slice copies, per-entry heap allocations, redundant `d+e` additions, suboptimal `c = 2` squaring (`quad.rs`), and redundant screens (trial division to `997` + polygonal screens + duplicate `is_square()`). Fixing these in `crate_opt/` speeds up `sqft3` on `phi4` by **-7.57% at 512 bits** (flipping the `(512, phi4)` winner from `ours-short` `3.192u` to `sqft3` `3.169u`), **-3.04% at 768b**, **-2.62% at 1024b**, **-1.79% at 1536b**, **-1.57% at 2048b**, and **-10.45% on 512b composites**.
5. **[Medium — Threading/Schedule Bugs]** `--schedule gated` is ignored by `sqft3` (and `best` when it selects `sqft3`), causing 2-thread `best-gated` on composites to run **2.9× slower wall time and 3.9× more CPU** than 1-thread `best-gated` (`3.25 ms / 4.38 ms` vs `1.12 ms` at 2048b). Separately, `ours --schedule eager` on `S7` composites fails to cancel worker rounds after round 1 fails, running all 7 rounds (`8.02 ms` CPU at 2048b `k=2`) instead of cancelling after 2 rounds like `mr7-neon` (`2.70 ms` CPU).

**Independent reproduction (1024, 2048, 4096 bits):** Across all **144 cells** (3 sizes × 4 classes × 12 methods including all 4 power units), our independent harness agrees with `REPORT_2b2.md` to **within `0.95%`** in cycles (`results/reproduce/comparison_vs_2b2.md`). Kernel integration has **zero measurable overhead** (`<0.5%` direct vs `grhprime::Modulus` vs `PowerUnits`).

---

## 1. Build, Test Suite, and Release Profile Verification

- **Copy & build:** Copied `../impl-r2/` to `crate/` (`rsync -a --exclude target`) and built with `CARGO_BUILD_JOBS=4 cargo build --release --offline --locked`.
- **Test suite:** `cargo test --release --offline --locked -- --test-threads=2` passed **31/31** routine tests (0 failed, 13 ignored: 11 lib unit tests, 7 `tests/cli.rs`, 1 `tests/flint_threads.rs`, 5 `tests/kernel.rs`, 3 `tests/scripted.rs`, 4 `tests/verdicts.rs`). Separately ran the ignored 264-vector `sqft3::validation::vectors` test: passed (`0.81s`).
- **Release profile & binary provenance:**
  - `crate/Cargo.toml` specifies `opt-level = 3`, `lto = "thin"`, `codegen-units = 1` under `[profile.release]`.
  - `crate/bench/results-2b2/build/final-units.json` confirms all three settings on both `grhprime` (lib/bin) and `neon_kernel` (lib).
  - `shasum -a 256` of `../impl-r2/target/release/grhprime` and `../impl-r2/bench/results-2b2/single/grhprime` both equal `91e4985be25521cbadbf0bb0f8b7013298904ae0930630ff9b050f0567079200`, matching `final.json` and `single/manifest.json`.
  - `diff -ru ../neon-kernel-r2/src crate/vendor/neon-kernel-r2/src` is completely empty (byte-identical vendored kernel).

---

## 2. Detailed Findings (File, Line, Evidence, and Fix)

### Finding 1 (High): Corrupted 1536-bit `unit-neon-wide` Measurement Due to 4 KiB Heap Aliasing in `pow_wide_kara_even`

- **Files & lines:**
  - `../impl-r2/REPORT_2b2.md:406` (Dividends table: `1536 | 6 | 0.9797 | 1.2342 | 1.1221`)
  - `../impl-r2/REPORT_2b2.md:438` (Winner table: `1536 s7 unit-neon-wide = 0.3725`)
  - `../impl-r2/bench/results-2b2/single/summary.csv` (`1536-s7-minus-0.txt`, `unit-neon-wide = 3,372,883` min cycles, `1.4983` units)
  - `../impl-r2/vendor/neon-kernel-r2/src/wide.rs:176-186` (`pow_wide_kara_even` reads `np = n.as_ptr()` from heap `Modulus.n` outside the 128B-aligned odd-stride scratch `buf`)
- **Evidence:**
  - Scanning all 9 bit sizes × 114 inputs × 15 columns of `crate/bench/results-2b2/single/summary.csv` reveals `1536-s7-minus-0.txt` on `unit-neon-wide` as the sole anomalous outlier across the entire archive: `3,372,883` min cycles (`3,386,327` median, `4.00 GHz`, IPC `3.50`, `11.804M` insns) across all 32 blocks and all 16 stack offsets, versus `2,089,049` cycles (`4.00 GHz`, IPC `5.66`, `11.819M` insns) on `1536-s7-plus-0.txt` (`+61.5%` slower at identical work).
  - Re-running the exact same `grhprime bench` binary (`results/diag_512_1536/summary.csv`) gave `2,086,136` cycles (`0.9284` units) on `1536-s7-minus-0.txt`, restoring the 1536-bit Dividends to `GMP wide / Neon wide = 1.080` and `Neon wide / Neon short = 1.120` (matching `../neon-kernel-r2/REPORT.md:22`: `1.083x` and `1.118x`).
  - Our independent `bench_competitors` run (`results/competitors/comparison_clean.txt:117`) reproduced the exact same `+61.9%` slowdown live on `orig` at 1536b `phi8` (`mean = 2,765,444` cycles = `1.208` units across 2 primes), because `PowerUnits::new` allocates `Modulus.n` once per process and stack-offset shifting does not separate two heap buffers (`Modulus.n` vs `buf` inside `pow_wide_kara_even`).
- **Fix & verified result:** Copy the `N`-limb modulus `n` into `buf` at an odd 128-byte cache-line stride from `xp` and `tp` (`crate_opt/vendor/neon-kernel-r2/src/wide.rs:176-188`). In `results/competitors/comparison_clean.txt:117`, `opt` restored 1536b `phi8` `unit-neon-wide` to `2,112,202` cycles (`0.923` units, `-23.62%` class mean) with zero outliers across all inputs. Re-measure 1536 bits in `REPORT_2b2.md` after applying this fix.

### Finding 2 (High): RQFT Runs Its 3-Unit Quadratic Iteration Before Its 1-Unit Strong Round (~3× Slowdown on Composites)

- **File & lines:** `../impl-r2/src/rqft.rs:347-389`.
- **Evidence:** `iteration()` runs the full 50,000-limit `prescreen`, random `(b, c)` sampling, and 3-unit Lucas + `Q^k` evaluation first, and executes the 1-unit independent strong round only if the quadratic iteration passes (`line 372`). As a result, `REPORT_2b2.md` reports `rqft` taking `2.85–3.06` units on composites (`3.24×–4.07×` slower than `sqft3` and `ours-short`).
- **Fix & verified result:** Run cheap trial division (`<= 997`) followed by the independent strong round *first*, reusing the same `Modulus` context; only if the strong round passes, run the `<= 50,000` `gcd` + `is_square()` prescreen and RQFT iteration (`crate_opt/src/rqft.rs:689-785`). Because the strong base is drawn independently of `(b, c)`, the acceptance event and proven worst-case error bound `1/30840` are mathematically identical. Measured composite speedup (`results/competitors/comparison_clean.txt`):

| Bits | `orig` RQFT comp (Mcyc / units) | `opt` RQFT comp (Mcyc / units) | Cycle change | Speedup |
|---:|---:|---:|---:|---:|
| 512 | `0.4095` (`3.063u`) | `0.1210` (`0.909u`) | **-70.45%** | **3.38×** |
| 768 | `1.0857` (`2.838u`) | `0.3254` (`0.848u`) | **-70.03%** | **3.34×** |
| 1024 | `2.3331` (`3.051u`) | `0.7267` (`0.946u`) | **-68.85%** | **3.21×** |
| 1536 | `6.2344` (`2.764u`) | `2.1043` (`0.930u`) | **-66.25%** | **2.96×** |
| 2048 | `15.0395` (`2.949u`) | `5.1207` (`1.007u`) | **-65.95%** | **2.94×** |
| 4096 | `102.3051` (`2.847u`) | `36.0319` (`1.004u`) | **-64.78%** | **2.84×** |

### Finding 3 (High): RQFT Ignores `cfg.threads` and Is Omitted from `thread-bench`, Hiding That 2-Thread RQFT Beats 2-Thread SQFT3 by 10%–24%

- **Files & lines:** `../impl-r2/src/lib.rs:529-532`, `../impl-r2/src/rqft.rs:413-416`, `../impl-r2/src/thread_bench.rs` (no `rqft` column), `../impl-r2/REPORT_2b2.md:466-527`.
- **Evidence:** `sqft3::decide(n, cfg.threads)` uses 2 threads when `threads > 1` (1.0u `MR2` on lane 2 vs 2.3u Frobenius chain on lane 1, yielding `~2.3u` wall time), whereas `rqft::decide(n)` ignores `cfg.threads` and stays single-threaded (`~3.9u` wall time). Yet `../notes/frobenius/rqft_spec.md` §5.7 explicitly describes balancing RQFT + strong round across 2 threads: lane 1 runs the Lucas ladder (`~1.9u`), while lane 2 runs `Q^k` + the independent strong round (`~2.0u`).
- **Fix & verified result (`crate_opt/src/rqft.rs:513-785`, `results/competitors/comparison_clean.txt`):** Parallelizing RQFT across 2 threads cuts eager wall time by **-37% to -47.5%** and **beats 2-thread `sqft3` on every prime class at 768–4096 bits**:

| Bits | Class | `orig` RQFT 2t wall (µs) | `opt` RQFT 2t eager wall (µs) | Wall change | `opt` SQFT3 2t wall (µs) | RQFT-2t vs SQFT3-2t |
|---:|---|---:|---:|---:|---:|---:|
| 768 | `phi4` | 349.3 | **218.9** | -37.34% | 253.8 | **RQFT 13.8% faster** |
| 1024 | `phi8` | 771.5 | **427.9** | -44.53% | 566.6 | **RQFT 24.5% faster** |
| 1024 | `s7` | 769.5 | **427.0** | -44.51% | 521.6 | **RQFT 18.1% faster** |
| 1536 | `phi4` | 2083.6 | **1125.9** | -45.96% | 1369.1 | **RQFT 17.8% faster** |
| 2048 | `phi4` | 5117.6 | **2705.1** | -47.14% | 3272.8 | **RQFT 17.3% faster** |
| 2048 | `s7` | 5127.9 | **2709.3** | -47.17% | 3223.9 | **RQFT 16.0% faster** |
| 4096 | `phi8` | 35182.1 | **18485.7** | -47.46% | 21023.1 | **RQFT 12.1% faster** |
| 4096 | `s7` | 35099.3 | **18480.8** | -47.35% | 20478.3 | **RQFT 9.8% faster** |

Gated 2-thread RQFT (`rqft-2t-gated`, running strong round first, then parallelizing Lucas ladder vs `Q^k`) also cuts prime wall time by **-24.1% to -26.1%** at 1024–4096 bits while preserving **-64.9% to -70.4%** composite rejection cost (`0.85–1.00u`).

### Finding 4 (Medium-High): Avoidable Overhead in SQFT3 (and Small-Size RQFT) Flips the 512-bit `phi4` Winner

- **Files & lines:**
  - `../impl-r2/src/sqft3.rs:132-180` (`Ring::pow` allocates separate heap `Vec` pairs per window entry, copies `k`-limb slices across `#[inline(never)]` per bit, and recomputes `d + e` on every window multiply)
  - `../impl-r2/src/sqft3.rs:214` and `../impl-r2/src/lib.rs:535-539` (`sqft3` runs `screen()` with trial division to `997` + `is_square()` + `8N+1` + `16N+9`, then runs `n.is_square()` a second time for `N = 1 mod 8`; spec only needs trial division to `200` and one `is_square()`)
  - `../impl-r2/vendor/neon-kernel-r2/src/quad.rs:358-392, 492-509, 552-580` (`k = 8, 16` use S2 instead of S1 for `c = 2`; `k >= 12` computes `2*ab` twice per squaring)
  - `../impl-r2/src/rqft.rs:57-69, 227-258` (`pair_screen` always computes `b^2+4c`, `(D/n)`, and `b.gcd(n)` on every rejected draw; Lucas ladder calls `mont_sqr_in_place` with extra `k`-limb copy and per-bit `#[inline(never)]` dispatch)
- **Fix & verified single-thread prime/composite gains (`crate_opt/`, `results/competitors/comparison_clean.txt`, passing all 264 `sqft3::validation::vectors`):**
  - Fused `pow_quadratic_small_c` in `quad.rs` (stack-resident for `k <= 16`, flat contiguous `(d, e, d+e)` table for all `k`), specialized `c = 2` S1 squaring reusing `rb = 2*ab` and `t1 = a+b`, minimal `<= 200` prescreen without duplicate `is_square()`.
  - Fused `lucas_ladder_rqft` in `mont.rs` + `qs`-first `fast_pair_screen` in `rqft.rs` (checks `(-c/n)` first to reject 50% without computing `b^2+4c`, `(D/n)`, or `gcd(b,n)`; calls `b.gcd(n)` only on qualifying pairs).

| Bits | Class | `orig` SQFT3 (u) | `opt` SQFT3 (u) | SQFT3 chg | `ours-short` (u) | `orig` RQFT 1t (u) | `opt` RQFT 1t (u) | RQFT 1t chg |
|---:|---|---:|---:|---:|---:|---:|---:|---:|
| 512 | `phi8` | 3.527 | 3.409 | **-2.84%** | 2.433 | 3.906 | 3.785 | **-2.57%** |
| 512 | `phi4` | 3.451 | **3.169** | **-7.57%** | 3.192 | 3.893 | 3.711 | **-4.06%** |
| 512 | `s7` | 3.294 | 3.112 | **-4.47%** | 5.488 | 3.932 | 3.779 | **-2.86%** |
| 512 | `composite` | 0.769 | 0.692 | **-10.45%** | 0.864 | 3.063 | 0.909 | **-70.45%** |
| 768 | `phi4` | 3.237 | 3.133 | **-3.04%** | 3.075 | 3.520 | 3.461 | **-1.49%** |
| 768 | `s7` | 3.093 | 3.029 | **-2.02%** | 5.248 | 3.591 | 3.493 | **-2.65%** |
| 768 | `composite` | 0.733 | 0.685 | **-6.30%** | 0.781 | 2.838 | 0.848 | **-70.03%** |
| 1024 | `phi4` | 3.618 | 3.515 | **-2.62%** | 3.309 | 3.951 | 3.856 | **-2.20%** |
| 1024 | `s7` | 3.450 | 3.411 | **-0.90%** | 5.733 | 3.965 | 3.869 | **-2.19%** |
| 1536 | `phi4` | 3.339 | 3.281 | **-1.79%** | 3.380 | 3.730 | 3.737 | +0.13% |
| 2048 | `phi4` | 3.438 | 3.390 | **-1.57%** | 3.514 | 3.954 | 3.956 | -0.11% |
| 4096 | `phi4` | 3.155 | 3.139 | **-0.48%** | 3.522 | 3.850 | 3.852 | +0.08% |

**Dispatch impact:** At `(512, phi4)`, `REPORT_2b2.md:424` reports `ours-short` beating `sqft3` by `8.73%` (`dispatch.csv` selects `ours-short`). With the `c = 2` S1 + fused-pow + minimal-screen fixes, **`sqft3` (`429,812` cyc, `3.169u`) beats `ours-short` (`432,986` cyc, `3.192u`)**, flipping the `(512, phi4)` cell. At `768` and `1024` bits `phi4`, `ours-short` still wins, though its margin shrinks from `5.4% -> 1.9%` (768b) and `9.2% -> 6.2%` (1024b). At `>= 1536` bits, the original crate's single-thread prime `sqft3` and `rqft` are already within `0.1%–1.8%` of our fused implementation (and `gcd(N, P_50k)` in `rqft.rs` is `50k–174k` cycles, `4.6×–13.5×` faster than chunked `fdiv_ui` `681k–808k` cycles; `results/overhead_audit.txt`).
- *(Window table note: `crate/src/sqft3.rs:193` caps `WINDOWS` at `w = 8` for `16384` bits; `w = 9` saves ~54 ring multiplications. Conversely, `w = 7` at `1536` bits slightly beat `w = 6` on `phi8` by `0.78%` in our initial test, so keeping `w = 7` at 1536b is right.)*

### Finding 5 (Medium): `--schedule gated` Ignored by `sqft3`/`best`/`mr7*`, and Missing Worker Cancellation in `ours --schedule eager`

- **Files & lines:** `../impl-r2/src/lib.rs:431-455, 540-543`, `../impl-r2/src/sqft3.rs:545-557`.
- **Evidence (`results/thread_bench_summary.txt`, `results/cli_attack.txt`, `results/correctness_part3.txt`):**
  - On `2048-composite-0.txt` (`s7`), `best-gated` (which selects `sqft3`) at `k = 2, 3, 7` runs **both** `MR2` and the quadratic chain (`rounds = 2`, median wall `3.25 ms`, CPU `4.38 ms`) versus `1.12 ms` at `k = 1` (**2.9× slower wall time and 3.9× more CPU**), because `sqft3::decide` ignores `cfg.schedule`.
  - On the same composite, `ours-eager` (`S7`) at `k = 2` runs **all 7 rounds** (`4.57 ms` wall, `8.02 ms` CPU) and at `k = 3` runs **all 7 rounds** (`3.42 ms` wall, `7.99 ms` CPU), whereas `mr7-neon` cancels unstarted rounds and stops at `rounds = 2` (`1.37 ms` wall, `2.70 ms` CPU) / `rounds = 3` (`1.35 ms` wall, `4.00 ms` CPU). Cause: `lib.rs:431` restricts early worker cancellation (`failed.store(true)`) to `Method::Mr7 | Method::Mr7Neon` instead of `self.procedure == Procedure::Strong` (and any definitively failing round `Value::Factor` or invalid root in `Phi4`/`Phi8`).
  - `mr7` and `mr7-neon` ignore `--schedule gated` (`lib.rs:432`), always executing `k` rounds eagerly on composites (`results/cli_attack.txt:7-8`).
  - `REPORT_2b2.md`'s threaded section (`lines 466–527`) reports only primes (no composite rows), concealing these regressions.
- **Fix:** Pass `cfg.schedule` to `sqft3::decide` (under `Schedule::Gated`, run `startup` first before launching `chain`, matching 1-thread gating); enable `failed.store(true)` cancellation for `Procedure::Strong` and definitively failing `Phi4`/`Phi8` rounds under `Schedule::Eager`; respect `Schedule::Gated` on `mr7`/`mr7-neon` (or document explicitly if intentionally eager).

### Finding 6 (Low-Medium): Pre-Work Asymmetries, Stack-Offset Collision, and Minor CLI/Code Defects

1. **Pre-work asymmetry across methods (`../impl-r2/src/lib.rs:499-543`, `results/overhead_audit.txt`):**
   - `ours`, `sqft3`, `miller`: run `screen()` (trial division `<= 997` + `is_square()` + `8N+1` + `16N+9`), costing `11.6k` (512b) to `15.8k` (4096b) cycles (`3.6%` of `ours-short phi8` at 512b, `<0.02%` at 4096b). The extra polygonal checks (`8N+1`, `16N+9`) cost only `110–353` cycles (negligible, because `mpz_perfect_square_p` rejects 99.6% by residue mask).
   - `mr7` / `mr7-neon`: skip `screen()` entirely, saving `11.6k` cycles (`1.75%`) over `ours-wide` on 512b `s7` primes (`687.7k` vs `699.8k` cycles; `results/overhead_audit.txt`).
   - `rqft`: runs `gcd(N, P_50k)` + `is_square()` (`50.4k` at 512b up to `174.3k` cycles at 4096b).
   - `gmp24` / `gmp31`: call `__gmpz_probab_prime_p` directly on `Integer`'s internal `mpz_t` (zero conversion overhead; GMP performs its own internal trial division + BPSW).
   - `flint`: `native.c:80-87` calls `fmpz_init + fmpz_set_mpz + fmpz_is_probabprime + fmpz_clear`. Measured `fmpz_set_mpz` conversion cost is only `1,929–2,034` cycles (`0.53%` at 512b, `0.09%` at 1024b, `0.002%` at 4096b — negligible). Note that `fmpz_is_probabprime` includes FLINT's built-in trial division up to `p_{bits+64}` (`p_1088 = 8731` at 1024b, `p_4160 = 39541` at 4096b); calling `fmpz_is_probabprime_BPSW` (which skips trial division) is `1.6%–4.1%` cheaper on primes (`360.8k` vs `375.4k` at 512b, `2.178M` vs `2.240M` at 1024b, `95.22M` vs `96.70M` at 4096b; `results/overhead_audit.txt`). Using `fmpz_is_probabprime` is fair as FLINT's standard entry point, provided the paper states that each library baseline includes its own built-in prescreen.
2. **Duplicate stack-offset residue class (`../impl-r2/src/bench.rs:15-18`):** `OFFSETS[15]` is `16384`, which is `0 mod 4096` and `0 mod 16384`, colliding with `OFFSETS[0] = 0` (leaving 15 distinct page-offset classes instead of 16). Fix: change `16384` to `15 * 1088 = 16320` (`4032 mod 4096`).
3. **Explained 512/768-bit `unit-neon-wide` difference vs `neon-kernel-r2/REPORT.md` (NOT an integration bug):** `REPORT_2b2.md:403-404` reports `GMP wide / Neon wide = 1.2831` (512b) and `1.2555` (768b), vs `1.392x` and `1.292x` in `../neon-kernel-r2/REPORT.md:19-20`. Section 2 of `results/overhead_audit.txt` confirms `<0.5%` integration difference between `neon_kernel::Modulus`, `grhprime::Modulus`, and `PowerUnits` on fixed bases (`1.3889x` at 512b, `1.2998x` at 768b). The gap is purely because `grhprime bench` draws a **fresh random base** on every block (matching real primality testing), which defeats branch prediction on Montgomery's final conditional subtraction when `N` has a large leading byte (`512-phi4-minus-0` `top8 = 0xfd`: `105.7k` cyc, IPC `4.71` vs `512-s7-minus-0` `top8 = 0x80`: `97.7k` cyc, IPC `5.04`; `results/diag_512_1536/summary.csv`).
4. **Minor CLI / robustness defects (`results/cli_attack.txt`):**
   - `../impl-r2/src/lib.rs:511-528`: Under `--method best`, even inputs `> 2^64` report `selected_method: "trial"`, while odd multiples of 3 report `selected_method: "Phi8"/"Phi4"/"sqft3"` with `branch: "trial"`.
   - `../impl-r2/src/bench.rs:512-540` & `../impl-r2/bench/archive_v2.py:116`: `grhprime bench` fails with `FileNotFoundError: .cargo/config.toml` when invoked from outside the crate directory (uses relative cwd instead of `CARGO_MANIFEST_DIR`).
   - `../impl-r2/src/lib.rs:627`: `out.serial_cpu_ns = caller_ns - caller_lane;` uses unchecked subtraction; change to `caller_ns.saturating_sub(caller_lane)`.

---

## 3. Independent Benchmark Reproduction & Kernel Integration Parity

### 3.1 Kernel Unit Parity via Program's Own Unit Benchmark (`results/prog_bench_1024_4096`)

Running `crate/target/release/grhprime bench --bits 1024,2048,4096` (32 blocks at 1024/2048b, 16 blocks at 4096b, 20 inputs/size) reproduces `../neon-kernel-r2/REPORT.md` to `<0.6%` (`results/prog_units_and_threads.txt`):

| Bits | `unit-mpz-wide` (Mcyc) | `unit-mpz-base2` (Mcyc) | `unit-neon-wide` (Mcyc) | `unit-neon-short` (Mcyc) | `mpz / nw` (R2 kernel) | `nw / ns` (R2 kernel) |
|---:|---:|---:|---:|---:|---:|---:|
| 1024 | 0.7663 | 0.6540 (`0.8535x`) | 0.7042 | 0.6135 | `1.0881x` (`1.092x`) | `1.1479x` (`1.136x`) |
| 2048 | 5.1097 | 4.3261 (`0.8467x`) | 5.1225 | 4.4576 | `0.9975x` (`0.999x`) | `1.1492x` (`1.139x`) |
| 4096 | 35.9747 | 31.3851 (`0.8724x`) | 35.9721 | 31.7047 | `1.0001x` (`1.000x`) | `1.1346x` (`1.133x`) |

Direct calls to `neon_kernel::Modulus` vs `grhprime::Modulus` vs `PowerUnits` in `results/overhead_audit.txt` and `results/reproduce/comparison_vs_2b2.md` confirm **zero integration loss** (`-0.20%` to `+0.13%` on `pow_wide`; `PowerUnits::run_short` is actually `0.2%–3.6%` faster than fixed `> 2^63` bases because `sampler::short()`'s `min(u1,u2,u3)` law has smaller median `0.206 * 2^64`). Per-call `Modulus::new` takes only `2,975` cycles (512b) to `13,340` cycles (4096b, `<0.04%`).

### 3.2 Independent Protocol v2 Reproduction vs `REPORT_2b2.md` (`1024, 2048, 4096` bits)

Measured with our independent harness (`harness/src/bin/reproduce_bench.rs`, `measure.c` using `proc_pid_rusage(RUSAGE_INFO_V4)` + `CLOCK_THREAD_CPUTIME_ID`, 16 verified distinct mod-4096/mod-16384 stack offsets `0, 1088, ..., 16320`, 32 interleaved blocks at 1024/2048b, 16 blocks at 4096b, 20 corpus inputs/size).
- **Load average:** `8.51, 6.07, 5.57` at start; `8.07` after 1024b; `7.07` after 2048b; `4.62, 5.42, 5.38` at end (`results/reproduce/reproduce_log.txt`).
- **Agreement with `REPORT_2b2.md`:** **Max absolute cycle discrepancy across all 144 cells is `0.95%`** (`2048 s7 sqft3`: `-0.95%`; every 1024b and 4096b cell agrees within `0.58%`). Full cell-by-cell comparison is saved in `results/reproduce/comparison_vs_2b2.md`.

#### Reproduced Class Means: Minimum Cycles (Mcyc), Units (`cyc / unit-mpz-wide`), Thread CPU (ms), and Diff vs `REPORT_2b2.md`

| Bits | Class | `best` | `ours-short` | `ours-wide` | `sqft3` | `rqft` | `mr7-neon` | `gmp24` | `flint` | `u-mpz-w` | `u-mpz-2` | `u-neon-w` | `u-neon-s` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| **1024** | `phi8` (Mcyc) | 1.8919 | 1.8890 | 2.1766 | 2.7979 | 3.0394 | 4.9207 | 3.2756 | 2.2418 | 0.7652 | 0.6559 | 0.6990 | 0.6112 |
| | `phi8` (u / Δ2b2) | 2.472 (-0.4%) | 2.469 (-0.3%) | 2.845 (-0.4%) | 3.657 (-0.4%) | 3.972 (-0.1%) | 6.431 (-0.4%) | 4.281 (+0.1%) | 2.930 (-0.3%) | 1.000 (+0.1%) | 0.857 (-0.2%) | 0.914 (-0.6%) | 0.799 (-0.2%) |
| | `phi4` (Mcyc) | 2.5310 | 2.5288 | 2.9144 | 2.7800 | 3.0224 | 4.9446 | 3.2805 | 2.2368 | 0.7689 | 0.6530 | 0.7045 | 0.6148 |
| | `phi4` (u / Δ2b2) | 3.292 (-0.1%) | 3.289 (-0.2%) | 3.791 (-0.4%) | 3.616 (-0.5%) | 3.931 (-0.5%) | 6.431 (-0.4%) | 4.267 (-0.0%) | 2.909 (-0.3%) | 1.000 (+0.0%) | 0.849 (+0.2%) | 0.916 (-0.4%) | 0.800 (-0.3%) |
| | `s7` (Mcyc) | 2.6315 | 4.3717 | 4.9247 | 2.6318 | 3.0312 | 4.9115 | 3.2767 | 2.2464 | 0.7641 | 0.6531 | 0.6999 | 0.6103 |
| | `s7` (u / Δ2b2) | 3.444 (+0.1%) | 5.722 (-0.1%) | 6.445 (-0.4%) | 3.444 (+0.1%) | 3.967 (-0.3%) | 6.428 (-0.4%) | 4.289 (+0.0%) | 2.940 (-0.3%) | 1.000 (+0.2%) | 0.855 (-0.1%) | 0.916 (-0.4%) | 0.799 (-0.1%) |
| | `comp` (Mcyc) | 0.6280 | 0.6366 | 0.7229 | 0.6272 | 2.3288 | 0.7086 | 0.6626 | 0.7133 | 0.7685 | 0.6544 | 0.7009 | 0.6122 |
| | `comp` (u / Δ2b2) | 0.817 (-0.1%) | 0.828 (-0.2%) | 0.941 (-0.5%) | 0.816 (-0.0%) | 3.030 (-0.5%) | 0.922 (-0.5%) | 0.862 (+0.1%) | 0.928 (-0.4%) | 1.000 (+0.3%) | 0.852 (+0.3%) | 0.912 (-0.5%) | 0.797 (-0.3%) |
| **2048** | `phi8` (Mcyc) | 13.446 | 13.438 | 15.510 | 17.583 | 20.163 | 35.811 | 19.520 | 14.566 | 5.103 | 4.326 | 5.106 | 4.452 |
| | `phi8` (u / Δ2b2) | 2.635 (+0.1%) | 2.634 (-0.1%) | 3.040 (-0.2%) | 3.446 (-0.8%) | 3.952 (-0.4%) | 7.018 (-0.2%) | 3.826 (+0.1%) | 2.855 (+0.2%) | 1.000 (-0.1%) | 0.848 (+0.1%) | 1.001 (-0.2%) | 0.872 (-0.2%) |
| | `phi4` (Mcyc) | 17.480 | 17.954 | 20.685 | 17.449 | 20.193 | 35.849 | 19.540 | 14.532 | 5.110 | 4.325 | 5.108 | 4.457 |
| | `phi4` (u / Δ2b2) | 3.421 (-0.5%) | 3.514 (+0.2%) | 4.048 (-0.1%) | 3.415 (-0.8%) | 3.952 (-0.3%) | 7.016 (-0.2%) | 3.824 (-0.1%) | 2.844 (+0.1%) | 1.000 (-0.0%) | 0.846 (-0.1%) | 1.000 (-0.1%) | 0.872 (-0.2%) |
| | `s7` (Mcyc) | 17.063 | 31.277 | 35.845 | 17.062 | 20.169 | 35.831 | 19.522 | 14.525 | 5.106 | 4.327 | 5.103 | 4.449 |
| | `s7` (u / Δ2b2) | 3.342 (-0.8%) | 6.125 (-0.0%) | 7.020 (-0.2%) | 3.341 (-0.95%) | 3.950 (-0.4%) | 7.017 (-0.2%) | 3.823 (-0.1%) | 2.845 (+0.1%) | 1.000 (-0.1%) | 0.847 (-0.0%) | 0.999 (-0.3%) | 0.871 (-0.1%) |
| | `comp` (Mcyc) | 4.414 | 4.473 | 5.120 | 4.401 | 14.990 | 5.100 | 4.356 | 4.622 | 5.097 | 4.320 | 5.095 | 4.444 |
| | `comp` (u / Δ2b2) | 0.866 (-0.3%) | 0.878 (+0.1%) | 1.004 (-0.6%) | 0.863 (-0.4%) | 2.941 (-0.4%) | 1.001 (-0.3%) | 0.855 (+0.2%) | 0.907 (+0.2%) | 1.000 (+0.2%) | 0.848 (+0.0%) | 1.000 (-0.2%) | 0.872 (-0.2%) |
| **4096** | `phi8` (Mcyc) | 95.283 | 95.300 | 108.462 | 114.390 | 138.997 | 252.139 | 122.773 | 93.659 | 36.081 | 31.411 | 36.040 | 31.768 |
| | `phi8` (u / Δ2b2) | 2.641 (-0.0%) | 2.641 (-0.1%) | 3.006 (-0.0%) | 3.170 (+0.0%) | 3.852 (+0.0%) | 6.988 (-0.2%) | 3.403 (-0.1%) | 2.596 (-0.5%) | 1.000 (+0.1%) | 0.871 (-0.1%) | 0.999 (-0.1%) | 0.881 (-0.0%) |
| | `phi4` (Mcyc) | 113.741 | 126.934 | 144.637 | 113.673 | 138.599 | 252.059 | 122.960 | 93.560 | 36.010 | 31.333 | 36.016 | 31.686 |
| | `phi4` (u / Δ2b2) | 3.159 (+0.2%) | 3.525 (+0.0%) | 4.017 (-0.0%) | 3.157 (+0.0%) | 3.849 (-0.1%) | 7.000 (-0.1%) | 3.415 (-0.3%) | 2.598 (-0.4%) | 1.000 (+0.0%) | 0.870 (-0.1%) | 1.000 (-0.1%) | 0.880 (-0.1%) |
| | `s7` (Mcyc) | 112.461 | 221.975 | 251.836 | 112.299 | 138.784 | 252.269 | 122.428 | 93.529 | 35.977 | 31.420 | 35.984 | 31.700 |
| | `s7` (u / Δ2b2) | 3.126 (+0.1%) | 6.170 (+0.0%) | 7.000 (-0.1%) | 3.121 (-0.0%) | 3.858 (-0.0%) | 7.012 (+0.1%) | 3.403 (-0.2%) | 2.600 (-0.6%) | 1.000 (-0.2%) | 0.873 (+0.1%) | 1.000 (-0.1%) | 0.881 (-0.1%) |
| | `comp` (Mcyc) | 31.408 | 31.735 | 36.089 | 31.436 | 102.554 | 35.981 | 31.421 | 31.967 | 36.036 | 31.322 | 35.951 | 31.661 |
| | `comp` (u / Δ2b2) | 0.872 (+0.0%) | 0.881 (-0.2%) | 1.001 (+0.1%) | 0.872 (-0.0%) | 2.846 (-0.2%) | 0.999 (-0.1%) | 0.872 (-0.1%) | 0.887 (-0.1%) | 1.000 (+0.2%) | 0.869 (-0.1%) | 0.998 (-0.1%) | 0.879 (-0.2%) |

*(Minimum thread CPU times in ms and median-of-offset-minima values for every cell are recorded in `results/reproduce/class_means.csv` and `results/reproduce/comparison_vs_2b2.md`; e.g., `best` min CPU is `0.4799 / 0.6426 / 0.6675 / 0.1591 ms` at 1024b, `3.3808 / 4.4174 / 4.3221 / 1.1159 ms` at 2048b, and `23.9082 / 28.6113 / 28.3065 / 7.9201 ms` at 4096b across `phi8 / phi4 / s7 / composite`.)*

---

## 4. Correctness Audit (What Was Checked and Found Correct)

| Test Category | Scope & Size | Result | Evidence File |
|---|---|---|---|
| External vector corpus (`../bench/vectors/`) | All **127** records (64 certified primes 1024..16384b incl. 2924b `653*M*2^1536+1`; 63 composites: semiprimes, `p(2p-1)`, `p(4p-3)`, k-family, Carmichael, prime powers, `psi_1..psi_13`) × 11 methods | **3,866** prime tests: **0 rejections**; **0** composite false passes | `results/correctness_part1.txt` |
| Benchmark corpus (`../impl-r2/bench/corpus/`) | All **114** records (96 certified primes, 18 composites, 512..16384b) × 11 methods | **5,796** prime tests: **0 rejections**; **0** composite false passes | `results/correctness_part1.txt` |
| Adversarial special primes | **49** primes (first 24 primes above `2^64` verified by deterministic `miller`; 8 primes `2^p-1` up to `p=2281`; 8 high-`v_3` primes `k*3^u ± 1` up to `u=200`; 5 primes `k*2^m+1` up to `m=2048`; 4 `1 mod 8` primes with least NQR `>= 31`) × 11 methods × 20 reps | **10,780** prime tests: **0 rejections** | `results/correctness_part1.txt` |
| Exact & boundary inputs | 25 edge values (`-2^64-13, -7, -2, -1, 0, 1, 2, 3, 4, 5, 7, 9, 15, 41, 997, 998, 999, 1009, 49999, 50003, 50021, 2^64-59, 2^64-1, 2^64, 2^64+1`) × 12 methods (incl. `miller`) | **300/300** exact match (0 errors) | `results/correctness_part2.txt` |
| `131071 / 131072 / 131073`-bit routing | Unscreened odd inputs in all 3 odd classes (`phi8, phi4, s7`) at each exact bit width (1 full witness round per call) | **9/9** exact routing: `short` at `131071/131072`, automatic `wide` fallback at `131073`; `best` routes to `Phi8`/`sqft3` at `<=131072` and `sqft3` on all classes at `131073` | `results/correctness_part2.txt` |
| Extremal composites (false-pass bounds) | All 9 extremal 65-bit 3-prime Carmichael numbers (`THEOREMS.md` §2.1–2.2), 162-bit `N_1`, `p^2`, `p^3`, `p(2p-1)`, `p(4p-3)` (`1 mod 8` & `5 mod 8`) × 6 methods (200k trials each, 40k on `N_1`) + 500 trials/method on 397-digit 3-prime Carmichael composite | **16.44M** trials: all empirical rates consistent with theory and proven bounds (`max z = +2.80`, 0 bound violations); screens reject `p^2`, `p(2p-1)`, `p(4p-3)` (`1 mod 8`) with `0/200k` passes | `results/correctness_part2.txt`, `results/correctness_part3.txt` |
| Threading & schedules | `k = 1, 2, 3, 7` × `{gated, eager}` × 6 methods × 5 inputs (`1024` primes & composites) + `thread-bench` on `2048-s7` prime & composite | **240/240** verdicts and CPU-accounting invariants correct; schedule/cancellation defects documented in Finding 5 | `results/correctness_part3.txt`, `results/thread_bench_summary.txt` |
| CLI & JSON schema | Formats (`0x`, `+`, `-`, whitespace), `--file`, all methods, bound fields, `--threads 1000000`, 23 invalid-arg cases, directory/empty file, `--help`, closed/broken stdout (via `tests/cli.rs`) | **851/851** checks passed (0 failures; 4 minor findings logged above) | `results/cli_attack.txt` |

*(Note on `131071/131072`-bit routing: verified using unscreened odd composites in all three classes mod 8 that execute a full witness round rather than searching for 131k-bit primes, which exercises the exact `SHORT_MAX_BITS` dispatch and `best::select` boundaries directly.)*

### Extremal Composite False-Pass Rate Summary (`results/correctness_part2.txt`)

| Input Family (pooled trials per method) | `ours-short` | `ours-wide` | `best` | `sqft3` | `rqft` | `mr7-neon` | Theoretical / Bound |
|---|---:|---:|---:|---:|---:|---:|---:|
| 3 `S7` 65b extremals (600k) | `37` (`6.17e-5`) | `44` (`7.33e-5`) | `0` | `0` | `0` | `38` (`6.33e-5`) | `6.10e-5` / `<= 6.15e-5` |
| 3 `Phi4` 65b extremals (600k) | `25` (`4.17e-5`) | `45` (`7.50e-5`) | `37` (`6.17e-5`) | `0` | `0` | `1` (`1.67e-6`) | `6.10e-5` / `<= 6.15e-5` |
| 3 `Phi8` 65b extremals (600k) | `35` (`5.83e-5`) | `35` (`5.83e-5`) | `25` (`4.17e-5`) | `0` | `0` | `0` | `6.10e-5` / `<= 6.15e-5` |
| `S7_N1` 162b Carmichael (40k) | `2` (`5.00e-5`) | `4` (`1.00e-4`) | `0` | `0` | `0` | `6` (`1.50e-4`, `z=+2.28`) | `6.10e-5` |
| `p^2`, `p^3` above `2^64` (400k) | `0` | `0` | `0` | `0` | `0` | `0` | `0` (screened / `< 10^-13`) |
| `p(2p-1)` (`66b`, 200k) | `0` | `0` | `0` | `0` | `0` | `11` (`5.50e-5`) | `0` (`ours`), `6.10e-5` (`mr7`) |
| `p(4p-3)` `1 mod 8` (`65b`, 200k) | `0` | `0` | `0` | `0` | `0` | `0` | `0` (`16N+9` screen) |
| `p(4p-3)` `5 mod 8` (`65b`, 200k) | `5` (`2.50e-5`) | `6` (`3.00e-5`) | `9` (`4.50e-5`) | `0` | `0` | `0` | `3.05e-5` (`2^-15`) |
| 397-digit Carmichael (`1318b`, 500) | `0` | `0` | `0` | `0` | `0` | `0` | `<= 6.15e-5` |

---

## 5. Evidence Index

All raw logs, CSVs, and prototype code are preserved inside this workspace:
- `crate/`: clean copy of `../impl-r2/` (built & tested).
- `crate_opt/`: optimized copy fixing `pow_wide_kara_even` 1536b aliasing, SQFT3 fused exponentiation + `c = 2` S1 + minimal `<= 200` screen, and RQFT strong-first order + fast pair screen + fused Lucas ladder + 2-thread parallelism.
- `harness/`, `harness_opt/`, `scripts/cli_attack.py`: independent measurement and adversarial audit harnesses.
- `results/overhead_audit.txt`: kernel integration parity, counter overhead, `Modulus::new`, `screen997`, FLINT conversion/BPSW, RQFT prescreen & pair-screen ablations, and decision-level overhead.
- `results/diag_512_1536/`: re-run of `grhprime bench` at 512 & 1536 bits confirming the 1536b `results-2b2` anomaly and 512b fresh-base branch effect.
- `results/prog_bench_1024_4096/`, `results/prog_units_and_threads.txt`: program's own unit benchmark at 1024, 2048, 4096 bits.
- `results/competitors/comparison_clean.txt`, `orig_summary.csv`, `opt_summary.csv`: head-to-head `crate/` vs `crate_opt/` measurements at 512–4096 bits (1-thread and 2-thread, primes and composites separated).
- `results/reproduce/comparison_vs_2b2.md`, `reproduce_log.txt`, `class_means.csv`, `summary.csv`, `samples.csv`: full independent Protocol v2 reproduction at 1024, 2048, 4096 bits.
- `results/thread_bench_2048_s7.csv`, `thread_bench_2048_comp.csv`, `thread_bench_summary.txt`: 1/2/3/7-thread prime & composite measurements.
- `results/correctness_part1.txt`, `correctness_part2.txt`, `correctness_part3.txt`, `cli_attack.txt`: complete adversarial correctness and CLI test evidence.
