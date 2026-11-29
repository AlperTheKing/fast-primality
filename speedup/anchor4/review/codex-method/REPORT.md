# Measurement review of A4, Miller–Rabin and SQFT3

A4 has the smallest total time in every panel of sampled probable primes under the repository’s warm-process, common-arithmetic comparison. On the 100 inputs of 2048 bits at $k=128$, A4 averages **6.46 Miller–Rabin (MR) rounds**, with an upper median of **5.50** and a maximum of **23.44**. The reference SQFT3 decisions take **3.37×** A4’s total time. The corresponding **9.90×** for MR is an estimate extrapolated from eight-round batches.

The numerical summaries reproduce across all ten files. Two reporting details change how to read them. Both 8192-bit maxima come from A4’s own rounds, and one close loss to SQFT3 disappears when the summarizer counts losses using a rounded ratio. This review uses source inspection and offline calculations on the saved records. The result headers omit the generating binary’s revision. The current source and an archived source copy differ on the planner’s threshold for considering exact-boundary plans. Historical round counts and outlier classifications below therefore come from the saved rows. [Current planner](../../a4.c#L626) · [Archived planner](../code-review/a4_copy.c#L625)

## 1. What the baselines measure

**Miller–Rabin.** On these odd inputs, `mr_rounds` performs the textbook strong test. It decomposes $n-1=2^s d$ with $d$ odd once per batch. Each round draws a base, converts it to Montgomery form, and computes $x=a^d\bmod n$. Initial $+1$ or $-1$ passes the round. Otherwise, up to $s-1$ squarings look for $-1$. An intervening $+1$ or exhaustion exposes a witness and ends the decision. A separate gcd would be redundant because a nonunit cannot power to either sign of 1. The baseline adds no trial sieve, Fermat pass or base-2 pretest. [MR implementation](../../a4.c#L674)

The sampler masks the unused high bits, rejects values at least $n$, and rejects zero. Under uniform random bits this makes each base in $[1,n-1]$ equally likely, without modulo bias. The endpoints are trivial passes, consistent with the classical strong-liar bound on this interval. Each base gets a fresh odd-power table. MR and A4’s random scalar rounds call the **same** left-to-right sliding-window function with the reference exponent-length width policy. A4 and SQFT3 ring powers use the corresponding ring window where applicable. All use the same scalar Montgomery kernel for full-width products and squares, including GMP’s distinct multiplication and squaring primitives and the same reduction code. The fixed small-base chains can legitimately use cheaper operations. [Sampler and scalar window](../../a4.c#L78) · [A4 scalar round](../../a4.c#L1035) · [Reference kernel](../../../../grhprime/notes/frobenius/sqft3_fast.c#L350) · [Window widths](../../../../grhprime/notes/frobenius/sqft3_fast.c#L580)

**The MR unit includes one eighth of setup.** One timed call builds the modulus context, allocates scratch, splits $n-1$, runs eight rounds on a prime, and frees its storage. The driver divides elapsed time by eight, takes the per-input median, and multiplies by $h=\lceil k/2\rceil$ for the `mr64_ms` or `mr128_ms` column. Those counts follow from $4^{-h}\le 2^{-k}$. Batching is a reasonable way to measure round cost. It understates the cost of a single stand-alone round and can overstate full-batch time. With setup/teardown $S$ and mean round work $R$, the projection is $hR+(h/8)S$. A single full decision costs $hR+S$ under the same model. The excess is $7S$ or $15S$, in MR’s disfavour. The files do not isolate $S$. This scaling also presumes all eight rounds ran, so it is unsuitable for composites that stop at the first witness. [Timing and projection](../../a4.c#L1705)

**SQFT3.** The timer calls the included reference implementation directly as `decide(n, t, 3, 0, &rg, &D, 0)`. That selects SQFT3, the deterministic least-nonresidue rule where a choice is needed, and tracing off. It includes the trial primes below 200, the residue-class-specific square check and choice of $c$, context construction, MR2 startup, per-round sampling with the norm/Jacobi test, the full ring tests, propagation of cubic state between rounds, and cleanup. The reference bound applies to each admissible choice of $c$. A4’s handoff uses the separate `sqft3_os` wrapper with the same decision structure and a different sampler. In the stand-alone reference the large-input sampler imports words into GMP integers and computes the symbol via `qr_mpz`. The wrapper samples limbs and uses a Montgomery norm and `mpz_jacobi`. This can matter even when both methods use the same arithmetic for the long powers. [Benchmark call](../../a4.c#L1717) · [Reference decision](../../../../grhprime/notes/frobenius/sqft3_fast.c#L1101) · [Reference sampling](../../../../grhprime/notes/frobenius/sqft3_fast.c#L1025) · [A4 handoff](../../a4.c#L732)

For the stated bound $16/331776^t\le 2^{-k}$, the first admissible integer satisfies $331776^t\ge 2^{k+4}$. The thresholds $(k+4)/\log_2(331776)$ are 7.19744 and 14.17678. **Eight and fifteen rounds are minimal**, as the file headers say. The certified bits $t\log_2(331776)-4$ go from 124.38 to 142.72 between 7 and 8 rounds, and from 252.76 to 271.10 between 14 and 15. The accompanying script also verifies the counts using integer powers. [Round calculation](../../a4.c#L1692) · [Repository statement of Proposition 20](../../../../grhprime/notes/frobenius/sqft3_spec.md#L174) · [Seysen’s paper](https://eprint.iacr.org/2005/462)

## 2. Where the A4 clock starts and stops

The driver reads and parses $n$ before taking the first timestamp. It brackets exactly one call to `a4_decide` with `CLOCK_MONOTONIC`. That includes the per-input grouped trial division and search for small factors of $n\pm1$, square and nonresidue checks, Montgomery setup, allocation, valuations, the fixed chain or chains actually attempted, plan selection and exponent checks, anchor and membership tables, random sampling, ring and scalar rounds, and cleanup. If A4 hands off, the clock continues through the fallback decision. Even formatting the per-input result fields inside the function is charged. Process launch, input generation, decimal parsing, benchmark bookkeeping, sorting repetitions, and printing the result line lie outside this interval. [Driver](../../a4.c#L1665) · [Decision entry and screening](../../a4.c#L1094) · [Final plan and tables](../../a4.c#L1525) · [Cleanup and fallback](../../a4.c#L1606)

**The global prime table is built inside the first timed call.** `primes_init` builds the sieve and grouped-prime products when the required bound exceeds the cached limit. Later calls of the same size return immediately from initialization and still pay for scanning the table. The panel recipe starts a new process for each size and target, and specifies three repetitions per input. Only the first A4 call in such a panel pays the build cost. The median of its three times will usually hide a slow first call. Thus `a4_ms` measures a complete warm decision on a parsed integer. A cold single-number API or CLI measurement would have to account separately for building the table or launching the process. [Table cache](../../a4.c#L96) · [Call inside the decision](../../a4.c#L1117) · [Panel recipe](../../Makefile#L26)

## 3. What seeded timing controls

The bit generator in the timed runs is SplitMix64. A4 and MR draw from one fixed initial state that advances through inputs and repetitions. A4’s draws affect where MR starts, and reversing input order would change that stream assignment. Reference SQFT3 always uses a separate state initialized to `0x1234567 + repetition_index` for every input, even without `--seeded`. Inputs of the same width can therefore encounter some of the same candidate draws. The seed setup for this reference call is outside the timer, but drawing and testing its samples is inside. [A4 byte source](../../a4.c#L46) · [Reference generator](../../../../grhprime/notes/frobenius/sqft3_fast.c#L71) · [Seeding in the timing loop](../../a4.c#L1705)

On genuine primes the A4 plan is determined by $n,k$, all MR bases pass, and all prescribed SQFT3 rounds run. The expensive exponent lengths are fixed for a given plan. There is no evident mechanism selecting cheap A4 plans through the timing seed. Individual times can still change through rejection-sampling retries, Jacobi tests, A4 membership searches, MR’s short squaring tail, and SQFT3 branches. Methods also request different numbers of random bytes. A fast deterministic generator removes real OS-randomness costs in unequal amounts. The sign and size of the net timing effect cannot be recovered from these files. The per-composite error bounds assume fresh independent uniform draws. A fixed public timing stream gives reproducible paths and cannot substantiate those guarantees against an adversary. [A4 membership search](../../a4.c#L367) · [Ring sampling](../../a4.c#L927) · [Randomness assumptions](../../PROOF.md)

## 4. Which inputs the sample represents

`gen_primes.py` uses Python’s separately seeded `random.Random`. Forcing the high and low bits maps the same number of bit strings to each odd integer of the requested length. Screening multiples of the primes 3 through 97 preserves every prime at these sizes. The generator passes batches of 64 survivors to the normal A4 CLI at its default $k=128$ with OS randomness, preserves stream order, and stops after the requested number of acceptances. It never inspects elapsed time, anchor richness or plan. Both timing targets use the same saved integers. [Generator](../../data/gen_primes.py#L9) · [CLI defaults](../../a4.c#L1746) · [CLI verdict](../../a4.c#L1806)

If the one-sided test accepts every true prime, every such prime has the same selection probability under the uniform candidate model, including those with few usable factors of $n\pm1$. Calling A4 to label the inputs does not itself favour A4 within the prime population. The saved labels are **probable primes**. A bug that rejects an awkward class of primes would omit them, and a composite could pass. The $2^{-128}$ claim bounds acceptance given a composite. With prime fraction $p$ among screened candidates, the composite fraction among acceptances is at most $(1-p)2^{-128}/[p+(1-p)2^{-128}]$ under the stated assumptions. Checking only saved inputs addresses contamination. Checking every candidate up to the stopping point with independent code also tests for omissions. The repository already records an independent GMP probable-prime replay matching all 100 entries at 4096 bits and the first 12 of 24 at 8192 bits. The replays corroborate the selection. A primality certificate would establish the label for an individual input. [Replay method](../bench-integrity/check_stream.py) · [4096-bit replay](../bench-integrity/stream_4096.log) · [8192-bit partial replay](../bench-integrity/stream_8192_a.log)

## 5. Recomputed panel statistics

From `speedup/anchor4`, run `python3 review/codex-method/recompute.py`. The script reads the ten result files and five ordered input lists with the Python standard library. Each result has a matching input position, width and compatible recorded orders. All 848 rows across 424 distinct inputs end in `probable-prime`, without a baseline-rejection suffix. Every printed exponent meets its file’s target. The rows occupy the same positions in the two panels for each bit length. Identification is positional because the result format omits $n$. [Recomputation script](recompute.py) · [Result files](../../results)

For each input, the driver independently sorts each method’s repetition times and takes its median. The file’s `a4/mr1` is the ratio of those medians, printed to two decimals. The A4 mean and order statistics use that field directly. For sorted values with zero-based indices, p10, p50 and p90 use `N//10`, `N//2` and `(9*N)//10`. Thus the 100-row panels use the 11th, 51st and 91st values, and the 24-row panels the 3rd, 13th and 22nd. The labelled median is the upper middle value. For example, the two middle values at 4096 bits and $k=256$ average to 7.015 rounds, while the reported upper median is 7.09. [Summarizer](../../data/summarize.py#L17) · [Table generator](../../data/table.py#L35)

The SQFT3 mean averages `sqft3_ms / mr1_ms` for individual inputs. Each total ratio divides the sum of the printed baseline times by the sum of the printed A4 times, weighting by time. At 2048 bits and $k=128$ the sums in milliseconds are 752.896 for A4, 7,456.640 for projected MR and 2,536.275 for SQFT3. Digits lost when the driver wrote the file cannot be recovered. The following values match the summarizer at its displayed precision.

| Bits | k | N | A4 mean | p10 | p50 (upper) | p90 | Max | SQFT3 mean (MR rounds) | Total MR / A4 | Total SQFT3 / A4 |
|---|---|---|---|---|---|---|---|---|---|---|
| 512 | 128 | 100 | 8.78 | 5.82 | 6.94 | 13.53 | 27.24 | 28.04 | 7.29 | 3.19 |
| 1024 | 128 | 100 | 7.64 | 5.01 | 6.27 | 11.80 | 25.38 | 24.69 | 8.37 | 3.23 |
| 2048 | 128 | 100 | 6.46 | 3.93 | 5.50 | 9.03 | 23.44 | 21.77 | 9.90 | 3.37 |
| 4096 | 128 | 100 | 5.63 | 3.58 | 4.79 | 9.25 | 21.77 | 19.95 | 11.37 | 3.54 |
| 8192 | 128 | 24 | 4.99 | 3.35 | 4.34 | 6.70 | 15.72 | 19.33 | 12.83 | 3.87 |
| 512 | 256 | 100 | 13.17 | 7.44 | 9.93 | 22.76 | 47.50 | 51.50 | 9.74 | 3.92 |
| 1024 | 256 | 100 | 11.62 | 6.24 | 9.16 | 19.82 | 44.82 | 45.47 | 11.02 | 3.91 |
| 2048 | 256 | 100 | 9.58 | 5.09 | 7.64 | 14.65 | 41.52 | 40.17 | 13.38 | 4.20 |
| 4096 | 256 | 100 | 8.36 | 4.79 | 7.09 | 14.46 | 38.24 | 36.70 | 15.31 | 4.39 |
| 8192 | 256 | 24 | 7.15 | 4.41 | 5.49 | 9.46 | 29.08 | 35.61 | 17.92 | 4.99 |

**Individual losses and plan counts.** A two-sided plan uses at least one torus anchor (`nt > 0`). The loss columns count inputs on which A4 took longer than SQFT3, first using the summarizer’s rounded `sqft3/a4 < 1` test and then comparing the saved millisecond values.

| Bits | Two-sided, k=128 | Two-sided, k=256 | SQFT3 handoffs at each k | Losses, k=128 (ratio / ms) | Losses, k=256 (ratio / ms) |
|---:|---:|---:|---:|---:|---:|
| 512 | 23 | 23 | 5 | 3 / 3 | 0 / 1 |
| 1024 | 36 | 35 | 2 | 2 / 2 | 2 / 2 |
| 2048 | 22 | 26 | 4 | 4 / 4 | 4 / 4 |
| 4096 | 29 | 30 | 1 | 1 / 1 | 1 / 1 |
| 8192 | 6 | 9 | 0 | 0 / 0 | 0 / 0 |

At 512 bits and $k=256$, input 44 took 1.4860 ms for A4 and 1.484 ms for SQFT3. The printed ratio of 1.00 hides the loss. The script’s `--section plans` also prints the frequency of every pair of round counts. [Close result](../../results/random_512_k256.txt#L45)

**Tail interpretation.** SQFT3 handoffs account for the largest A4 cost in MR units at 512 through 4096 bits for both targets. At 8192 bits the maximum at each target is input 7. Its side orders are only 6 and 4, and its single ring round is followed by 11 or 24 scalar rounds. The blanket sentence about maxima in `data/table.py` is therefore wrong for two panels. A handoff includes any A4 work done first, but its time need not exceed stand-alone SQFT3 on a given row because the samplers, draws, and timing noise differ. [Table caption](../../data/table.py#L42) · [8192-bit input 7 at k=128](../../results/random_8192_k128.txt#L8) · [At k=256](../../results/random_8192_k256.txt#L8)

## 6. What a referee would ask for

| Question | Evidence that would answer it |
|---|---|
| How much of A4’s lead over MR depends on extrapolation or the common kernel? | Time single full 64- and 128-base decisions with setup charged once. Report eight-round and setup-only controls. Keep an equal-arithmetic comparison, and add a tuned library modular-power baseline with the same random bases and strong-test logic. For SQFT3, a matched-sampler control would isolate the difference between its reference sampler and A4’s wrapper. |
| Does the speedup survive real randomness and deployment overhead? | Repeat on the same inputs with method- and repetition-specific streams across several seeds and with the production random source for all three methods. Publish warm calls, first call including table construction, and one-shot CLI results separately for the intended workload. |
| Are the machine, order and repetition effects large? | The documented host is an Apple M5 Max. The driver always runs A4, MR, SQFT3 in that order and keeps one median per method. Rotate or randomize method order and shuffle inputs, repeat across sessions, retain per-repetition elapsed times and CPU/core metadata, and publish compiler flags, GMP version, binary revision and machine state. Bootstrap paired inputs within each size for intervals on means and ratios of totals. Report within-input variation separately and replicate on a second architecture. [Host description](../../README.md#L28) |
| Would a different prime panel or workload change the conclusion? | Freeze the planner constants before drawing independent holdout seeds. Publish the seeds, generator version and input hashes. Certify panel primes and check the rejected stream independently. Include a larger 8192-bit panel, anchor-poor primes, and structured primes. For prime-generation claims, measure the candidate stream including composites, sieving and early exits. The two targets reuse the same inputs. With 24 independent primes, even zero observed handoffs at one target leaves a one-sided 95% binomial upper bound of about 11.7% on that handoff rate. |
| Does the result apply to common primality-testing practice? | The comparison matches a specified worst-case error target for each composite. A practical library test, a small fixed-base screen, or an MR round count justified under a random-candidate model answers a different question. Give the guarantee, workload, arithmetic backend and complete decision time for each such comparator before making a practical speed claim. |
| Could the pipeline conceal a disagreement? | In `run_bench` the fallback flag forces the printed A4 label to `probable-prime` even if the fallback rejects. Only the last repetition supplies status and plan fields. `summarize.py` requires the last token to match, whereas `table.py` accepts the token anywhere, even before a disagreement suffix. Both include exactly the same rows here. Emit the actual verdict of each method for every repetition, a separate fallback flag, the input ID and unrounded times. Fail on unexpected verdicts, subprocess errors, missing rows or misalignment, and report exclusions explicitly. The generator uses the ordinary CLI, whose printed verdict comes from the actual decision, but its unchecked subprocess and `zip` can silently drop candidates after a short output. [Benchmark label](../../a4.c#L1731) · [Generator join](../../data/gen_primes.py#L20) |

The optional T2/order-torus comparison has a different protocol. `compare_t2.py` takes A4 and MR1 from the saved $k=128$ panel, pairs by position using `zip`, launches each other binary three times per input, and uses the median of its internally reported nanoseconds converted to milliseconds. The timers begin after input parsing, so process launch time is excluded, though each call starts in a fresh process. It uses midpoint medians across inputs, trusts the final output token and lacks explicit length and verdict checks. The ten result files contain no T2 or order-torus observations from which to verify those ratios. A matched persistent harness with identical RNG and timer policies, recorded per-input measurements and verified verdicts would make that comparison auditable. [Comparison script](../../data/compare_t2.py) · [T2 timer](../../../odd-order/guarded/target/t2.cpp#L285) · [Order-torus timer](../../../odd-order/order_test.cpp#L527)

## Five slowest inputs from each file

Rows are sorted by decreasing A4 milliseconds within each `random_<bits>_k<k>.txt` file. The ranks by milliseconds and by A4/MR1 are both given. Both rankings select the same five inputs in every file, sometimes in a different order. Each input link points to its one-based line in the corresponding data file. The header puts the matching result row one line later.

`ring, scalar` are randomized round counts, `ns, nt` count scalar and torus anchors in use, and `dm, dp` are the recorded side orders from $n-1,n+1$. On a handoff, `ring` holds the SQFT3 round count. The zero anchor counts, zero scalar rounds and exponent 142 or 271 identify these handoffs together with the round count. The side orders on these rows describe the preceding A4 planning work. The result files do not store the fixed-chain label or individual prime-power anchor lists. [Result fields](../../a4.c#L1606) · [Fallback fields](../../a4.c#L1635)

| Bits | k | Input line | ms rank | MR-unit rank | A4 ms | A4 / MR1 | Path | ring, scalar | ns, nt | dm, dp | Exponent |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 512 | 128 | [97](../../data/random_512.txt#L97) | 1 | 2 | 0.8770 | 26.88 | SQFT3 fallback | 8, 0 | 0, 0 | 2, 4 | 142 |
| 512 | 128 | [89](../../data/random_512.txt#L89) | 2 | 1 | 0.8650 | 27.24 | SQFT3 fallback | 8, 0 | 0, 0 | 2, 4 | 142 |
| 512 | 128 | [44](../../data/random_512.txt#L44) | 3 | 5 | 0.8510 | 26.49 | SQFT3 fallback | 8, 0 | 0, 0 | 2, 4 | 142 |
| 512 | 128 | [22](../../data/random_512.txt#L22) | 4 | 4 | 0.8490 | 26.53 | SQFT3 fallback | 8, 0 | 0, 0 | 2, 4 | 142 |
| 512 | 128 | [33](../../data/random_512.txt#L33) | 5 | 3 | 0.8280 | 26.60 | SQFT3 fallback | 8, 0 | 0, 0 | 2, 4 | 142 |
| 1024 | 128 | [9](../../data/random_1024.txt#L9) | 1 | 1 | 4.1910 | 25.38 | SQFT3 fallback | 8, 0 | 0, 0 | 2, 4 | 142 |
| 1024 | 128 | [92](../../data/random_1024.txt#L92) | 2 | 2 | 4.0470 | 25.02 | SQFT3 fallback | 8, 0 | 0, 0 | 2, 4 | 142 |
| 1024 | 128 | [65](../../data/random_1024.txt#L65) | 3 | 3 | 3.2060 | 19.87 | A4 | 1, 16 | 1, 0 | 4, 1 | 136 |
| 1024 | 128 | [69](../../data/random_1024.txt#L69) | 4 | 4 | 2.6520 | 16.29 | A4 | 1, 11 | 2, 1 | 6, 4 | 128 |
| 1024 | 128 | [43](../../data/random_1024.txt#L43) | 5 | 5 | 2.6500 | 16.21 | A4 | 1, 11 | 2, 1 | 6, 4 | 128 |
| 2048 | 128 | [54](../../data/random_2048.txt#L54) | 1 | 1 | 27.3230 | 23.44 | SQFT3 fallback | 8, 0 | 0, 0 | 2, 4 | 142 |
| 2048 | 128 | [67](../../data/random_2048.txt#L67) | 2 | 2 | 27.2940 | 23.29 | SQFT3 fallback | 8, 0 | 0, 0 | 2, 4 | 142 |
| 2048 | 128 | [23](../../data/random_2048.txt#L23) | 3 | 3 | 26.9240 | 23.12 | SQFT3 fallback | 8, 0 | 0, 0 | 2, 4 | 142 |
| 2048 | 128 | [77](../../data/random_2048.txt#L77) | 4 | 4 | 26.8720 | 23.10 | SQFT3 fallback | 8, 0 | 0, 0 | 2, 4 | 142 |
| 2048 | 128 | [99](../../data/random_2048.txt#L99) | 5 | 5 | 16.6680 | 14.25 | A4 | 2, 6 | 2, 2 | 6, 104 | 128 |
| 4096 | 128 | [78](../../data/random_4096.txt#L78) | 1 | 1 | 195.7280 | 21.77 | SQFT3 fallback | 8, 0 | 0, 0 | 2, 4 | 142 |
| 4096 | 128 | [79](../../data/random_4096.txt#L79) | 2 | 2 | 112.6880 | 12.59 | A4 | 1, 8 | 2, 1 | 14, 4 | 141 |
| 4096 | 128 | [42](../../data/random_4096.txt#L42) | 3 | 3 | 103.2090 | 11.49 | A4 | 1, 7 | 2, 1 | 18, 4 | 137 |
| 4096 | 128 | [14](../../data/random_4096.txt#L14) | 4 | 4 | 101.5020 | 11.30 | A4 | 1, 8 | 2, 0 | 14, 1 | 137 |
| 4096 | 128 | [15](../../data/random_4096.txt#L15) | 5 | 5 | 93.6210 | 10.42 | A4 | 1, 6 | 2, 1 | 22, 4 | 128 |
| 8192 | 128 | [7](../../data/random_8192.txt#L7) | 1 | 1 | 1111.4720 | 15.72 | A4 | 1, 11 | 2, 1 | 6, 4 | 128 |
| 8192 | 128 | [22](../../data/random_8192.txt#L22) | 2 | 2 | 662.7470 | 9.44 | A4 | 1, 6 | 2, 0 | 36, 1 | 144 |
| 8192 | 128 | [11](../../data/random_8192.txt#L11) | 3 | 3 | 490.6560 | 6.70 | A4 | 2, 0 | 1, 2 | 4, 34801 | 136 |
| 8192 | 128 | [3](../../data/random_8192.txt#L3) | 4 | 4 | 446.8400 | 6.31 | A4 | 1, 3 | 3, 0 | 1524, 1 | 169 |
| 8192 | 128 | [10](../../data/random_8192.txt#L10) | 5 | 5 | 385.8490 | 5.49 | A4 | 1, 1 | 2, 3 | 272, 10865577 | 158 |
| 512 | 256 | [89](../../data/random_512.txt#L89) | 1 | 1 | 1.5200 | 47.50 | SQFT3 fallback | 15, 0 | 0, 0 | 2, 4 | 271 |
| 512 | 256 | [97](../../data/random_512.txt#L97) | 2 | 2 | 1.5100 | 47.37 | SQFT3 fallback | 15, 0 | 0, 0 | 2, 4 | 271 |
| 512 | 256 | [22](../../data/random_512.txt#L22) | 3 | 4 | 1.5000 | 46.51 | SQFT3 fallback | 15, 0 | 0, 0 | 2, 4 | 271 |
| 512 | 256 | [44](../../data/random_512.txt#L44) | 4 | 5 | 1.4860 | 45.72 | SQFT3 fallback | 15, 0 | 0, 0 | 2, 4 | 271 |
| 512 | 256 | [33](../../data/random_512.txt#L33) | 5 | 3 | 1.4830 | 47.08 | SQFT3 fallback | 15, 0 | 0, 0 | 2, 4 | 271 |
| 1024 | 256 | [9](../../data/random_1024.txt#L9) | 1 | 1 | 7.3450 | 44.82 | SQFT3 fallback | 15, 0 | 0, 0 | 2, 4 | 271 |
| 1024 | 256 | [92](../../data/random_1024.txt#L92) | 2 | 2 | 7.1480 | 44.02 | SQFT3 fallback | 15, 0 | 0, 0 | 2, 4 | 271 |
| 1024 | 256 | [65](../../data/random_1024.txt#L65) | 3 | 3 | 5.8370 | 35.92 | A4 | 1, 32 | 1, 0 | 4, 1 | 264 |
| 1024 | 256 | [43](../../data/random_1024.txt#L43) | 4 | 4 | 4.8160 | 29.52 | A4 | 1, 24 | 2, 1 | 6, 4 | 262 |
| 1024 | 256 | [69](../../data/random_1024.txt#L69) | 5 | 5 | 4.7900 | 29.34 | A4 | 1, 24 | 2, 1 | 6, 4 | 262 |
| 2048 | 256 | [23](../../data/random_2048.txt#L23) | 1 | 2 | 47.8760 | 41.16 | SQFT3 fallback | 15, 0 | 0, 0 | 2, 4 | 271 |
| 2048 | 256 | [67](../../data/random_2048.txt#L67) | 2 | 1 | 47.8250 | 41.52 | SQFT3 fallback | 15, 0 | 0, 0 | 2, 4 | 271 |
| 2048 | 256 | [54](../../data/random_2048.txt#L54) | 3 | 3 | 47.6490 | 41.14 | SQFT3 fallback | 15, 0 | 0, 0 | 2, 4 | 271 |
| 2048 | 256 | [77](../../data/random_2048.txt#L77) | 4 | 4 | 47.4100 | 41.01 | SQFT3 fallback | 15, 0 | 0, 0 | 2, 4 | 271 |
| 2048 | 256 | [70](../../data/random_2048.txt#L70) | 5 | 5 | 27.9700 | 24.01 | A4 | 1, 19 | 1, 2 | 8, 21 | 257 |
| 4096 | 256 | [78](../../data/random_4096.txt#L78) | 1 | 1 | 344.0720 | 38.24 | SQFT3 fallback | 15, 0 | 0, 0 | 2, 4 | 271 |
| 4096 | 256 | [79](../../data/random_4096.txt#L79) | 2 | 2 | 184.9660 | 20.45 | A4 | 1, 16 | 2, 1 | 14, 4 | 262 |
| 4096 | 256 | [42](../../data/random_4096.txt#L42) | 3 | 3 | 176.4090 | 19.55 | A4 | 1, 15 | 2, 1 | 18, 4 | 270 |
| 4096 | 256 | [14](../../data/random_4096.txt#L14) | 4 | 4 | 173.7200 | 19.34 | A4 | 1, 16 | 2, 0 | 14, 1 | 258 |
| 4096 | 256 | [15](../../data/random_4096.txt#L15) | 5 | 5 | 165.7050 | 18.45 | A4 | 1, 14 | 2, 1 | 22, 4 | 271 |
| 8192 | 256 | [7](../../data/random_8192.txt#L7) | 1 | 1 | 2032.8920 | 29.08 | A4 | 1, 24 | 2, 1 | 6, 4 | 262 |
| 8192 | 256 | [22](../../data/random_8192.txt#L22) | 2 | 2 | 1085.8160 | 15.60 | A4 | 1, 12 | 2, 0 | 36, 1 | 268 |
| 8192 | 256 | [3](../../data/random_8192.txt#L3) | 3 | 3 | 662.2990 | 9.46 | A4 | 1, 6 | 3, 0 | 1524, 1 | 296 |
| 8192 | 256 | [11](../../data/random_8192.txt#L11) | 4 | 4 | 645.7670 | 9.17 | A4 | 3, 0 | 1, 3 | 4, 15277639 | 310 |
| 8192 | 256 | [10](../../data/random_8192.txt#L10) | 5 | 5 | 556.8750 | 7.88 | A4 | 2, 1 | 2, 3 | 272, 10865577 | 284 |
