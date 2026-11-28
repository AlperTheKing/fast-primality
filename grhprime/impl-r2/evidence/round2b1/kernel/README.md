# Kernel evidence

The crate in `vendor/neon-kernel-r2` contains the upstream API, Rust sources, build script, tests, examples and Cargo metadata. Each of the 14 file hashes is paired with the original in [vendor-sha256.csv](vendor-sha256.csv). The application checks the linked GMP version and limb width once, before constructing either kernel. Both kernels accept little-endian, padded canonical full-width bases.

The reference ladder uses a Montgomery product for a full-width multiplier. Its short-base loop retains the single-word multiplication and quotient estimate. At 43, 46 and 48 limbs the previous independent 32-depth ablation measured minimum CPU times for `redc_n` that were 12.5%, 8.3% and 9.1% higher than for `redc_1`. The ratios were 1.005 at 56 limbs and 0.945 at 60. The implementation switches at 57, the first width beyond the measured near-tie at 56. The intermediate widths 57–59 were unmeasured in that comparison. [Prior measurements](crossover-prior.log) · [Exact prior test source](prior/threshold/review_threshold.rs)

## Reproduction

Run from the crate root. Set `PROJECT_JOBS` to the known project jobs running alongside each command. The upstream volume and sharing tests use four compute workers. Run those with four lanes available. Each integrated census batch uses a single lane.

The integration and review builds use optimization level 3, thin LTO and one codegen unit. The checked build also enables integer overflow checks. Six release batches from the earlier integration build are preserved separately. That build had optimization level 3, one codegen unit and the default Cargo LTO setting. The six batches contribute zero cases to the corrected-profile totals. The earlier single vendored edge test used the upstream release profile because Cargo built it with the vendored manifest as the root. [Earlier integration records](prior-profile/) · [Corrected integration records](summary.json)

```sh
python3 -B evidence/round2b1/kernel/verify_vendor.py
sh evidence/round2b1/kernel/vendor-test.sh release
sh evidence/round2b1/kernel/vendor-test.sh checked
python3 -B evidence/round2b1/kernel/census.py release
python3 -B evidence/round2b1/kernel/census.py checked
python3 -B evidence/round2b1/kernel/review.py release
python3 -B evidence/round2b1/kernel/review.py checked
python3 -B evidence/round2b1/kernel/review.py release --extended --only small-volume medium-volume large-volume small-volume-fuzz
python3 -B evidence/round2b1/kernel/review.py release --extended --only guard-malloc-small guard-malloc-medium guard-malloc-large
python3 -B evidence/round2b1/kernel/review.py checked --extended --only guard-malloc-small guard-malloc-medium guard-malloc-large
python3 -B evidence/round2b1/kernel/review.py release --concurrent-only
python3 -B evidence/round2b1/kernel/review.py checked --concurrent-only
python3 -B evidence/round2b1/kernel/public-corpus/run.py --seed 9001
python3 -B evidence/round2b1/kernel/review.py release --extended --only generated-primes-small generated-primes-medium
python3 -B evidence/round2b1/kernel/private-review.py release --original-volumes
python3 -B evidence/round2b1/kernel/private-review.py checked --original-volumes
python3 -B evidence/round2b1/kernel/summary.py > evidence/round2b1/kernel/summary.json
```

The two integrated profiles replay the same 20 deterministic batches. In every batch all 511 supported widths from 2 to 512 limbs occur. Each random modulus supplies a random word base, a random canonical wide base and a positive exponent. Both implementations must produce the exact padded reference residue for both bases. The input distribution emphasizes small widths. The edge suite exercises the eight upstream modulus shapes at 41 widths and separately checks full-length exponents at 256 and 512 limbs. The independent black-box drivers cover small-width generation, large differential inputs, metamorphic checks, modulus and window boundaries and certified prime identities. The private review attaches the original observer functions to a build-directory copy of the vendored arithmetic. Its Python constructor check expects the round-2 full inverse from 57 limbs. Other checks cover the fixed-size square and reduction routines, medium-width ladders, GMP calling contracts and guard-page buffer boundaries. Its compile units link separately from the application. Local black-box measurements go through the application’s public constructor. [Integrated test](integrated-kernel-test.rs) · [Independent harness hashes and adaptations](review/source-sha256.csv)

Each integration or independent test records its invocation, profile, source fingerprint, load averages and concurrent jobs. The integrated and public test records also include the executable hash. Private tests identify the loaded code through the observer source hashes, build command and result log. The integrated random tests resume at 50,000-case checkpoints. Creating `PAUSE` in this directory stops the drivers before the next test. [Completed tests and counts](summary.json)

The public replay uses the three review drivers frozen for this round. Both profile builds exercise generated word powers, boundary and long exponents, zero residues, certified-prime identities, guarded allocations, exponent windows, metamorphic identities and shared contexts. The release build also ran the four additional high-volume jobs named above. Further public volume jobs and their seeds are listed in the runner's `--extended` branch. The adjacent review team continued running additional seeds independently. [Public replay](review.py) · [Sibling job observations](sibling-activity/README.md)

The full seed-9001 certified-prime pass uses the original 2,000 bases per prime through 4,096 bits, 200 at 8,192 bits and 20 at 16,384 bits. Each base checks two equalities and independently verifies its Jacobi sign against GMP. The full run uses the release executable and checkpoints each prime. The two shorter profile replays use initial subsequences of that same seed, so their counts must be reported separately. The sibling's second pass uses seed 9002 with nine times the base count. Its reproducible command is `python3 -B evidence/round2b1/kernel/public-corpus/run.py --seed 9002`. The summary records the actual coverage per seed. [Per-prime runner and records](public-corpus/) · [Counts](summary.json)

The private replay injects the observers into a build-directory copy. The medium observer explicitly imports the GMP square and its length type, as the updated kernel and observer bindings export overlapping names. The two guard-page executables finish by deliberately reading beyond their test buffer. The runner requires exit 2 from the final named self-test, successful start-guard and end-guard passes and, for the second executable, zero value and sizing failures. The manifests retain the actual return codes. [Private replay](private-review.py) · [First guard log](private-release-guard_pages.log) · [Second guard log](private-release-guard_pages2.log)

On each profile, the independent edge grid completed 1,891,584 cases and the exponent-window grid completed 2,211,840. The three guarded-allocation runs checked 50,000, 10,000 and 1,000 differential powers. The allocator reported 16-byte placement and a denied attempt to toggle the host's address-reuse setting. Each private bulk replay covered 42 million calls to each of the two one-limb multiplier cases, 42 million calls to the REDC-2 routine, 13 million calls to the REDC-4 routine, 42 million fixed-size squares and 500,000 powers. All compared values matched. [Case counts by suite](summary.json) · [Guarded allocation run](review-checked-guard-malloc-small.log)

The supplemental generated-prime release runs cover normalized, scaled and shifted moduli. They checked both prime identities for 148,085 bases on 20,000 generated primes from 2–16 limbs and for 4,435 bases on 300 generated primes from 17–64 limbs. Both runs finished with zero failures. [Small generated primes](review-release-generated-primes-small.log) · [Medium generated primes](review-release-generated-primes-medium.log)
