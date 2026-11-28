# Benchmark

Run the release binary from the crate checkout with Python 3, a C compiler, and GMP visible to pkg-config. The output directory is created on each invocation.

```sh
cargo build --release --offline --locked
target/release/grhprime bench --out bench/reproduction --reps 9 --seed 20261127
```

The default grid has five bit lengths, four inputs and six policies. Each size has nine shuffled blocks, with each input and policy appearing once per block. The deterministic ordering seed controls the schedule. Witnesses use the same OS randomness as the public tester. To measure a subset, pass e.g. `--bits 1024,2048`. Repeated runs require a new output directory.

The checked integer is parsed before the call. Each complete single-thread decision includes pre-screens, modulus setup, sampling, exponentiation and final comparisons. The raw CSV uses thread CPU nanoseconds. Each recorded explicit round includes sampling time, long exponentiation time and the time to return its witness result. For a strong test the final squaring chain is inside the round. For the anchored branches the caller times the verification or comparison of each root it checks. Both the per-round total and the complete decision include that CPU time. The GMP and FLINT calls expose only the complete decision. A rejected candidate base is part of sampling cost. The complete minimum and median come from independent full decisions. Summing the minima of individual stages would mix observations.

The manifest records the order and input-generation seeds, SHA-256 hashes of the integer and certificate files, binary and source hashes, compiler and library metadata, and 1-, 5- and 15-minute load averages at the beginning and end. This campaign uses one thread. The Markdown table and summary CSV annotate each policy's applicable guarantee.

## Certificates

The fixture files are hexadecimal integers with a final newline. To verify every frozen integer before using it, run

```sh
python3 -B bench/fixtures.py
```

The verifier compiles a small helper against GMP. The Rust benchmark performs this same check automatically before collecting timings. For regeneration in an empty directory, run

```sh
mkdir -p bench/rebuilt
python3 -B bench/fixtures.py --generate --fixtures bench/rebuilt
```

For the certificates using the fixed root exponents, let `q = 2^m − 1`, `F = q^power`, and `N = kF + 1`. The root exponent m is tested by trial division. Primality of q is certified by the standard recurrence starting with 4, iterating `s ← s² − 2 (mod q)` exactly m−2 times and checking a zero residue. The verifier checks `F² > N`, `2^(N−1) = 1 (mod N)`, and `gcd(2^((N−1)/q) − 1, N) = 1`. For every prime divisor r of N the order of 2 modulo r then contains the full q-part of N−1. In particular F divides r−1 and r exceeds √N. This certifies N. Each semiprime's two distinct factors have their own prime certificates and exactly half its bit length.

A seeded SHAKE256 output determines a dense multiplier starting point for every prime except the 16384-bit Phi4 input. The arithmetic progression increments the multiplier by eight. The certificate records the offset of the first verified prime found after sieving. The three prime fixtures have residues 1, 5 and 3 modulo 8. In each size the semiprime is the product of the 1 and 5 modulo 8 half-size primes. The two highest bits of each intended half-size factor are set to give the products the requested exact bit lengths. The corpus contains one integer per class and size. Its distribution differs from sampling all odd integers.

When the five sizes were measured in separate runs, their two manifests retain the periods of observation, hashes, and independent schedule starts. To regenerate the combined table and index in a new directory, run

```sh
python3 -B bench/index.py bench/reproduction-index bench/results-final-1024-8192 bench/results-final-16384
```

The 16384-bit Phi4 input uses the shared vector `prime_16384_m5_0` with generation seed 2772659042. Its frozen raw certificate SHA-256 is `7d6f3bda8387de8f1032a4e1905102ae7414da4afa7c3f410c7b4d0d7c868676`. The source search in the local dense progression had not finished when this certificate became available. The raw file contains the generator arguments, nine linked factor steps, a trial-size leaf and the top-level witness. Starting with exact trial division of the leaf, the verifier checks at each parent n that its certified child q divides n−1, q² > n, a^(n−1) = 1 modulo n and gcd(a^((n−1)/q)−1,n) = 1. It checks the top size and residue as well.

The standard regeneration command above imports that raw proof into the rebuilt directory. To rerun its seeded prime search and compare all ten proof steps and the leaf byte for byte, use

```sh
python3 -B bench/chain/replay.py
```
