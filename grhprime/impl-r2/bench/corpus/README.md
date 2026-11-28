# Timing inputs

Each input is a lowercase hexadecimal integer with a `0x` prefix and one final newline. Paths in `manifest.csv` are relative to this directory. The SHA-256 columns digest the exact bytes of the input and its top-level certificate. The seed identifies the prime search. A product records the seeds of both factor searches.

| Bits | Primes in each of the three classes | Positive / negative symbol in each class | Composites |
|---:|---:|---:|---:|
| 512, 768, 1536, 3072 | 2 | 1 / 1 | 2 per size |
| 1024, 2048, 4096 | 6 | 3 / 3 | 2 per size |
| 8192 | 4 | 2 / 2 | 2 |
| 16384 | 2 | 1 / 1 | 2 |

The complete manifest holds 96 primes and 18 balanced semiprimes. Seventeen primes come from the copied round-1 timing fixtures, 49 more from the local chain archive, and 30 from new progression searches.

The class labels `phi8`, `phi4`, and `s7` mean 1 modulo 8, 5 modulo 8, and 3 modulo 4. For each odd input coprime to 5, quadratic reciprocity gives (5/N) = +1 at N ≡ ±1 modulo 5 and −1 at N ≡ ±2 modulo 5. The verifier recomputes both classifications from the input.

## Independent verification

From the crate root run

```sh
python3 -B bench/corpus/verify.py
python3 -B bench/corpus/verify.py --bits 1024,2048
```

The program checks the requested strata counts and uniqueness, hashes, exact bit lengths, seed fields and all arithmetic certificates. It prints a JSON mapping from verified input path to hash. It only uses Python's standard library, a C compiler, pkg-config and GMP. The generation program and source archives are unnecessary for verification.

**Large-factor primality criterion.** Let N > 2 be odd. If a proved prime q and an integer e ≥ 1 satisfy F = q^e dividing N−1 and F² > N, it suffices to supply a witness 1 < a < N such that

```text
a^(N−1) ≡ 1 (mod N)
gcd(a^((N−1)/q) − 1, N) = 1.
```

Indeed, for each prime divisor r of N, the order of a modulo r divides N−1 and does not divide (N−1)/q. Its q-adic valuation therefore equals that of N−1. Consequently F divides r−1 and r > √N. A composite N would have a prime divisor at most √N. The arithmetic checker verifies both power conditions using one intermediate modular power followed by its q-th power.

A `chain` starts with a leaf in [2, 2³²), proved by trial division through its integer square root. Each subsequent prime proves the next link with e = 1. The verifier matches the child to the preceding certified value at every step and checks the top-level witness separately. A `root_power` uses q = 2^m−1. The recurrence primality criterion for this form states that for an odd prime m, q is prime exactly when the sequence starting at 4 and iterating s ← s²−2 modulo q has residue zero after m−2 iterations. The verifier proves m prime by trial division, checks this residue, and applies the large-factor criterion with the recorded exponent e and cofactor k.

**Composite first-round behavior.** The two factors p and q have independent primality proofs, are distinct, have exactly half the product's bit length, and exceed 2⁶⁴. Every product N is 3 modulo 4 and gcd(p−1,q−1) = 2. The verifier checks these facts and all four pre-screen predicates, including the congruence guard on 16N+9. It explicitly checks that 2^((N−1)/2) differs from ±1 modulo N. The large factors also exceed every trial divisor in the library routines at these sizes. The deterministic library baselines reach and fail their base-2 strong test.

For every base a in [2,N−2], the first strong round fails. A pass would require a^((N−1)/2) ≡ ±1 modulo N because N ≡ 3 modulo 4. Such a base would be invertible and satisfy a^(N−1) ≡ 1. Its order modulo p would divide gcd(p−1,N−1) = gcd(p−1,q−1) = 2. The same holds modulo q. Thus a² ≡ 1 modulo N, and its odd power a^((N−1)/2) equals a modulo N. This forces a = 1 or N−1, both outside the sampled interval. Short bases are below both prime factors and cannot trigger factor disclosure before the exponentiation. With one worker, each decision therefore executes exactly one long exponentiation. A speculative parallel schedule can have several rounds in flight.

## Construction

The corpus first takes round-1 primes, then distinct certified primes from the local vector archive, then fills remaining sign/class slots by progression search. Each new search uses a domain-separated SHAKE256 seed, sets the high two bits of the initial target, and takes N = kF + 1. It aligns k modulo 40 to give the requested residues and increments it by 40. A sieve removes candidates with small factors. The recorded offset counts increments from the aligned start. This construction samples certified inputs with known large factors of N−1. The tables measure those inputs and their class/sign mix.

Each imported chain includes its generation seed, arguments for `bench/chain/generate.c`, top index (zero-based for generators with several top outputs), and proof lines in parsed form. A round-1 fixed-root proof preserves its cofactor, seed and search offset. Composite selection enforces the first-round conditions above. Round-1 products of two fixed-root primes have a large common factor in p−1 and q−1 and cannot establish the all-bases rejection property.

To reassemble from this project's local archives, run

```sh
python3 -B bench/corpus/make.py
python3 -B bench/corpus/verify.py
```

Assembly reads the copied round-1 files under `bench/fixtures` and `bench/chain`, and the existing `../bench/vectors/raw` archive. The selected proofs and all factor dependencies are stored under `certs/`. The 16384-bit positive-symbol `phi4` search started first, using seed `corpus-v2/16384/5mod8/plus/0`, m = 9689, e = 1, and N ≡ 21 modulo 40. Its first successful offset was 2045. The launch used the existing `bench/certify.c` search with both progression strides changed from 8 to 40. The retained `search.c` visits the same sequence and uses the same witness. Only its sieve cutoff differs, which can affect the number of rejected candidates tested but cannot eliminate a prime of this size.

A previously generated progression certificate supplies its cached search offset on reassembly. Removing that certificate in a scratch copy before assembly replays its search. The generator runs one candidate search at a time.

After an interruption, running `make.py --cached-only` publishes the available archive and cached inputs without starting any missing search. The generator atomically replaces input files, certificates and the manifest. It locks and merges manifest rows for each completed prime or composite pair. Resume with `make.py --bits 16384`, for example. The default verifier requires the entire requested grid. During generation, `verify.py --available-only` checks every available proof and lists missing counts on standard error.

The strict verification output is archived in `verification.json`. Reassembly with the stored certificates reproduced the 114 input digests and the manifest byte-for-byte. Its SHA-256 is `c8f81eb6d952d03ac158a295cb9510a788e198a1c8293152c2feca13d6f651ef`.
