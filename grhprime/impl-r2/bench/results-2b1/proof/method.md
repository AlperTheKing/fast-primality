# Deterministic prime-base proof

The exact dispatch handles all nonpositive and one-limb inputs and the boundary 2⁶⁴. The later proof rejects perfect powers by the exact GMP predicate. Every remaining composite therefore has at least two **distinct** prime factors. Only with those distinct factors does the subgroup construction below give independently prescribed residues.

Write N−1 = 2ˢd with d odd, and t = min over primes p dividing N of v₂(p−1). In the group of units modulo N, take H to be the inverse image of {1,−1} under the power map with exponent 2^(t−1) times d. This is a subgroup. If a strong base passes through aᵈ = 1, its image lies in H's defining subgroup. In the other passing case a^(2ʲd) = −1 modulo N. The order of aᵈ modulo each prime factor is then exactly 2^(j+1), giving j ≤ t−1. Its image under the defining power is again either 1 or −1 modulo N. Hence all strong liars lie in H.

Pick a prime p attaining t and a residue of order 2ᵗ modulo p. Lift that residue to a unit on the p-power part of N and prescribe 1 on every other prime-power component. The Chinese remainder theorem gives a unit whose defining power is −1 modulo p and +1 modulo a second odd prime divisor. Its two reductions exclude both global signs, proving H proper.

The implementation checks N ≥ 3000. A 128-bit real ball encloses ln N and its square. Rounding the upper endpoint upward to a machine integer gives an inclusive cutoff sufficient for both scans, regardless of proximity to an integer. The even screen and a segmented odd-prime sieve followed by exact remainders establish that N has no prime factor below (ln N)². Theorem 1.1(2) under GRH then supplies a prime outside H at most (ln N)². The second sieve sends every prime through the cutoff to the selected one-limb power kernel and checks the strong condition. At least one such base rejects a surviving composite. Every tested base on a surviving prime is a unit and passes. [Theorem 1.1(2), version 3, page 2](https://arxiv.org/pdf/1309.3595v3#page=2)

The driver takes one case per invocation and records the exact command, hashes, start and end loads, other concurrent project jobs and the returned verdict. Each deterministic run independently sieves the cutoff to verify its reported round count. Its CPU value sums the caller and worker CPU intervals. The native single-worker baseline measures the process clock across the call to `fmpz_is_prime`. Each input file is parsed before timing.

## Measured proofs

Each row in the timing table is one completed decision on the certified `s7-minus-0` prime at that size. All three prime-base scans use the release build with optimization level 3, thin LTO and one codegen unit. The two native measurements use the original C comparator compiled with `cc -O3` and linked directly to the installed libraries. Each manifest records the input hash, binary hash, command, known project jobs and host load. [Proof timings](tables.md) · [Invocation sequence](run-resumed.sh) · [Native driver](run-native.py) · [Table generator](tables.py)

[1024 single worker](1024-miller-k1.json) · [1024 four workers](1024-miller-k4.json) · [1024 native](1024-flint-k1.json) · [2048 four workers](2048-miller-k4.json) · [2048 native](2048-flint-k1.json)
