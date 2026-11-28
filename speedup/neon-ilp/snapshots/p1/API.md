# `neon_kernel` Public Arithmetic Interface (`API.md`)

This document specifies the public Rust interface exposed by `neon_kernel` (`src/lib.rs`, `src/mont.rs`, `src/quad.rs`, `src/wide.rs`) for:

1. One-limb-base modular exponentiation (`Modulus::pow_limb`, unchanged from round 1).
2. Full-width-base modular exponentiation (`Modulus::pow_wide`) on the same kernels.
3. Zero-allocation Montgomery arithmetic in `Z/N` and a lazy double-length reduction layer for extension-ring primality tests (such as `SQFT3` and `RQFT`).
4. Ready-made quadratic-extension helpers `sqr_quadratic_small_c` and `mul_quadratic_small_c` in `Z_N[x] / (x^2 - c)`.

---

## 1. Core Types and Thread Safety

### `Modulus`

```rust
pub struct Modulus { /* opaque, immutable after construction */ }
```

- `Modulus: Send + Sync` (statically verified). One `Modulus` may be shared across threads concurrently; each thread supplies its own `MontScratch`.
- Construction and round-1 methods (unchanged in signature and behavior):
  - `pub fn Modulus::new(n: &[u64]) -> Modulus`
    - Preconditions: `n.len() >= 2`, `n[0] & 1 == 1` (odd), `n[n.len() - 1] != 0` (exact limb length, no leading zero limbs). Panics if violated.
    - Works for **any** odd modulus `N >= 2^64 + 1` regardless of top-limb normalization (including `n[k-1] == 1`, the `shift1` band `B^k/3 <= N < B^k/2`, and `all-ones` `2^(64k) - 1`).
  - `pub fn limbs(&self) -> usize` — returns `k = n.len()`.
  - `pub fn pow_limb(&self, b: u64, e: &[u64], out: &mut [u64])` — computes canonical `b^e mod N` in `[0, N)`.
- New metadata / inspection helpers:
  - `pub fn double_limbs(&self) -> usize` — returns `2 * k + 1`, the exact slice length for double-length unreduced accumulators.
  - `pub fn modulus_limbs(&self) -> &[u64]` — read-only slice of the original modulus `N` (length `k`, little-endian).
  - `pub fn mont_one(&self) -> &[u64]` — read-only canonical Montgomery representation of `1`, i.e., `B^k mod N` (length `k`, `< N`).
  - `pub fn new_scratch(&self) -> MontScratch` — allocates a 128-byte-aligned reusable scratch buffer sized for `self.limbs()`.

### `MontScratch`

```rust
pub struct MontScratch { /* opaque, 128-byte-aligned reusable scratch */ }
```

- `pub fn MontScratch::new(k: usize) -> MontScratch` (`k >= 2`).
- `pub fn limbs(&self) -> usize` — maximum modulus limb count supported by this buffer.
- Allocate once per thread (or per modulus) outside any hot loop. **No Montgomery, lazy-reduction, or quadratic-ring operation allocates memory.**
- A `MontScratch` with `scratch.limbs() >= modulus.limbs()` may be reused across multiple `Modulus` instances of size `<= scratch.limbs()`, in any order of sizes.
- Slice lengths and `scratch.limbs() >= modulus.limbs()` are preconditions. The single-stream Montgomery, lazy-reduction and quadratic-ring functions of sections 2 and 3 check them with `debug_assert!` only: in a release build a wrong length or a scratch that is too small is not detected and leads to out-of-bounds access. `pow_limb`, `pow_wide` and the multi-stream functions (`pow_limb_multi`, `pow_wide_multi`, `mont_sqr_multi`, `mont_mul_multi`) check them in every build.

---

## 2. Representation Invariants

Let `k = self.limbs()` (`k >= 2`), `B = 2^64`, and `R = B^k`. All multi-limb values use little-endian `u64` limb order (`limbs[0]` is the least significant 64-bit word).

### 2.1 Single-Length Montgomery Residues (`&[u64]` / `&mut [u64]` of length `k`)

- **Canonical Invariant:** Every Montgomery residue `x` accepted by or returned from the public Montgomery and quadratic-ring APIs has exact length `k` and satisfies:
  ```text
  0 <= x < N
  ```
  encoding the residue class `(x * B^(-k)) mod N` in `Z/N`.
- Because every residue is strictly canonical `< N`:
  - `mont_eq(a, b)` is exact residue equality in `Z/N` in `O(k)` time with no reduction.
  - `mont_is_zero(a)` and `mont_is_one(a)` are exact `O(k)` checks with no reduction.
  - `mont_add`, `mont_sub`, `mont_neg`, `mont_double`, `mont_halve` take at most one addition/subtraction of `N` for all odd moduli (including unnormalized `n[k-1] == 1`).
  - `mont_mul_u64` requires only one shifted-reciprocal quotient limb for all odd moduli and all `c: u64`.
  - Every unreduced product `a * b` or square `a^2` satisfies `0 <= a * b <= (N - 1)^2 < N^2 < 1 * N * B^k`.
- Inside `pow_wide` (and `pow_limb`), internal non-canonical `< B^k` residues are used where faster (`k < 57`), and the final output of `pow_wide` is always strictly canonical in `[0, N)`.

### 2.2 Double-Length (Unreduced / Lazy) Accumulators (`&[u64]` / `&mut [u64]` of length `2 * k + 1`)

- **Domain & Headroom Invariant:** Every double-length accumulator `D` has exact length `self.double_limbs() == 2 * k + 1` limbs (`D[0..=2*k]`) and represents an unsigned integer satisfying:
  ```text
  0 <= D < B * N * B^k     (equivalently, floor(D / B^k) < B * N)
  ```
  where `B = 2^64`. Since `N < B^k`, `B * N * B^k < B^(2k+1)`, so every valid accumulator fits strictly in `2 * k + 1` unsigned 64-bit limbs.
- **Headroom Accounting (`DOUBLE_MAX_ADDENDS: u64 = u64::MAX`):**
  - Define the *level* of an accumulator `D` as a bound `h` such that `0 <= D < h * N * B^k`.
  - `mul_unreduced(a, b)` and `sqr_unreduced(a)` (on canonical `a, b < N`) produce `D[2*k] == 0` with `0 <= D < N^2 < 1 * N * B^k` (level `1`).
  - `double_add(u, v)` / `double_add_assign`: if `u` has level `h1` and `v` has level `h2`, the sum has level `h1 + h2`; valid whenever `h1 + h2 <= 2^64` (so summing up to `2^64` unreduced canonical products — or `a^2 + c * b^2` for any `c: u64` — never exceeds `B * N * B^k`).
  - `double_sub(u, v)` / `double_sub_assign`: valid for **any** `u, v` in `[0, B * N * B^k)`. If `u >= v`, returns `u - v` (level `<= h1`); if `u < v`, adds the smallest multiple `q * N * B^k` (`1 <= q <= 2^64`) such that the result lies in `[0, N * B^k)` (level `1`). It never increases headroom above `max(h1, 1)` and preserves congruence modulo `N * B^k` (hence modulo `N` after reduction).
  - `double_mul_u64(u, c)`: valid whenever `c * u < B * N * B^k` (in particular, valid for any level-1 unreduced product/square `u < N * B^k` and any `c: u64`, giving level `c`).
  - `double_add_mul_u64(acc, v, c)`: requires `v[2*k] == 0` (e.g. a level-1 product) and `acc + c * v < B * N * B^k` (valid for `acc` level `1`, `v` level `1`, and any `c: u64`, since `(1 + c) * (N - 1)^2 <= B * (N - 1)^2 < B * N * B^k`).
  - `double_sub_mul_u64(acc, v, c)`: requires `v[2*k] == 0` and `0 <= c * v < B * N * B^k` (valid for any `acc < B * N * B^k`, any level-1 `v`, and any `c: u64`); on borrow, recovers into `[0, N * B^k)`.
  - `reduce_double(acc, out, scratch)`: accepts **any** valid `acc` in `[0, B * N * B^k)` (including the maximal value `B * N * B^k - 1`), reduces the high `k + 1` limbs modulo `N` in `O(k)`, and runs one Montgomery reduction to produce the canonical residue `(acc * B^(-k)) mod N` in `[0, N)`. **Clobbers `acc` in-place** to avoid copying; contents of `acc` after `reduce_double` are unspecified.

### 2.3 Aliasing Rules

- All out-of-place methods accept disjoint `&[u64]` inputs and `&mut [u64]` outputs (enforced by Rust's borrow checker).
- For in-place updates, use the dedicated `*_assign` / `*_in_place` methods (`mont_add_assign`, `mont_sub_assign`, `mont_neg_in_place`, `mont_double_in_place`, `mont_mul_u64_assign`, `mont_sqr_in_place`, `mont_mul_assign`, `double_add_assign`, `double_sub_assign`).

---

## 3. Complete Method Reference

### 3.1 Full-Width Modular Exponentiation

```rust
pub fn pow_wide(&self, base: &[u64], e: &[u64], out: &mut [u64])
```

- Computes canonical `out = base^e mod N` in `[0, N)`.
- Preconditions: `base.len() == self.limbs()`, `base < N` (panics otherwise), `out.len() == self.limbs()`, `e > 0` (leading zero limbs allowed; panics if `e == 0`).
- Zero allocation inside the exponentiation loop (stack-only for `k <= 16`; single 128B-aligned pre-allocated scratch before the loop for `k >= 17`).

### 3.2 Montgomery Conversion

```rust
pub fn to_mont(&self, a: &[u64], out: &mut [u64], scratch: &mut MontScratch)
pub fn to_mont_u64(&self, a: u64, out: &mut [u64], scratch: &mut MontScratch)
pub fn from_mont(&self, a: &[u64], out: &mut [u64], scratch: &mut MontScratch)
```

- `to_mont`: converts canonical `a < N` (`k` limbs) to `(a * B^k) mod N` via one `mont_mul` with precomputed `B^(2k) mod N`.
- `to_mont_u64`: converts any `a: u64` to `(a * B^k) mod N` in `O(k)` time via `mont_mul_u64(self.mont_one(), a)`.
- `from_mont`: converts canonical Montgomery residue `a < N` to canonical integer `(a * B^(-k)) mod N` in `[0, N)`.

### 3.3 Single-Length Montgomery Arithmetic

```rust
pub fn mont_mul(&self, a: &[u64], b: &[u64], out: &mut [u64], scratch: &mut MontScratch)
pub fn mont_mul_assign(&self, a: &mut [u64], b: &[u64], scratch: &mut MontScratch)
pub fn mont_sqr(&self, a: &[u64], out: &mut [u64], scratch: &mut MontScratch)
pub fn mont_sqr_in_place(&self, a: &mut [u64], scratch: &mut MontScratch)

pub fn mont_add(&self, a: &[u64], b: &[u64], out: &mut [u64])
pub fn mont_add_assign(&self, a: &mut [u64], b: &[u64])
pub fn mont_sub(&self, a: &[u64], b: &[u64], out: &mut [u64])
pub fn mont_sub_assign(&self, a: &mut [u64], b: &[u64])
pub fn mont_neg(&self, a: &[u64], out: &mut [u64])
pub fn mont_neg_in_place(&self, a: &mut [u64])

pub fn mont_double(&self, a: &[u64], out: &mut [u64])
pub fn mont_double_in_place(&self, a: &mut [u64])
pub fn mont_halve(&self, a: &[u64], out: &mut [u64])

pub fn mont_mul_u64(&self, a: &[u64], c: u64, out: &mut [u64], scratch: &mut MontScratch)
pub fn mont_mul_u64_assign(&self, a: &mut [u64], c: u64, scratch: &mut MontScratch)
```

### 3.4 Equality and Constant Checks

```rust
pub fn mont_eq(&self, a: &[u64], b: &[u64]) -> bool
pub fn mont_is_zero(&self, a: &[u64]) -> bool
pub fn mont_is_one(&self, a: &[u64]) -> bool
```

### 3.5 Lazy Double-Length Reduction Layer

```rust
pub fn mul_unreduced(&self, a: &[u64], b: &[u64], out: &mut [u64])
pub fn sqr_unreduced(&self, a: &[u64], out: &mut [u64])

pub fn double_add(&self, u: &[u64], v: &[u64], out: &mut [u64])
pub fn double_add_assign(&self, acc: &mut [u64], v: &[u64])
pub fn double_sub(&self, u: &[u64], v: &[u64], out: &mut [u64])
pub fn double_sub_assign(&self, acc: &mut [u64], v: &[u64])

pub fn double_mul_u64(&self, u: &[u64], c: u64, out: &mut [u64])
pub fn double_add_mul_u64(&self, acc: &mut [u64], v: &[u64], c: u64)
pub fn double_sub_mul_u64(&self, acc: &mut [u64], v: &[u64], c: u64)

pub fn reduce_double(&self, acc: &mut [u64], out: &mut [u64], scratch: &mut MontScratch)
```

### 3.6 Quadratic-Extension Helpers in `Z_N[x] / (x^2 - c)`

```rust
pub fn sqr_quadratic_small_c(
    &self,
    a: &[u64],
    b: &[u64],
    c_abs: u64,
    c_neg: bool,
    out_a: &mut [u64],
    out_b: &mut [u64],
    scratch: &mut MontScratch,
)

pub fn mul_quadratic_small_c(
    &self,
    a: &[u64],
    b: &[u64],
    d: &[u64],
    e: &[u64],
    c_abs: u64,
    c_neg: bool,
    out_a: &mut [u64],
    out_b: &mut [u64],
    scratch: &mut MontScratch,
)
```

- Ring convention: `x^2 = c` where `c = -(c_abs as i128)` if `c_neg` else `+(c_abs as i128)`.
  - `(a + b x)^2 = (a^2 + c * b^2) + (2 * a * b) x`
  - `(a + b x)(d + e x) = (a * d + c * b * e) + (a * e + b * d) x`
- All inputs `a, b, d, e` and outputs `out_a, out_b` are canonical Montgomery residues of length `k` (`< N`).
- Note: if `c_abs == 0`, `c_neg` is ignored (`c = 0`).
- Selected internal strategies (chosen by cycle-count measurement across 256..16384 bits):
  - `sqr_quadratic_small_c`: special fast paths for `c = 0`, `c = -1` (`(a+b)(a-b)`), and `c = +1` (`(a+b)^2 - 2ab`); for general `c`, uses pure-Rust fixed-size `2 S + 1 M_cios2 + 2 R` with lazy reduction at `2 <= k <= 16` (`k != 12`), and `2 M + 2 R` (`(a+b)(a+cb)` and `ab` with corrections) at `k == 12` and `k >= 17`.
  - `mul_quadratic_small_c`: uses pure-Rust fixed-size `4 M + 2 R` with lazy reduction at `2 <= k <= 6`, and Karatsuba `3 M + 2 R` with lazy reduction for all `k >= 7`.

---

## 4. Usage Sketch (Extension-Ring Exponentiation Loop)

```rust
use neon_kernel::Modulus;

fn pow_quad_example(m: &Modulus, a0: &[u64], b0: &[u64], c_abs: u64, c_neg: bool, exp: &[u64]) {
    let k = m.limbs();
    let mut scr = m.new_scratch();

    let mut cur_a = vec![0u64; k];
    let mut cur_b = vec![0u64; k];
    let mut nxt_a = vec![0u64; k];
    let mut nxt_b = vec![0u64; k];
    let mut base_a = vec![0u64; k];
    let mut base_b = vec![0u64; k];

    m.to_mont(a0, &mut base_a, &mut scr);
    m.to_mont(b0, &mut base_b, &mut scr);
    // Start from 1 + 0*x (cur_b is already zero), so that the loop computes (a0 + b0*x)^exp[0].
    // Starting from the base instead would compute the power 2^64 + exp[0].
    cur_a.copy_from_slice(m.mont_one());

    // Zero allocations inside the exponentiation loop:
    for bit_idx in (0..64).rev() {
        m.sqr_quadratic_small_c(&cur_a, &cur_b, c_abs, c_neg, &mut nxt_a, &mut nxt_b, &mut scr);
        std::mem::swap(&mut cur_a, &mut nxt_a);
        std::mem::swap(&mut cur_b, &mut nxt_b);
        if ((exp[0] >> bit_idx) & 1) != 0 {
            m.mul_quadratic_small_c(
                &cur_a, &cur_b, &base_a, &base_b, c_abs, c_neg,
                &mut nxt_a, &mut nxt_b, &mut scr,
            );
            std::mem::swap(&mut cur_a, &mut nxt_a);
            std::mem::swap(&mut cur_b, &mut nxt_b);
        }
    }

    // Check if cur == 1 + 0*x in Z_N[x]/(x^2 - c):
    let _is_one = m.mont_is_one(&cur_a) && m.mont_is_zero(&cur_b);
}
```

For general `Z_N[x] / (x^2 - b*x - c)` without completing the square, the lazy-reduction layer (`mul_unreduced`, `sqr_unreduced`, `double_add_mul_u64`, `double_sub_mul_u64`, `double_add_assign`, `double_sub_assign`, `reduce_double`) allows accumulating linear combinations of products with up to `2^64` terms before performing a single Montgomery reduction per output coordinate.
