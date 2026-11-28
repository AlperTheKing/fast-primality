//! Public Montgomery arithmetic and lazy-reduction layer on `Modulus`.
//!
//! Representation invariants:
//! - **Single-length Montgomery residue (`&[u64]` / `&mut [u64]` of length `k = self.limbs()`):**
//!   Little-endian `u64` limbs representing `x_bar = (x * B^k) mod N` in **canonical** form
//!   `0 <= x_bar < N`, where `B = 2^64`.
//! - **Double-length (unreduced / lazy) accumulator (`&[u64]` / `&mut [u64]` of length
//!   `2 * k + 1 = self.double_limbs()`):**
//!   Little-endian `u64` limbs representing an unsigned integer `D` in `[0, B * N * B^k)`,
//!   i.e., `floor(D / B^k) < B * N`. Reducing `D` yields `(D * B^(-k)) mod N` in `[0, N)`.
//!   - Every `mul_unreduced(a, b)` and `sqr_unreduced(a)` on canonical inputs satisfies
//!     `0 <= D < N^2 < 1 * N * B^k` (and `D[2 * k] == 0`).
//!   - `double_add` preserves the invariant as long as the sum of headroom multipliers is `<= 2^64`
//!     (e.g., summing up to `2^64` unreduced canonical products, or `a^2 + c * b^2` for any `c: u64`).
//!   - `double_sub(u, v)` is valid for ANY `u, v < B * N * B^k` and adds the smallest multiple of
//!     `N * B^k` on borrow so the output is in `[0, max(u, N * B^k))`.
//! - **Zero allocation per operation:** Every Montgomery, lazy, and quadratic-ring operation takes
//!   a caller-provided `&mut MontScratch` (or requires no scratch) and performs zero heap allocation.

use crate::gmp::*;
use crate::medium::{sqr_kara_even, CacheLine};
use crate::small::{
    add_in_place, cmp_slices, get_bit, mul_fast, mul_redc_cios2, mul_redc_cios2_inline,
    redc_2way_core, redc_4way_unrolled, redc_finish_canon, sqr_fast, sub_in_place,
};
use crate::wide::WIDE_REDC_N_THRESHOLD;
use crate::Modulus;
use std::cmp::Ordering;

/// Maximum number of unreduced canonical products (`a_i * b_i < N^2 < N * B^k`) whose sum is
/// guaranteed to remain within the valid double-length accumulator domain `[0, 2^64 * N * B^k)`.
/// Expressed as `u64::MAX` (`2^64 - 1`) for convenient `u64` accounting; strictly speaking up to
/// `2^64` canonical products (including `a^2 + u64::MAX * b^2`) stay strictly below `2^64 * N * B^k`.
pub const DOUBLE_MAX_ADDENDS: u64 = u64::MAX;

const MONT_REDC2_START: usize = 37;

/// Reusable 128-byte-aligned scratch buffer for Montgomery, lazy-reduction, and quadratic-ring
/// operations. Allocate once per thread/modulus via `Modulus::new_scratch` and reuse indefinitely.
pub struct MontScratch {
    limbs: usize,
    buf: Vec<CacheLine>,
    /// Offsets (in `u64` limbs) inside `buf` for 4 single-length (`k`-limb, padded to `k+1`)
    /// temporaries and 3 double-length (`2*k+1`-limb) temporaries, with odd-cache-line strides.
    t_off: [usize; 4],
    d_off: [usize; 3],
}

impl MontScratch {
    /// Allocate a scratch buffer sized for moduli of up to `k` limbs (`k >= 2`).
    pub fn new(k: usize) -> Self {
        assert!(k >= 2, "MontScratch requires at least 2 limbs");
        // Each slot is padded to an odd number of 128B cache lines (16 u64s per line)
        // so consecutive slots never alias modulo 4 KiB / 16 KiB.
        let s_lines = (((k + 1) + 15) / 16) | 1;
        let d_lines = (((2 * k + 2) + 15) / 16) | 1;
        let s_stride = s_lines * 16;
        let d_stride = d_lines * 16;

        let t0 = 0;
        let t1 = t0 + s_stride;
        let t2 = t1 + s_stride;
        let t3 = t2 + s_stride;
        let d0 = t3 + s_stride;
        let d1 = d0 + d_stride;
        let d2 = d1 + d_stride;
        let total_lines = (d2 + d_stride) / 16;
        let buf = vec![CacheLine([0u64; 16]); total_lines];
        Self {
            limbs: k,
            buf,
            t_off: [t0, t1, t2, t3],
            d_off: [d0, d1, d2],
        }
    }

    /// Maximum modulus limb count this scratch buffer supports.
    #[inline]
    pub fn limbs(&self) -> usize {
        self.limbs
    }

    #[inline(always)]
    pub(crate) fn base_ptr(&mut self) -> *mut u64 {
        self.buf.as_mut_ptr() as *mut u64
    }

    #[inline(always)]
    pub(crate) fn t_off(&self) -> [usize; 4] {
        self.t_off
    }

    #[inline(always)]
    pub(crate) fn d_off(&self) -> [usize; 3] {
        self.d_off
    }
}

/// Estimate quotient `q <= floor(U / N) <= q + 3` for a `(k + 1)`-limb integer
/// `U = top * B^k + lo[0..k] < B * N`, using precomputed normalized reciprocal `(n_lz, n_d1, n_v1)`.
#[inline(always)]
pub(crate) fn estimate_q_k1(lo: &[u64], top: u64, n_lz: u32, n_d1: u64, n_v1: u64) -> u64 {
    let k = lo.len();
    debug_assert!(k >= 2);
    let (u1, u0) = if n_lz == 0 {
        (top, lo[k - 1])
    } else {
        let rsh = 64 - n_lz;
        let u1 = (top << n_lz) | (lo[k - 1] >> rsh);
        let u0 = (lo[k - 1] << n_lz) | (lo[k - 2] >> rsh);
        (u1, u0)
    };
    if n_d1 == 0 {
        u1
    } else {
        let u10 = ((u1 as u128) << 64) | (u0 as u128);
        (((u1 as u128) * (n_v1 as u128) + u10) >> 64) as u64
    }
}

/// Reduce a `(k + 1)`-limb value `u[0..=k]` with `0 <= U < B * N` modulo `N` in-place so that
/// `u[k] == 0` and `0 <= u[0..k] < N`.
#[inline(always)]
pub(crate) fn reduce_k1_mod_n(u: &mut [u64], n: &[u64], n_lz: u32, n_d1: u64, n_v1: u64) {
    let k = n.len();
    debug_assert_eq!(u.len(), k + 1);
    let n_hi = n[k - 1];

    // Fast path 0: already < N (covers 100% of single unreduced products a*b).
    if u[k] == 0
        && (u[k - 1] < n_hi || (u[k - 1] == n_hi && cmp_slices(&u[..k], n) == Ordering::Less))
    {
        return;
    }

    // Fast path 1: try one subtraction of N (covers 100% of 2-term sums a*b + c*d).
    if u[k] <= 1 {
        let bw = sub_in_place(&mut u[..k], n);
        u[k] -= bw;
        if u[k] == 0
            && (u[k - 1] < n_hi || (u[k - 1] == n_hi && cmp_slices(&u[..k], n) == Ordering::Less))
        {
            return;
        }
    }

    // General O(k) shifted-reciprocal reduction for any U < B * N.
    let q = estimate_q_k1(&u[..k], u[k], n_lz, n_d1, n_v1);
    if k <= 16 {
        let q128 = q as u128;
        let mut cs = 0u64;
        for i in 0..k {
            let ps = q128 * (n[i] as u128) + (cs as u128);
            let (d, bw) = u[i].overflowing_sub(ps as u64);
            u[i] = d;
            cs = ((ps >> 64) as u64) + (bw as u64);
        }
        u[k] -= cs;
        while u[k] != 0
            || u[k - 1] > n_hi
            || (u[k - 1] == n_hi && cmp_slices(&u[..k], n) != Ordering::Less)
        {
            u[k] -= sub_in_place(&mut u[..k], n);
        }
    } else {
        let ks = k as mp_size_t;
        unsafe {
            u[k] -= __gmpn_submul_1(u.as_mut_ptr(), n.as_ptr(), ks, q);
            while u[k] != 0
                || u[k - 1] > n_hi
                || (u[k - 1] == n_hi && __gmpn_cmp(u.as_ptr(), n.as_ptr(), ks) >= 0)
            {
                u[k] -= __gmpn_sub_n(u.as_mut_ptr(), u.as_ptr(), n.as_ptr(), ks);
            }
        }
    }
}

/// Recover from a borrow (`-B^(2k+1)`) in a `(2k+1)`-limb double-length subtraction where the
/// true signed value lies in `(-B * N * B^k, 0)`. Adds the smallest multiple `q * N * B^k` to
/// `acc[k..=2k]` that cancels the borrow, leaving `acc` in `[0, N * B^k)` (and `acc[2k] == 0`
/// once reduced, in fact `< N * B^k` directly).
///
/// Zero heap allocation: uses a stack buffer for `k <= 64` or caller's `tmp_k1` when available;
/// computes `neg_hi` without allocation using only the top 3 limbs of `B^(k+1) - acc[k..=2k]`!
#[inline(always)]
pub(crate) fn recover_double_borrow(
    acc: &mut [u64],
    n: &[u64],
    n_lz: u32,
    n_d1: u64,
    n_v1: u64,
) {
    let k = n.len();
    debug_assert_eq!(acc.len(), 2 * k + 1);

    // Fast path: add N once to acc[k..=2k]. Covers 100% of single-product subtractions (v < N * B^k).
    let c0 = if k <= 16 {
        add_in_place(&mut acc[k..2 * k], n)
    } else {
        unsafe { __gmpn_add_n(acc[k..].as_mut_ptr(), acc[k..].as_ptr(), n.as_ptr(), k as mp_size_t) }
    };
    let (nt, c1) = acc[2 * k].overflowing_add(c0);
    acc[2 * k] = nt;
    if c1 {
        return;
    }

    // General path: remaining negative magnitude `neg_hi = B^(k+1) - acc[k..=2k]` satisfies
    // `1 <= neg_hi <= (B - 1) * N < B * N`.
    // We only need the top 3 limbs of `neg_hi` (`neg_hi[k]`, `neg_hi[k-1]`, `neg_hi[k-2]`)!
    // For two's complement `B^(k+1) - X`: borrow into limb `k - 2` is 1 iff any lower limb
    // `acc[k .. k + (k - 2)]` is nonzero!
    let low_nonzero = acc[k..(2 * k - 2)].iter().any(|&w| w != 0);
    let mut bw = low_nonzero as u64;
    let d_km2 = 0u128
        .wrapping_sub(acc[2 * k - 2] as u128)
        .wrapping_sub(bw as u128);
    let nh_km2 = d_km2 as u64;
    bw = (d_km2 >> 127) as u64;

    let d_km1 = 0u128
        .wrapping_sub(acc[2 * k - 1] as u128)
        .wrapping_sub(bw as u128);
    let nh_km1 = d_km1 as u64;
    bw = (d_km1 >> 127) as u64;

    let nh_k = 0u64.wrapping_sub(acc[2 * k]).wrapping_sub(bw);

    let (u1, u0) = if n_lz == 0 {
        (nh_k, nh_km1)
    } else {
        let rsh = 64 - n_lz;
        let u1 = (nh_k << n_lz) | (nh_km1 >> rsh);
        let u0 = (nh_km1 << n_lz) | (nh_km2 >> rsh);
        (u1, u0)
    };
    let q = if n_d1 == 0 {
        u1
    } else {
        let u10 = ((u1 as u128) << 64) | (u0 as u128);
        (((u1 as u128) * (n_v1 as u128) + u10) >> 64) as u64
    };

    // Add q * N to acc[k..=2k]. Since q <= floor(neg_hi / N), acc[k..=2k] + q*N <= B^(k+1).
    let cy_m = if k <= 16 {
        let q128 = q as u128;
        let mut ca = 0u128;
        for i in 0..k {
            let s = (acc[k + i] as u128) + q128 * (n[i] as u128) + ca;
            acc[k + i] = s as u64;
            ca = s >> 64;
        }
        ca as u64
    } else {
        unsafe { __gmpn_addmul_1(acc[k..].as_mut_ptr(), n.as_ptr(), k as mp_size_t, q) }
    };
    let (nt2, mut done) = acc[2 * k].overflowing_add(cy_m);
    acc[2 * k] = nt2;
    while !done {
        let cc = if k <= 16 {
            add_in_place(&mut acc[k..2 * k], n)
        } else {
            unsafe {
                __gmpn_add_n(
                    acc[k..].as_mut_ptr(),
                    acc[k..].as_ptr(),
                    n.as_ptr(),
                    k as mp_size_t,
                )
            }
        };
        let (nt3, o3) = acc[2 * k].overflowing_add(cc);
        acc[2 * k] = nt3;
        done = o3;
    }
}

#[inline(never)]
fn sqr_unreduced_fixed<const N: usize, const N2: usize>(a: &[u64], out: &mut [u64]) {
    let mut x = [0u64; N];
    x.copy_from_slice(a);
    let t = sqr_fast::<N, N2>(&x);
    out[..N2].copy_from_slice(&t);
    out[N2] = 0;
}

#[inline(never)]
fn mul_unreduced_fixed<const N: usize, const N2: usize>(a: &[u64], b: &[u64], out: &mut [u64]) {
    let mut xa = [0u64; N];
    let mut xb = [0u64; N];
    xa.copy_from_slice(a);
    xb.copy_from_slice(b);
    let t = mul_fast::<N, N2>(&xa, &xb);
    out[..N2].copy_from_slice(&t);
    out[N2] = 0;
}

#[inline(never)]
fn mont_sqr_fixed<const N: usize, const N2: usize, const USE_4WAY: bool>(
    a: &[u64],
    n: &[u64],
    inv4: [u64; 4],
    out: &mut [u64],
) {
    let mut x = [0u64; N];
    let mut m = [0u64; N];
    x.copy_from_slice(a);
    m.copy_from_slice(n);
    let mut t = sqr_fast::<N, N2>(&x);
    if USE_4WAY {
        redc_4way_unrolled::<N, N2>(&mut t, &m, inv4);
    } else {
        redc_2way_core::<N, N2>(&mut t, &m, [inv4[0], inv4[1]]);
    }
    redc_finish_canon::<N, N2>(&mut x, &t, &m);
    out.copy_from_slice(&x);
}

#[inline(never)]
fn mont_mul_fixed<const N: usize>(
    a: &[u64],
    b: &[u64],
    n: &[u64],
    mip2: [u64; 2],
    out: &mut [u64],
) {
    let mut xa = [0u64; N];
    let mut xb = [0u64; N];
    let mut m = [0u64; N];
    xa.copy_from_slice(a);
    xb.copy_from_slice(b);
    m.copy_from_slice(n);
    let r = mul_redc_cios2::<N, true>(&xa, &xb, &m, mip2);
    out.copy_from_slice(&r);
}

#[inline(never)]
fn redc_only_fixed<const N: usize, const N2: usize, const USE_4WAY: bool>(
    acc: &mut [u64],
    n: &[u64],
    inv4: [u64; 4],
    out: &mut [u64],
) {
    let mut t = [0u64; N2];
    let mut m = [0u64; N];
    t.copy_from_slice(&acc[..N2]);
    m.copy_from_slice(n);
    if USE_4WAY {
        redc_4way_unrolled::<N, N2>(&mut t, &m, inv4);
    } else {
        redc_2way_core::<N, N2>(&mut t, &m, [inv4[0], inv4[1]]);
    }
    let mut x = [0u64; N];
    redc_finish_canon::<N, N2>(&mut x, &t, &m);
    out.copy_from_slice(&x);
}

impl Modulus {
    /// Length in `u64` limbs of a double-length unreduced accumulator (`2 * self.limbs() + 1`).
    #[inline]
    pub fn double_limbs(&self) -> usize {
        2 * self.n.len() + 1
    }

    /// Allocate a reusable 128-byte-aligned scratch buffer for this modulus.
    pub fn new_scratch(&self) -> MontScratch {
        MontScratch::new(self.n.len())
    }

    /// Original odd modulus `N` in little-endian `u64` limbs (length `self.limbs()`).
    #[inline]
    pub fn modulus_limbs(&self) -> &[u64] {
        &self.n
    }

    /// Canonical Montgomery representation of `1` (`B^k mod N`, length `self.limbs()`).
    #[inline]
    pub fn mont_one(&self) -> &[u64] {
        if self.scaled {
            &self.r_mod_n
        } else {
            &self.r_mod_m
        }
    }

    #[inline(always)]
    pub(crate) fn n_ip_slice(&self) -> &[u64] {
        if self.scaled {
            &self.n_ip
        } else {
            &self.ip
        }
    }

    /// Convert a canonical residue `a` (`0 <= a < N`, length `k`) into Montgomery form
    /// `out = (a * B^k) mod N` (canonical `< N`).
    pub fn to_mont(&self, a: &[u64], out: &mut [u64], scratch: &mut MontScratch) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert_eq!(out.len(), k);
        debug_assert!(cmp_slices(a, &self.n) == Ordering::Less);
        self.mont_mul(a, &self.r2_mod_n, out, scratch);
    }

    /// Convert an unsigned one-limb integer `a: u64` into Montgomery form
    /// `out = (a * B^k) mod N` (canonical `< N`). Faster than `to_mont` (`O(k)`).
    pub fn to_mont_u64(&self, a: u64, out: &mut [u64], scratch: &mut MontScratch) {
        let one = self.mont_one();
        self.mont_mul_u64(one, a, out, scratch);
    }

    /// Convert a canonical Montgomery residue `a` (`0 <= a < N`, length `k`) out of Montgomery
    /// form to the canonical integer residue `out = (a * B^(-k)) mod N` (`0 <= out < N`).
    pub fn from_mont(&self, a: &[u64], out: &mut [u64], scratch: &mut MontScratch) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert_eq!(out.len(), k);
        debug_assert!(scratch.limbs() >= k);
        debug_assert!(cmp_slices(a, &self.n) == Ordering::Less);

        let d0_off = scratch.d_off()[0];
        let acc = unsafe { std::slice::from_raw_parts_mut(scratch.base_ptr().add(d0_off), 2 * k + 1) };
        acc[..k].copy_from_slice(a);
        acc[k..2 * k + 1].fill(0);
        // acc < N < N * B^k, so direct REDC produces canonical < N.
        self.reduce_prechecked_double(acc, out);
    }

    /// Compare two canonical Montgomery residues for equality in `Z/N`.
    #[inline]
    pub fn mont_eq(&self, a: &[u64], b: &[u64]) -> bool {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert_eq!(b.len(), k);
        debug_assert!(cmp_slices(a, &self.n) == Ordering::Less);
        debug_assert!(cmp_slices(b, &self.n) == Ordering::Less);
        a == b
    }

    /// Test whether a canonical Montgomery residue represents `0 mod N`.
    #[inline]
    pub fn mont_is_zero(&self, a: &[u64]) -> bool {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert!(cmp_slices(a, &self.n) == Ordering::Less);
        a.iter().all(|&w| w == 0)
    }

    /// Test whether a canonical Montgomery residue represents `1 mod N`.
    #[inline]
    pub fn mont_is_one(&self, a: &[u64]) -> bool {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert!(cmp_slices(a, &self.n) == Ordering::Less);
        a == self.mont_one()
    }

    /// Modular addition: `out = (a + b) mod N` (canonical `< N`).
    #[inline]
    pub fn mont_add(&self, a: &[u64], b: &[u64], out: &mut [u64]) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert_eq!(b.len(), k);
        debug_assert_eq!(out.len(), k);
        let n_hi = self.n[k - 1];
        if k <= 16 {
            let mut cy = 0u64;
            for i in 0..k {
                let s = (a[i] as u128) + (b[i] as u128) + (cy as u128);
                out[i] = s as u64;
                cy = (s >> 64) as u64;
            }
            if cy != 0
                || out[k - 1] > n_hi
                || (out[k - 1] == n_hi && cmp_slices(out, &self.n) != Ordering::Less)
            {
                sub_in_place(out, &self.n);
            }
        } else {
            let ks = k as mp_size_t;
            unsafe {
                let cy = __gmpn_add_n(out.as_mut_ptr(), a.as_ptr(), b.as_ptr(), ks);
                if cy != 0
                    || out[k - 1] > n_hi
                    || (out[k - 1] == n_hi && __gmpn_cmp(out.as_ptr(), self.n.as_ptr(), ks) >= 0)
                {
                    __gmpn_sub_n(out.as_mut_ptr(), out.as_ptr(), self.n.as_ptr(), ks);
                }
            }
        }
    }

    /// In-place modular addition: `a = (a + b) mod N` (canonical `< N`).
    #[inline]
    pub fn mont_add_assign(&self, a: &mut [u64], b: &[u64]) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert_eq!(b.len(), k);
        let n_hi = self.n[k - 1];
        if k <= 16 {
            let cy = add_in_place(a, b);
            if cy != 0
                || a[k - 1] > n_hi
                || (a[k - 1] == n_hi && cmp_slices(a, &self.n) != Ordering::Less)
            {
                sub_in_place(a, &self.n);
            }
        } else {
            let ks = k as mp_size_t;
            unsafe {
                let cy = __gmpn_add_n(a.as_mut_ptr(), a.as_ptr(), b.as_ptr(), ks);
                if cy != 0
                    || a[k - 1] > n_hi
                    || (a[k - 1] == n_hi && __gmpn_cmp(a.as_ptr(), self.n.as_ptr(), ks) >= 0)
                {
                    __gmpn_sub_n(a.as_mut_ptr(), a.as_ptr(), self.n.as_ptr(), ks);
                }
            }
        }
    }

    /// Modular subtraction: `out = (a - b) mod N` (canonical `< N`).
    #[inline]
    pub fn mont_sub(&self, a: &[u64], b: &[u64], out: &mut [u64]) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert_eq!(b.len(), k);
        debug_assert_eq!(out.len(), k);
        if k <= 16 {
            let mut bw = 0u64;
            for i in 0..k {
                let d = (a[i] as u128)
                    .wrapping_sub(b[i] as u128)
                    .wrapping_sub(bw as u128);
                out[i] = d as u64;
                bw = (d >> 127) as u64;
            }
            if bw != 0 {
                add_in_place(out, &self.n);
            }
        } else {
            let ks = k as mp_size_t;
            unsafe {
                let bw = __gmpn_sub_n(out.as_mut_ptr(), a.as_ptr(), b.as_ptr(), ks);
                if bw != 0 {
                    __gmpn_add_n(out.as_mut_ptr(), out.as_ptr(), self.n.as_ptr(), ks);
                }
            }
        }
    }

    /// In-place modular subtraction: `a = (a - b) mod N` (canonical `< N`).
    #[inline]
    pub fn mont_sub_assign(&self, a: &mut [u64], b: &[u64]) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert_eq!(b.len(), k);
        if k <= 16 {
            let bw = sub_in_place(a, b);
            if bw != 0 {
                add_in_place(a, &self.n);
            }
        } else {
            let ks = k as mp_size_t;
            unsafe {
                let bw = __gmpn_sub_n(a.as_mut_ptr(), a.as_ptr(), b.as_ptr(), ks);
                if bw != 0 {
                    __gmpn_add_n(a.as_mut_ptr(), a.as_ptr(), self.n.as_ptr(), ks);
                }
            }
        }
    }

    /// Modular negation: `out = (-a) mod N` (canonical `< N`).
    #[inline]
    pub fn mont_neg(&self, a: &[u64], out: &mut [u64]) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert_eq!(out.len(), k);
        if self.mont_is_zero(a) {
            out.fill(0);
            return;
        }
        if k <= 16 {
            let mut bw = 0u64;
            for i in 0..k {
                let d = (self.n[i] as u128)
                    .wrapping_sub(a[i] as u128)
                    .wrapping_sub(bw as u128);
                out[i] = d as u64;
                bw = (d >> 127) as u64;
            }
        } else {
            unsafe {
                __gmpn_sub_n(out.as_mut_ptr(), self.n.as_ptr(), a.as_ptr(), k as mp_size_t);
            }
        }
    }

    /// In-place modular negation: `a = (-a) mod N` (canonical `< N`).
    #[inline]
    pub fn mont_neg_in_place(&self, a: &mut [u64]) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        if self.mont_is_zero(a) {
            return;
        }
        if k <= 16 {
            let mut bw = 0u64;
            for i in 0..k {
                let d = (self.n[i] as u128)
                    .wrapping_sub(a[i] as u128)
                    .wrapping_sub(bw as u128);
                a[i] = d as u64;
                bw = (d >> 127) as u64;
            }
        } else {
            unsafe {
                __gmpn_sub_n(a.as_mut_ptr(), self.n.as_ptr(), a.as_ptr(), k as mp_size_t);
            }
        }
    }

    /// Modular doubling: `out = (2 * a) mod N` (canonical `< N`).
    #[inline]
    pub fn mont_double(&self, a: &[u64], out: &mut [u64]) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert_eq!(out.len(), k);
        let n_hi = self.n[k - 1];
        if k <= 16 {
            let mut cy = 0u64;
            for i in 0..k {
                let v = a[i];
                out[i] = (v << 1) | cy;
                cy = v >> 63;
            }
            if cy != 0
                || out[k - 1] > n_hi
                || (out[k - 1] == n_hi && cmp_slices(out, &self.n) != Ordering::Less)
            {
                sub_in_place(out, &self.n);
            }
        } else {
            let ks = k as mp_size_t;
            unsafe {
                let cy = __gmpn_lshift(out.as_mut_ptr(), a.as_ptr(), ks, 1);
                if cy != 0
                    || out[k - 1] > n_hi
                    || (out[k - 1] == n_hi && __gmpn_cmp(out.as_ptr(), self.n.as_ptr(), ks) >= 0)
                {
                    __gmpn_sub_n(out.as_mut_ptr(), out.as_ptr(), self.n.as_ptr(), ks);
                }
            }
        }
    }

    /// In-place modular doubling: `a = (2 * a) mod N` (canonical `< N`).
    #[inline]
    pub fn mont_double_in_place(&self, a: &mut [u64]) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        let n_hi = self.n[k - 1];
        if k <= 16 {
            let mut cy = 0u64;
            for i in 0..k {
                let v = a[i];
                a[i] = (v << 1) | cy;
                cy = v >> 63;
            }
            if cy != 0
                || a[k - 1] > n_hi
                || (a[k - 1] == n_hi && cmp_slices(a, &self.n) != Ordering::Less)
            {
                sub_in_place(a, &self.n);
            }
        } else {
            let ks = k as mp_size_t;
            unsafe {
                let cy = __gmpn_lshift(a.as_mut_ptr(), a.as_ptr(), ks, 1);
                if cy != 0
                    || a[k - 1] > n_hi
                    || (a[k - 1] == n_hi && __gmpn_cmp(a.as_ptr(), self.n.as_ptr(), ks) >= 0)
                {
                    __gmpn_sub_n(a.as_mut_ptr(), a.as_ptr(), self.n.as_ptr(), ks);
                }
            }
        }
    }

    /// Modular halving: `out = (a / 2) mod N` (canonical `< N`, using oddness of `N`).
    #[inline]
    pub fn mont_halve(&self, a: &[u64], out: &mut [u64]) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert_eq!(out.len(), k);
        if (a[0] & 1) == 0 {
            if k <= 16 {
                let mut carry = 0u64;
                for i in (0..k).rev() {
                    let v = a[i];
                    out[i] = (v >> 1) | (carry << 63);
                    carry = v & 1;
                }
            } else {
                unsafe {
                    __gmpn_rshift(out.as_mut_ptr(), a.as_ptr(), k as mp_size_t, 1);
                }
            }
        } else if k <= 16 {
            let mut cy = 0u64;
            for i in 0..k {
                let s = (a[i] as u128) + (self.n[i] as u128) + (cy as u128);
                out[i] = s as u64;
                cy = (s >> 64) as u64;
            }
            let mut top_bit = cy;
            for i in (0..k).rev() {
                let v = out[i];
                out[i] = (v >> 1) | (top_bit << 63);
                top_bit = v & 1;
            }
        } else {
            let ks = k as mp_size_t;
            unsafe {
                let cy = __gmpn_add_n(out.as_mut_ptr(), a.as_ptr(), self.n.as_ptr(), ks);
                __gmpn_rshift(out.as_mut_ptr(), out.as_ptr(), ks, 1);
                out[k - 1] |= cy << 63;
            }
        }
    }

    /// Multiply a canonical Montgomery residue `a` by an unsigned one-limb constant `c: u64`
    /// modulo `N`: `out = (c * a) mod N` (canonical `< N`). Works for all odd moduli `N`.
    #[inline]
    pub fn mont_mul_u64(&self, a: &[u64], c: u64, out: &mut [u64], scratch: &mut MontScratch) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert_eq!(out.len(), k);
        debug_assert!(scratch.limbs() >= k);

        match c {
            0 => {
                out.fill(0);
                return;
            }
            1 => {
                out.copy_from_slice(a);
                return;
            }
            2 => {
                self.mont_double(a, out);
                return;
            }
            3 => {
                self.mont_double(a, out);
                self.mont_add_assign(out, a);
                return;
            }
            4 => {
                self.mont_double(a, out);
                self.mont_double_in_place(out);
                return;
            }
            _ => {}
        }

        let t_off = scratch.t_off()[0];
        let tmp = unsafe { std::slice::from_raw_parts_mut(scratch.base_ptr().add(t_off), k + 1) };
        if k <= 16 {
            let c128 = c as u128;
            let mut ca = 0u128;
            for i in 0..k {
                let p = (a[i] as u128) * c128 + ca;
                tmp[i] = p as u64;
                ca = p >> 64;
            }
            tmp[k] = ca as u64;
        } else {
            tmp[k] = unsafe { __gmpn_mul_1(tmp.as_mut_ptr(), a.as_ptr(), k as mp_size_t, c) };
        }
        reduce_k1_mod_n(tmp, &self.n, self.n_lz, self.n_d1, self.n_v1);
        out.copy_from_slice(&tmp[..k]);
    }

    /// In-place multiplication by an unsigned one-limb constant: `a = (c * a) mod N` (canonical `< N`).
    #[inline]
    pub fn mont_mul_u64_assign(&self, a: &mut [u64], c: u64, scratch: &mut MontScratch) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert!(scratch.limbs() >= k);
        match c {
            0 => {
                a.fill(0);
                return;
            }
            1 => return,
            2 => {
                self.mont_double_in_place(a);
                return;
            }
            _ => {}
        }
        let t_off = scratch.t_off()[0];
        let tmp = unsafe { std::slice::from_raw_parts_mut(scratch.base_ptr().add(t_off), k + 1) };
        if k <= 16 {
            let c128 = c as u128;
            let mut ca = 0u128;
            for i in 0..k {
                let p = (a[i] as u128) * c128 + ca;
                tmp[i] = p as u64;
                ca = p >> 64;
            }
            tmp[k] = ca as u64;
        } else {
            tmp[k] = unsafe { __gmpn_mul_1(tmp.as_mut_ptr(), a.as_ptr(), k as mp_size_t, c) };
        }
        reduce_k1_mod_n(tmp, &self.n, self.n_lz, self.n_d1, self.n_v1);
        a.copy_from_slice(&tmp[..k]);
    }

    /// Montgomery multiplication: `out = (a * b * B^(-k)) mod N` (canonical `< N`).
    pub fn mont_mul(&self, a: &[u64], b: &[u64], out: &mut [u64], scratch: &mut MontScratch) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert_eq!(b.len(), k);
        debug_assert_eq!(out.len(), k);
        debug_assert!(scratch.limbs() >= k);

        let mip2 = [self.n_inv4[0], self.n_inv4[1]];
        match k {
            2 => return mont_mul_fixed::<2>(a, b, &self.n, mip2, out),
            3 => return mont_mul_fixed::<3>(a, b, &self.n, mip2, out),
            4 => return mont_mul_fixed::<4>(a, b, &self.n, mip2, out),
            5 => return mont_mul_fixed::<5>(a, b, &self.n, mip2, out),
            6 => return mont_mul_fixed::<6>(a, b, &self.n, mip2, out),
            7 => return mont_mul_fixed::<7>(a, b, &self.n, mip2, out),
            8 => return mont_mul_fixed::<8>(a, b, &self.n, mip2, out),
            9 => return mont_mul_fixed::<9>(a, b, &self.n, mip2, out),
            10 => return mont_mul_fixed::<10>(a, b, &self.n, mip2, out),
            11 => return mont_mul_fixed::<11>(a, b, &self.n, mip2, out),
            12 => return mont_mul_fixed::<12>(a, b, &self.n, mip2, out),
            13 => return mont_mul_fixed::<13>(a, b, &self.n, mip2, out),
            14 => return mont_mul_fixed::<14>(a, b, &self.n, mip2, out),
            15 => return mont_mul_fixed::<15>(a, b, &self.n, mip2, out),
            16 => return mont_mul_fixed::<16>(a, b, &self.n, mip2, out),
            _ => {}
        }

        let d0_off = scratch.d_off()[0];
        let tp = unsafe { scratch.base_ptr().add(d0_off) };
        let ks = k as mp_size_t;
        unsafe {
            __gmpn_mul_n(tp, a.as_ptr(), b.as_ptr(), ks);
            self.reduce_prechecked_ptr(tp, out.as_mut_ptr());
        }
    }

    /// Montgomery squaring: `out = (a^2 * B^(-k)) mod N` (canonical `< N`).
    pub fn mont_sqr(&self, a: &[u64], out: &mut [u64], scratch: &mut MontScratch) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert_eq!(out.len(), k);
        debug_assert!(scratch.limbs() >= k);

        match k {
            2 => return mont_sqr_fixed::<2, 4, false>(a, &self.n, self.n_inv4, out),
            3 => return mont_sqr_fixed::<3, 6, false>(a, &self.n, self.n_inv4, out),
            4 => return mont_sqr_fixed::<4, 8, true>(a, &self.n, self.n_inv4, out),
            5 => return mont_sqr_fixed::<5, 10, false>(a, &self.n, self.n_inv4, out),
            6 => return mont_sqr_fixed::<6, 12, false>(a, &self.n, self.n_inv4, out),
            7 => return mont_sqr_fixed::<7, 14, false>(a, &self.n, self.n_inv4, out),
            8 => return mont_sqr_fixed::<8, 16, true>(a, &self.n, self.n_inv4, out),
            9 => return mont_sqr_fixed::<9, 18, false>(a, &self.n, self.n_inv4, out),
            10 => return mont_sqr_fixed::<10, 20, false>(a, &self.n, self.n_inv4, out),
            11 => return mont_sqr_fixed::<11, 22, false>(a, &self.n, self.n_inv4, out),
            12 => return mont_sqr_fixed::<12, 24, true>(a, &self.n, self.n_inv4, out),
            13 => return mont_sqr_fixed::<13, 26, false>(a, &self.n, self.n_inv4, out),
            14 => return mont_sqr_fixed::<14, 28, false>(a, &self.n, self.n_inv4, out),
            15 => return mont_sqr_fixed::<15, 30, false>(a, &self.n, self.n_inv4, out),
            16 => return mont_sqr_fixed::<16, 32, false>(a, &self.n, self.n_inv4, out),
            _ => {}
        }

        let d0_off = scratch.d_off()[0];
        let tp = unsafe { scratch.base_ptr().add(d0_off) };
        let t_slice = unsafe { std::slice::from_raw_parts_mut(tp, 2 * k) };
        match k {
            18 => sqr_kara_even::<18, 36, 9>(a, t_slice),
            20 => sqr_kara_even::<20, 40, 10>(a, t_slice),
            22 => sqr_kara_even::<22, 44, 11>(a, t_slice),
            24 => sqr_kara_even::<24, 48, 12>(a, t_slice),
            26 => sqr_kara_even::<26, 52, 13>(a, t_slice),
            28 => sqr_kara_even::<28, 56, 14>(a, t_slice),
            _ => unsafe {
                __gmpn_sqr(tp, a.as_ptr(), k as mp_size_t);
            },
        }
        unsafe {
            self.reduce_prechecked_ptr(tp, out.as_mut_ptr());
        }
    }

    /// In-place Montgomery squaring: `a = (a^2 * B^(-k)) mod N` (canonical `< N`).
    #[inline]
    pub fn mont_sqr_in_place(&self, a: &mut [u64], scratch: &mut MontScratch) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert!(scratch.limbs() >= k);
        let t_off = scratch.t_off()[3];
        let tmp_ptr = unsafe { scratch.base_ptr().add(t_off) };
        unsafe {
            std::ptr::copy_nonoverlapping(a.as_ptr(), tmp_ptr, k);
            let src = std::slice::from_raw_parts(tmp_ptr, k);
            self.mont_sqr(src, a, scratch);
        }
    }

    /// In-place Montgomery multiplication: `a = (a * b * B^(-k)) mod N` (canonical `< N`).
    #[inline]
    pub fn mont_mul_assign(&self, a: &mut [u64], b: &[u64], scratch: &mut MontScratch) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert_eq!(b.len(), k);
        debug_assert!(scratch.limbs() >= k);
        let t_off = scratch.t_off()[3];
        let tmp_ptr = unsafe { scratch.base_ptr().add(t_off) };
        unsafe {
            std::ptr::copy_nonoverlapping(a.as_ptr(), tmp_ptr, k);
            let src = std::slice::from_raw_parts(tmp_ptr, k);
            self.mont_mul(src, b, a, scratch);
        }
    }

    // ---- Lazy-reduction layer ----

    /// Exact unreduced product `out = a * b` in `2 * k + 1` limbs (`out[2 * k] == 0`,
    /// `0 <= out < N^2 < N * B^k`, consuming 1 unit of double-length headroom).
    pub fn mul_unreduced(&self, a: &[u64], b: &[u64], out: &mut [u64]) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert_eq!(b.len(), k);
        debug_assert_eq!(out.len(), 2 * k + 1);
        match k {
            2 => mul_unreduced_fixed::<2, 4>(a, b, out),
            3 => mul_unreduced_fixed::<3, 6>(a, b, out),
            4 => mul_unreduced_fixed::<4, 8>(a, b, out),
            5 => mul_unreduced_fixed::<5, 10>(a, b, out),
            6 => mul_unreduced_fixed::<6, 12>(a, b, out),
            7 => mul_unreduced_fixed::<7, 14>(a, b, out),
            8 => mul_unreduced_fixed::<8, 16>(a, b, out),
            9 => mul_unreduced_fixed::<9, 18>(a, b, out),
            10 => mul_unreduced_fixed::<10, 20>(a, b, out),
            11 => mul_unreduced_fixed::<11, 22>(a, b, out),
            12 => mul_unreduced_fixed::<12, 24>(a, b, out),
            13 => mul_unreduced_fixed::<13, 26>(a, b, out),
            14 => mul_unreduced_fixed::<14, 28>(a, b, out),
            15 => mul_unreduced_fixed::<15, 30>(a, b, out),
            16 => mul_unreduced_fixed::<16, 32>(a, b, out),
            _ => {
                unsafe {
                    __gmpn_mul_n(out.as_mut_ptr(), a.as_ptr(), b.as_ptr(), k as mp_size_t);
                }
                out[2 * k] = 0;
            }
        }
    }

    /// Exact unreduced square `out = a^2` in `2 * k + 1` limbs (`out[2 * k] == 0`,
    /// `0 <= out < N^2 < N * B^k`, consuming 1 unit of double-length headroom).
    pub fn sqr_unreduced(&self, a: &[u64], out: &mut [u64]) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert_eq!(out.len(), 2 * k + 1);
        match k {
            2 => sqr_unreduced_fixed::<2, 4>(a, out),
            3 => sqr_unreduced_fixed::<3, 6>(a, out),
            4 => sqr_unreduced_fixed::<4, 8>(a, out),
            5 => sqr_unreduced_fixed::<5, 10>(a, out),
            6 => sqr_unreduced_fixed::<6, 12>(a, out),
            7 => sqr_unreduced_fixed::<7, 14>(a, out),
            8 => sqr_unreduced_fixed::<8, 16>(a, out),
            9 => sqr_unreduced_fixed::<9, 18>(a, out),
            10 => sqr_unreduced_fixed::<10, 20>(a, out),
            11 => sqr_unreduced_fixed::<11, 22>(a, out),
            12 => sqr_unreduced_fixed::<12, 24>(a, out),
            13 => sqr_unreduced_fixed::<13, 26>(a, out),
            14 => sqr_unreduced_fixed::<14, 28>(a, out),
            15 => sqr_unreduced_fixed::<15, 30>(a, out),
            16 => sqr_unreduced_fixed::<16, 32>(a, out),
            18 => {
                sqr_kara_even::<18, 36, 9>(a, &mut out[..36]);
                out[36] = 0;
            }
            20 => {
                sqr_kara_even::<20, 40, 10>(a, &mut out[..40]);
                out[40] = 0;
            }
            22 => {
                sqr_kara_even::<22, 44, 11>(a, &mut out[..44]);
                out[44] = 0;
            }
            24 => {
                sqr_kara_even::<24, 48, 12>(a, &mut out[..48]);
                out[48] = 0;
            }
            26 => {
                sqr_kara_even::<26, 52, 13>(a, &mut out[..52]);
                out[52] = 0;
            }
            28 => {
                sqr_kara_even::<28, 56, 14>(a, &mut out[..56]);
                out[56] = 0;
            }
            _ => {
                unsafe {
                    __gmpn_sqr(out.as_mut_ptr(), a.as_ptr(), k as mp_size_t);
                }
                out[2 * k] = 0;
            }
        }
    }

    /// Add two double-length accumulators (`2 * k + 1` limbs): `out = u + v`.
    /// Precondition: `u + v < B * N * B^k` (no overflow out of `2 * k + 1` limbs).
    #[inline]
    pub fn double_add(&self, u: &[u64], v: &[u64], out: &mut [u64]) {
        let dlen = 2 * self.n.len() + 1;
        debug_assert_eq!(u.len(), dlen);
        debug_assert_eq!(v.len(), dlen);
        debug_assert_eq!(out.len(), dlen);
        let cy = if dlen <= 33 {
            let mut c = 0u64;
            for i in 0..dlen {
                let s = (u[i] as u128) + (v[i] as u128) + (c as u128);
                out[i] = s as u64;
                c = (s >> 64) as u64;
            }
            c
        } else {
            unsafe { __gmpn_add_n(out.as_mut_ptr(), u.as_ptr(), v.as_ptr(), dlen as mp_size_t) }
        };
        debug_assert_eq!(cy, 0, "double_add exceeded double-length headroom");
    }

    /// In-place addition of double-length accumulators (`2 * k + 1` limbs): `acc += v`.
    /// Precondition: `acc + v < B * N * B^k`.
    #[inline]
    pub fn double_add_assign(&self, acc: &mut [u64], v: &[u64]) {
        let dlen = 2 * self.n.len() + 1;
        debug_assert_eq!(acc.len(), dlen);
        debug_assert_eq!(v.len(), dlen);
        let cy = if dlen <= 33 {
            add_in_place(acc, v)
        } else {
            unsafe { __gmpn_add_n(acc.as_mut_ptr(), acc.as_ptr(), v.as_ptr(), dlen as mp_size_t) }
        };
        debug_assert_eq!(cy, 0, "double_add_assign exceeded double-length headroom");
    }

    /// Subtract two double-length accumulators (`2 * k + 1` limbs):
    /// `out = u - v` if `u >= v`, else `u - v + q * N * B^k` in `[0, N * B^k)`.
    /// Valid for ANY `0 <= u, v < B * N * B^k`; output is strictly `< max(u, N * B^k) < B * N * B^k`.
    #[inline]
    pub fn double_sub(&self, u: &[u64], v: &[u64], out: &mut [u64]) {
        let dlen = 2 * self.n.len() + 1;
        debug_assert_eq!(u.len(), dlen);
        debug_assert_eq!(v.len(), dlen);
        debug_assert_eq!(out.len(), dlen);
        let bw = if dlen <= 33 {
            let mut b = 0u64;
            for i in 0..dlen {
                let d = (u[i] as u128)
                    .wrapping_sub(v[i] as u128)
                    .wrapping_sub(b as u128);
                out[i] = d as u64;
                b = (d >> 127) as u64;
            }
            b
        } else {
            unsafe { __gmpn_sub_n(out.as_mut_ptr(), u.as_ptr(), v.as_ptr(), dlen as mp_size_t) }
        };
        if bw != 0 {
            recover_double_borrow(out, &self.n, self.n_lz, self.n_d1, self.n_v1);
        }
    }

    /// In-place subtraction of double-length accumulators (`2 * k + 1` limbs):
    /// `acc = (acc - v)` mod `N * B^k` (adds smallest multiple of `N * B^k` on borrow).
    /// Valid for ANY `0 <= acc, v < B * N * B^k`.
    #[inline]
    pub fn double_sub_assign(&self, acc: &mut [u64], v: &[u64]) {
        let dlen = 2 * self.n.len() + 1;
        debug_assert_eq!(acc.len(), dlen);
        debug_assert_eq!(v.len(), dlen);
        let bw = if dlen <= 33 {
            sub_in_place(acc, v)
        } else {
            unsafe { __gmpn_sub_n(acc.as_mut_ptr(), acc.as_ptr(), v.as_ptr(), dlen as mp_size_t) }
        };
        if bw != 0 {
            recover_double_borrow(acc, &self.n, self.n_lz, self.n_d1, self.n_v1);
        }
    }

    /// Scale a double-length accumulator by an unsigned one-limb constant: `out = c * u`.
    /// Precondition: `c * u < B * N * B^k` (in particular, valid for ANY single unreduced product
    /// `u < N * B^k` and ANY `c: u64`).
    #[inline]
    pub fn double_mul_u64(&self, u: &[u64], c: u64, out: &mut [u64]) {
        let dlen = 2 * self.n.len() + 1;
        debug_assert_eq!(u.len(), dlen);
        debug_assert_eq!(out.len(), dlen);
        if c == 0 {
            out.fill(0);
            return;
        }
        if c == 1 {
            out.copy_from_slice(u);
            return;
        }
        let cy = if dlen <= 33 {
            let c128 = c as u128;
            let mut ca = 0u128;
            for i in 0..dlen {
                let p = (u[i] as u128) * c128 + ca;
                out[i] = p as u64;
                ca = p >> 64;
            }
            ca as u64
        } else {
            unsafe { __gmpn_mul_1(out.as_mut_ptr(), u.as_ptr(), dlen as mp_size_t, c) }
        };
        debug_assert_eq!(cy, 0, "double_mul_u64 exceeded double-length headroom");
    }

    /// Fused multiply-accumulate on double-length accumulators: `acc += c * v`.
    /// Precondition: `v[2 * k] == 0` (e.g. a single unreduced product/square `< N * B^k`) and
    /// `acc + c * v < B * N * B^k`.
    #[inline]
    pub fn double_add_mul_u64(&self, acc: &mut [u64], v: &[u64], c: u64) {
        let k = self.n.len();
        let k2 = 2 * k;
        debug_assert_eq!(acc.len(), k2 + 1);
        debug_assert_eq!(v.len(), k2 + 1);
        debug_assert_eq!(v[k2], 0, "double_add_mul_u64 expects v[2*k] == 0");
        if c == 0 {
            return;
        }
        if c == 1 {
            self.double_add_assign(acc, v);
            return;
        }
        let cy = if k <= 16 {
            let c128 = c as u128;
            let mut ca = 0u128;
            for i in 0..k2 {
                let s = (acc[i] as u128) + (v[i] as u128) * c128 + ca;
                acc[i] = s as u64;
                ca = s >> 64;
            }
            ca as u64
        } else {
            unsafe { __gmpn_addmul_1(acc.as_mut_ptr(), v.as_ptr(), k2 as mp_size_t, c) }
        };
        let (nt, ov) = acc[k2].overflowing_add(cy);
        acc[k2] = nt;
        debug_assert!(!ov, "double_add_mul_u64 exceeded double-length headroom");
    }

    /// Fused multiply-subtract on double-length accumulators: `acc = (acc - c * v) mod (N * B^k)`.
    /// Precondition: `0 <= acc < B * N * B^k`, `v[2 * k] == 0`, and `0 <= c * v < B * N * B^k`
    /// (in particular valid for ANY single unreduced product/square `v < N * B^k` and ANY `c: u64`).
    #[inline]
    pub fn double_sub_mul_u64(&self, acc: &mut [u64], v: &[u64], c: u64) {
        let k = self.n.len();
        let k2 = 2 * k;
        debug_assert_eq!(acc.len(), k2 + 1);
        debug_assert_eq!(v.len(), k2 + 1);
        debug_assert_eq!(v[k2], 0, "double_sub_mul_u64 expects v[2*k] == 0");
        if c == 0 {
            return;
        }
        if c == 1 {
            self.double_sub_assign(acc, v);
            return;
        }
        let bw = if k <= 16 {
            let c128 = c as u128;
            let mut b = 0u64;
            for i in 0..k2 {
                let p = (v[i] as u128) * c128 + (b as u128);
                let (d, o) = acc[i].overflowing_sub(p as u64);
                acc[i] = d;
                b = ((p >> 64) as u64) + (o as u64);
            }
            b
        } else {
            unsafe { __gmpn_submul_1(acc.as_mut_ptr(), v.as_ptr(), k2 as mp_size_t, c) }
        };
        let (nt, uf) = acc[k2].overflowing_sub(bw);
        acc[k2] = nt;
        if uf {
            recover_double_borrow(acc, &self.n, self.n_lz, self.n_d1, self.n_v1);
        }
    }

    /// Perform one Montgomery reduction on an accumulated double-length value `acc` (`2 * k + 1`
    /// limbs, `0 <= acc < B * N * B^k`), writing the canonical residue `(acc * B^(-k)) mod N`
    /// in `[0, N)` to `out`.
    ///
    /// Note: `acc` is reduced in-place as scratch (zero extra copy); its contents after the call
    /// are unspecified.
    pub fn reduce_double(&self, acc: &mut [u64], out: &mut [u64], _scratch: &mut MontScratch) {
        let k = self.n.len();
        debug_assert_eq!(acc.len(), 2 * k + 1);
        debug_assert_eq!(out.len(), k);
        // Reduce upper (k + 1) limbs modulo N so acc[2*k] == 0 and acc[0..2*k] < N * B^k.
        reduce_k1_mod_n(&mut acc[k..=2 * k], &self.n, self.n_lz, self.n_d1, self.n_v1);
        self.reduce_prechecked_double(acc, out);
    }

    /// Internal REDC when `acc[0..2*k] < N * B^k` is already guaranteed.
    #[inline(always)]
    pub(crate) fn reduce_prechecked_double(&self, acc: &mut [u64], out: &mut [u64]) {
        let k = self.n.len();
        match k {
            2 => redc_only_fixed::<2, 4, false>(acc, &self.n, self.n_inv4, out),
            3 => redc_only_fixed::<3, 6, false>(acc, &self.n, self.n_inv4, out),
            4 => redc_only_fixed::<4, 8, true>(acc, &self.n, self.n_inv4, out),
            5 => redc_only_fixed::<5, 10, false>(acc, &self.n, self.n_inv4, out),
            6 => redc_only_fixed::<6, 12, false>(acc, &self.n, self.n_inv4, out),
            7 => redc_only_fixed::<7, 14, false>(acc, &self.n, self.n_inv4, out),
            8 => redc_only_fixed::<8, 16, true>(acc, &self.n, self.n_inv4, out),
            9 => redc_only_fixed::<9, 18, false>(acc, &self.n, self.n_inv4, out),
            10 => redc_only_fixed::<10, 20, false>(acc, &self.n, self.n_inv4, out),
            11 => redc_only_fixed::<11, 22, false>(acc, &self.n, self.n_inv4, out),
            12 => redc_only_fixed::<12, 24, true>(acc, &self.n, self.n_inv4, out),
            13 => redc_only_fixed::<13, 26, false>(acc, &self.n, self.n_inv4, out),
            14 => redc_only_fixed::<14, 28, false>(acc, &self.n, self.n_inv4, out),
            15 => redc_only_fixed::<15, 30, false>(acc, &self.n, self.n_inv4, out),
            16 => redc_only_fixed::<16, 32, false>(acc, &self.n, self.n_inv4, out),
            _ => unsafe {
                self.reduce_prechecked_ptr(acc.as_mut_ptr(), out.as_mut_ptr());
            },
        }
    }

    #[inline(always)]
    unsafe fn reduce_prechecked_ptr(&self, tp: *mut u64, outp: *mut u64) {
        let k = self.n.len();
        let ks = k as mp_size_t;
        let np = self.n.as_ptr();
        unsafe {
            if k < MONT_REDC2_START {
                let cy = __gmpn_redc_1(outp, tp, np, ks, self.n_inv4[0]);
                if cy != 0 || __gmpn_cmp(outp, np, ks) >= 0 {
                    __gmpn_sub_n(outp, outp, np, ks);
                }
            } else if k < WIDE_REDC_N_THRESHOLD {
                let mip2 = [self.n_inv4[0], self.n_inv4[1]];
                let cy = __gmpn_redc_2(outp, tp, np, ks, mip2.as_ptr());
                if cy != 0 || __gmpn_cmp(outp, np, ks) >= 0 {
                    __gmpn_sub_n(outp, outp, np, ks);
                }
            } else {
                __gmpn_redc_n(outp, tp, np, ks, self.n_ip_slice().as_ptr());
            }
        }
    }

    #[inline(always)]
    unsafe fn reduce_prechecked_ptr_with_n(&self, tp: *mut u64, outp: *mut u64, np: *const u64) {
        let k = self.n.len();
        let ks = k as mp_size_t;
        unsafe {
            if k < MONT_REDC2_START {
                let cy = __gmpn_redc_1(outp, tp, np, ks, self.n_inv4[0]);
                if cy != 0 || __gmpn_cmp(outp, np, ks) >= 0 {
                    __gmpn_sub_n(outp, outp, np, ks);
                }
            } else if k < WIDE_REDC_N_THRESHOLD {
                let mip2 = [self.n_inv4[0], self.n_inv4[1]];
                let cy = __gmpn_redc_2(outp, tp, np, ks, mip2.as_ptr());
                if cy != 0 || __gmpn_cmp(outp, np, ks) >= 0 {
                    __gmpn_sub_n(outp, outp, np, ks);
                }
            } else {
                __gmpn_redc_n(outp, tp, np, ks, self.n_ip_slice().as_ptr());
            }
        }
    }

    /// Fused Montgomery Lucas ladder for RQFT: computes `(V_k, V_{k+1})` starting from
    /// `(V_0 = 2, V_1 = P)` in Montgomery form, recording `at_t` and `minus_at` for class 3.
    #[allow(clippy::too_many_arguments)]
    pub fn lucas_ladder_rqft(
        &self,
        p_s: &[u64],
        two_s: &[u64],
        neg_two_s: &[u64],
        neg_p_s: &[u64],
        k_exp: &[u64],
        k_bits: usize,
        t_bits: usize,
        class3: bool,
        out_x: &mut [u64],
        out_y: &mut [u64],
        out_at_t: &mut [u64],
    ) -> (bool, Option<isize>) {
        let k = self.n.len();
        debug_assert_eq!(p_s.len(), k);
        debug_assert_eq!(two_s.len(), k);
        debug_assert_eq!(out_x.len(), k);
        debug_assert_eq!(out_y.len(), k);
        debug_assert_eq!(out_at_t.len(), k);

        macro_rules! go_lucas {
            ($N:expr, $N2:expr, $u4:expr) => {{
                return lucas_ladder_fixed::<$N, $N2, $u4>(
                    p_s, two_s, neg_two_s, neg_p_s, k_exp, k_bits, t_bits, class3, &self.n,
                    self.n_inv4, out_x, out_y, out_at_t,
                );
            }};
        }
        match k {
            2 => go_lucas!(2, 4, false),
            3 => go_lucas!(3, 6, false),
            4 => go_lucas!(4, 8, true),
            5 => go_lucas!(5, 10, false),
            6 => go_lucas!(6, 12, false),
            7 => go_lucas!(7, 14, false),
            8 => go_lucas!(8, 16, true),
            9 => go_lucas!(9, 18, false),
            10 => go_lucas!(10, 20, false),
            11 => go_lucas!(11, 22, false),
            12 => go_lucas!(12, 24, true),
            13 => go_lucas!(13, 26, false),
            14 => go_lucas!(14, 28, false),
            15 => go_lucas!(15, 30, false),
            16 => go_lucas!(16, 32, false),
            _ => {}
        }

        // k >= 17: single 128B-aligned odd-stride buffer holding x, y, cross, sq_tmp, n_local, d0.
        let s_stride = (((k + 1) + 15) / 16 | 1) * 16;
        let d_stride = (((2 * k + 2) + 15) / 16 | 1) * 16;
        let total_lines = (5 * s_stride + d_stride) / 16;
        let mut buf = vec![CacheLine([0u64; 16]); total_lines];
        let base = buf.as_mut_ptr() as *mut u64;
        let mut xp = base;
        let mut yp = unsafe { base.add(s_stride) };
        let mut crossp = unsafe { base.add(2 * s_stride) };
        let mut sqp = unsafe { base.add(3 * s_stride) };
        let np = unsafe { base.add(4 * s_stride) };
        let tp = unsafe { base.add(5 * s_stride) };
        let ks = k as mp_size_t;

        let mut has_at_t = false;
        let mut minus_at = None;
        unsafe {
            std::ptr::copy_nonoverlapping(two_s.as_ptr(), xp, k);
            std::ptr::copy_nonoverlapping(p_s.as_ptr(), yp, k);
            std::ptr::copy_nonoverlapping(self.n.as_ptr(), np, k);

            for pos in (0..=k_bits).rev() {
                if class3 {
                    let used = k_bits - pos;
                    if used == t_bits
                        && std::slice::from_raw_parts(xp, k) == std::slice::from_raw_parts(yp, k)
                    {
                        has_at_t = true;
                        std::ptr::copy_nonoverlapping(xp, out_at_t.as_mut_ptr(), k);
                    }
                    if used > t_bits
                        && minus_at.is_none()
                        && std::slice::from_raw_parts(xp, k) == neg_two_s
                        && std::slice::from_raw_parts(yp, k) == neg_p_s
                    {
                        minus_at = Some((used - t_bits) as isize);
                    }
                }
                if pos == 0 {
                    break;
                }
                if pos == k_bits {
                    // Top bit of k_exp is 1: (2, P) -> (P, P^2 - 2) without multiplying 2*P.
                    self.sqr_raw_ptr(yp, tp);
                    self.reduce_prechecked_ptr_with_n(tp, sqp, np);
                    let bw = __gmpn_sub_n(sqp, sqp, two_s.as_ptr(), ks);
                    if bw != 0 {
                        __gmpn_add_n(sqp, sqp, np, ks);
                    }
                    // New x = old y, new y = sqp.
                    let old_x = xp;
                    xp = yp;
                    yp = sqp;
                    sqp = old_x;
                    continue;
                }
                let i = pos - 1;
                __gmpn_mul_n(tp, xp, yp, ks);
                self.reduce_prechecked_ptr_with_n(tp, crossp, np);
                let bw = __gmpn_sub_n(crossp, crossp, p_s.as_ptr(), ks);
                if bw != 0 {
                    __gmpn_add_n(crossp, crossp, np, ks);
                }

                if get_bit(k_exp, i) == 1 {
                    self.sqr_raw_ptr(yp, tp);
                    self.reduce_prechecked_ptr_with_n(tp, sqp, np);
                    let bw = __gmpn_sub_n(sqp, sqp, two_s.as_ptr(), ks);
                    if bw != 0 {
                        __gmpn_add_n(sqp, sqp, np, ks);
                    }
                    std::mem::swap(&mut yp, &mut sqp);
                    std::mem::swap(&mut xp, &mut crossp);
                } else {
                    self.sqr_raw_ptr(xp, tp);
                    self.reduce_prechecked_ptr_with_n(tp, sqp, np);
                    let bw = __gmpn_sub_n(sqp, sqp, two_s.as_ptr(), ks);
                    if bw != 0 {
                        __gmpn_add_n(sqp, sqp, np, ks);
                    }
                    std::mem::swap(&mut xp, &mut sqp);
                    std::mem::swap(&mut yp, &mut crossp);
                }
            }
            std::ptr::copy_nonoverlapping(xp, out_x.as_mut_ptr(), k);
            std::ptr::copy_nonoverlapping(yp, out_y.as_mut_ptr(), k);
        }
        (has_at_t, minus_at)
    }

    #[inline(always)]
    unsafe fn sqr_raw_ptr(&self, ap: *const u64, tp: *mut u64) {
        let k = self.n.len();
        unsafe {
            let a_slice = std::slice::from_raw_parts(ap, k);
            let t_slice = std::slice::from_raw_parts_mut(tp, 2 * k);
            match k {
                18 => sqr_kara_even::<18, 36, 9>(a_slice, t_slice),
                20 => sqr_kara_even::<20, 40, 10>(a_slice, t_slice),
                22 => sqr_kara_even::<22, 44, 11>(a_slice, t_slice),
                24 => sqr_kara_even::<24, 48, 12>(a_slice, t_slice),
                26 => sqr_kara_even::<26, 52, 13>(a_slice, t_slice),
                28 => sqr_kara_even::<28, 56, 14>(a_slice, t_slice),
                _ => __gmpn_sqr(tp, ap, k as mp_size_t),
            }
        }
    }
}

#[inline(always)]
fn sub_mod_fixed_local<const N: usize>(a: &[u64; N], b: &[u64; N], m: &[u64; N]) -> [u64; N] {
    let mut r = [0u64; N];
    let mut bw = 0u64;
    for i in 0..N {
        let d = (a[i] as u128)
            .wrapping_sub(b[i] as u128)
            .wrapping_sub(bw as u128);
        r[i] = d as u64;
        bw = (d >> 127) as u64;
    }
    if bw != 0 {
        add_in_place(&mut r, m);
    }
    r
}

#[inline(never)]
#[allow(clippy::too_many_arguments)]
fn lucas_ladder_fixed<const N: usize, const N2: usize, const USE_4WAY: bool>(
    p_s: &[u64],
    two_s: &[u64],
    neg_two_s: &[u64],
    neg_p_s: &[u64],
    k_exp: &[u64],
    k_bits: usize,
    t_bits: usize,
    class3: bool,
    n_s: &[u64],
    inv4: [u64; 4],
    out_x: &mut [u64],
    out_y: &mut [u64],
    out_at_t: &mut [u64],
) -> (bool, Option<isize>) {
    let mut p = [0u64; N];
    let mut two = [0u64; N];
    let mut neg_two = [0u64; N];
    let mut neg_p = [0u64; N];
    let mut m = [0u64; N];
    p.copy_from_slice(p_s);
    two.copy_from_slice(two_s);
    neg_two.copy_from_slice(neg_two_s);
    neg_p.copy_from_slice(neg_p_s);
    m.copy_from_slice(n_s);
    let mip2 = [inv4[0], inv4[1]];

    let mut x = two;
    let mut y = p;
    let mut has_at_t = false;
    let mut at_t = [0u64; N];
    let mut minus_at = None;

    for pos in (0..=k_bits).rev() {
        if class3 {
            let used = k_bits - pos;
            if used == t_bits && x == y {
                has_at_t = true;
                at_t = x;
            }
            if used > t_bits && minus_at.is_none() && x == neg_two && y == neg_p {
                minus_at = Some((used - t_bits) as isize);
            }
        }
        if pos == 0 {
            break;
        }
        if pos == k_bits {
            let mut t = sqr_fast::<N, N2>(&y);
            if USE_4WAY {
                redc_4way_unrolled::<N, N2>(&mut t, &m, inv4);
            } else {
                redc_2way_core::<N, N2>(&mut t, &m, mip2);
            }
            let mut sq = [0u64; N];
            redc_finish_canon::<N, N2>(&mut sq, &t, &m);
            x = y;
            y = sub_mod_fixed_local(&sq, &two, &m);
            continue;
        }
        let i = pos - 1;
        let prod = mul_redc_cios2_inline::<N, true>(&x, &y, &m, mip2);
        let cross = sub_mod_fixed_local(&prod, &p, &m);
        if get_bit(k_exp, i) == 1 {
            let mut t = sqr_fast::<N, N2>(&y);
            if USE_4WAY {
                redc_4way_unrolled::<N, N2>(&mut t, &m, inv4);
            } else {
                redc_2way_core::<N, N2>(&mut t, &m, mip2);
            }
            let mut sq = [0u64; N];
            redc_finish_canon::<N, N2>(&mut sq, &t, &m);
            y = sub_mod_fixed_local(&sq, &two, &m);
            x = cross;
        } else {
            let mut t = sqr_fast::<N, N2>(&x);
            if USE_4WAY {
                redc_4way_unrolled::<N, N2>(&mut t, &m, inv4);
            } else {
                redc_2way_core::<N, N2>(&mut t, &m, mip2);
            }
            let mut sq = [0u64; N];
            redc_finish_canon::<N, N2>(&mut sq, &t, &m);
            x = sub_mod_fixed_local(&sq, &two, &m);
            y = cross;
        }
    }
    out_x.copy_from_slice(&x);
    out_y.copy_from_slice(&y);
    if has_at_t {
        out_at_t.copy_from_slice(&at_t);
    }
    (has_at_t, minus_at)
}
