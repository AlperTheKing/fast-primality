//! High-speed modular exponentiation and Montgomery arithmetic kernel (`N >= 2` limbs, odd).
//!
//! Exposes:
//! - Round-1 one-limb-base exponentiation (`Modulus::new`, `limbs`, `pow_limb`), unchanged.
//! - Full-width-base sliding-window exponentiation (`Modulus::pow_wide`) on the same kernels.
//! - Zero-allocation Montgomery arithmetic, lazy double-length reduction, and quadratic extension
//!   helpers (`sqr_quadratic_small_c`, `mul_quadratic_small_c`) documented in `API.md`.

pub mod gmp;
mod medium;
mod mont;
mod multi;
mod quad;
mod small;
pub mod sme;
mod wide;

use crate::gmp::*;
use crate::small::cmp_slices;
use crate::sme::SmeModData;
use std::cmp::Ordering;
use std::sync::OnceLock;

pub use crate::mont::{MontScratch, DOUBLE_MAX_ADDENDS};

/// Precomputed Montgomery arithmetic context for a single odd modulus `N` (`>= 2` limbs).
///
/// Immutable after construction; implements `Send + Sync` so multiple threads can execute
/// independent exponentiations or Montgomery operations concurrently against the same `Modulus`
/// (each thread using its own `MontScratch`).
pub struct Modulus {
    /// Original odd modulus `N` (exact length `k >= 2`, top limb nonzero).
    pub(crate) n: Vec<u64>,
    /// Working odd modulus `M = scale * N` (`k` limbs) for `pow_limb`.
    /// Either normalized (`M[k-1] >= 2^63`, `shift1 == false`) or in the band
    /// `[B^k / 3, B^k / 2)` (`2^62 <= M[k-1] < 2^63`, `scale == 1`, `shift1 == true`).
    m: Vec<u64>,
    /// True iff `M = scale * N` with odd `scale >= 3`, requiring a single final `mod N` in `pow_limb`.
    pub(crate) scaled: bool,
    /// True iff `M[k-1]` has `leading_zeros() == 1` (the narrow band `B^k / 3 <= N < B^k / 2`).
    shift1: bool,
    /// `-M^(-1) mod B^4` (for `pow_limb`).
    inv4: [u64; 4],
    /// `+M^(-1) mod B^k` for `__gmpn_redc_n` (populated when `k >= WIDE_REDC_N_THRESHOLD`).
    pub(crate) ip: Vec<u64>,
    /// `B^k mod M` (Montgomery representation of `1` mod `M`), length `k`.
    pub(crate) r_mod_m: Vec<u64>,
    /// Upper-bound top normalized limb for `M`: `d1 = m_norm_hi.wrapping_add(1)`.
    d1: u64,
    /// Precomputed 2-by-1 reciprocal limb `floor((B^2 - 1) / d1) - B` for `M` when `d1 != 0`.
    v1: u64,

    // Direct mod-N Montgomery parameters (shared with M when `!scaled`):
    /// `-N^(-1) mod B^4`.
    pub(crate) n_inv4: [u64; 4],
    /// `+N^(-1) mod B^k` (populated only when `scaled && k >= WIDE_REDC_N_THRESHOLD`;
    /// otherwise `self.ip` is used directly).
    pub(crate) n_ip: Vec<u64>,
    /// `B^k mod N` (populated only when `scaled`; otherwise `self.r_mod_m` is used directly).
    pub(crate) r_mod_n: Vec<u64>,
    /// `B^(2k) mod N` (canonical `< N`, length `k`) for `to_mont` and `pow_wide`.
    pub(crate) r2_mod_n: Vec<u64>,
    /// Leading zero count of `N[k - 1]` (`0..=63`).
    pub(crate) n_lz: u32,
    /// Upper-bound top normalized limb for `N * 2^(n_lz)`: `n_d1 = n_norm_hi.wrapping_add(1)`.
    pub(crate) n_d1: u64,
    /// Precomputed 2-by-1 reciprocal limb for `N * 2^(n_lz)` when `n_d1 != 0`.
    pub(crate) n_v1: u64,
    /// Lazily initialized SME2 Toeplitz & padded-radix tables (`Send + Sync`).
    sme_cache: OnceLock<Box<SmeModData>>,
}

const _: fn() = || {
    fn assert_send_sync<T: Send + Sync>() {}
    assert_send_sync::<Modulus>();
};

#[inline]
fn modinv_u64(a: u64) -> u64 {
    debug_assert!(a & 1 == 1);
    let mut x = a;
    for _ in 0..5 {
        x = x.wrapping_mul(2u64.wrapping_sub(a.wrapping_mul(x)));
    }
    x
}

/// Compute `-m^(-1) mod 2^256` via Hensel lifting (zero-pads if `m.len() < 4`).
fn neg_modinv_4(m: &[u64]) -> [u64; 4] {
    let mut a = [0u64; 4];
    for i in 0..4.min(m.len()) {
        a[i] = m[i];
    }
    let mut y = [0u64; 4];
    y[0] = modinv_u64(a[0]);
    for _ in 0..2 {
        let mut p = [0u64; 4];
        for i in 0..4 {
            let mut c = 0u128;
            for j in 0..(4 - i) {
                let s = (p[i + j] as u128) + (a[i] as u128) * (y[j] as u128) + c;
                p[i + j] = s as u64;
                c = s >> 64;
            }
        }
        let mut d = [0u64; 4];
        let mut b = 0u64;
        for i in 0..4 {
            let lhs = if i == 0 { 2u64 } else { 0u64 };
            let (v1, b1) = lhs.overflowing_sub(p[i]);
            let (v2, b2) = v1.overflowing_sub(b);
            d[i] = v2;
            b = (b1 as u64) + (b2 as u64);
        }
        let mut yn = [0u64; 4];
        for i in 0..4 {
            let mut c = 0u128;
            for j in 0..(4 - i) {
                let s = (yn[i + j] as u128) + (y[i] as u128) * (d[j] as u128) + c;
                yn[i + j] = s as u64;
                c = s >> 64;
            }
        }
        y = yn;
    }
    let mut neg = [0u64; 4];
    let mut b = 0u64;
    for i in 0..4 {
        let (v1, b1) = 0u64.overflowing_sub(y[i]);
        let (v2, b2) = v1.overflowing_sub(b);
        neg[i] = v2;
        b = (b1 as u64) + (b2 as u64);
    }
    neg
}

fn compute_binvert(m: &[u64]) -> Vec<u64> {
    let k = m.len();
    let mut ip_vec = vec![0u64; k];
    unsafe {
        let itch = __gmpn_binvert_itch(k as mp_size_t) as usize;
        let mut scr = vec![0u64; itch + 2 * k + 16];
        __gmpn_binvert(
            ip_vec.as_mut_ptr(),
            m.as_ptr(),
            k as mp_size_t,
            scr.as_mut_ptr(),
        );
    }
    ip_vec
}

fn compute_b_pow_mod(exp_limbs: usize, m: &[u64]) -> Vec<u64> {
    let k = m.len();
    let mut num = vec![0u64; exp_limbs + 1];
    num[exp_limbs] = 1;
    let mut q_tmp = vec![0u64; exp_limbs - k + 2];
    let mut rem = vec![0u64; k];
    unsafe {
        __gmpn_tdiv_qr(
            q_tmp.as_mut_ptr(),
            rem.as_mut_ptr(),
            0,
            num.as_ptr(),
            (exp_limbs + 1) as mp_size_t,
            m.as_ptr(),
            k as mp_size_t,
        );
    }
    rem
}

impl Modulus {
    /// Create a precomputed context for odd modulus `n` (little-endian `u64` limbs,
    /// `n.len() >= 2`, `n[0] & 1 == 1`, `n[n.len() - 1] != 0`).
    pub fn new(n: &[u64]) -> Modulus {
        let k = n.len();
        assert!(k >= 2, "Modulus must have at least 2 limbs");
        assert!(n[0] & 1 == 1, "Modulus must be odd");
        assert!(n[k - 1] != 0, "Modulus top limb must be nonzero");

        // Determine odd scaling factor so working modulus M for pow_limb is either normalized
        // (top bit set) or in [B^k / 3, B^k / 2) (leading_zeros == 1).
        let (m, scaled, shift1) = if n[k - 1] >= (1u64 << 63) {
            (n.to_vec(), false, false)
        } else {
            let d2 = ((n[k - 1] as u128) << 64) | (n[k - 2] as u128);
            // d2 <= 2^127 - 1, so d2 + 1 <= 2^127 (cannot overflow u128).
            let c_est = (u128::MAX / (d2 + 1)) as u64;
            if c_est >= 3 {
                let scale = if (c_est & 1) == 1 { c_est } else { c_est - 1 };
                let mut m_vec = vec![0u64; k];
                let cy = unsafe {
                    __gmpn_mul_1(m_vec.as_mut_ptr(), n.as_ptr(), k as mp_size_t, scale)
                };
                debug_assert_eq!(cy, 0);
                debug_assert!(m_vec[k - 1] >= (1u64 << 63));
                debug_assert!(m_vec[0] & 1 == 1);
                (m_vec, true, false)
            } else {
                debug_assert_eq!(n[k - 1].leading_zeros(), 1);
                (n.to_vec(), false, true)
            }
        };

        let inv4 = neg_modinv_4(&m);

        let ip_thresh = medium::REDC_N_THRESHOLD.min(wide::WIDE_REDC_N_THRESHOLD);
        let ip = if k >= ip_thresh {
            compute_binvert(&m)
        } else {
            Vec::new()
        };

        let r_mod_m = compute_b_pow_mod(k, &m);

        let m_norm_hi = if !shift1 {
            m[k - 1]
        } else {
            (m[k - 1] << 1) | (m[k - 2] >> 63)
        };
        debug_assert!(m_norm_hi >= (1u64 << 63));
        let d1 = m_norm_hi.wrapping_add(1);
        let v1 = if d1 == 0 {
            0
        } else {
            unsafe { __gmpn_invert_limb(d1) }
        };

        // Direct mod-N Montgomery parameters for pow_wide and public Montgomery API.
        let r2_mod_n = compute_b_pow_mod(2 * k, n);
        let n_lz = n[k - 1].leading_zeros();
        let (n_inv4, n_ip, r_mod_n, n_d1, n_v1) = if !scaled {
            (inv4, Vec::new(), Vec::new(), d1, v1)
        } else {
            let n_inv4 = neg_modinv_4(n);
            let n_ip = if k >= wide::WIDE_REDC_N_THRESHOLD {
                compute_binvert(n)
            } else {
                Vec::new()
            };
            let r_mod_n = compute_b_pow_mod(k, n);
            let n_norm_hi = if n_lz == 0 {
                n[k - 1]
            } else {
                (n[k - 1] << n_lz) | (n[k - 2] >> (64 - n_lz))
            };
            debug_assert!(n_norm_hi >= (1u64 << 63));
            let n_d1 = n_norm_hi.wrapping_add(1);
            let n_v1 = if n_d1 == 0 {
                0
            } else {
                unsafe { __gmpn_invert_limb(n_d1) }
            };
            (n_inv4, n_ip, r_mod_n, n_d1, n_v1)
        };

        Modulus {
            n: n.to_vec(),
            m,
            scaled,
            shift1,
            inv4,
            ip,
            r_mod_m,
            d1,
            v1,
            n_inv4,
            n_ip,
            r_mod_n,
            r2_mod_n,
            n_lz,
            n_d1,
            n_v1,
            sme_cache: OnceLock::new(),
        }
    }

    #[inline]
    pub(crate) fn sme_data(&self) -> &SmeModData {
        self.sme_cache.get_or_init(|| SmeModData::build(self))
    }

    /// Number of 64-bit limbs in the modulus.
    #[inline]
    pub fn limbs(&self) -> usize {
        self.n.len()
    }

    /// Computes `out = b^e mod n` as a canonical residue in `[0, n)`.
    ///
    /// Preconditions: `e > 0` (little-endian `u64` limbs), `out.len() == self.limbs()`.
    pub fn pow_limb(&self, b: u64, e: &[u64], out: &mut [u64]) {
        let k = self.n.len();
        assert_eq!(out.len(), k, "out.len() must equal self.limbs()");

        // Strip leading zero limbs of e
        let mut elen = e.len();
        while elen > 0 && e[elen - 1] == 0 {
            elen -= 1;
        }
        assert!(elen > 0, "exponent e must be > 0");
        let e = &e[..elen];

        // Trivial bases and exponent 1 (since n has >= 2 limbs with nonzero top limb, n > u64::MAX >= b)
        if b == 0 {
            out.fill(0);
            return;
        }
        if b == 1 {
            out.fill(0);
            out[0] = 1;
            return;
        }
        if elen == 1 && e[0] == 1 {
            out.fill(0);
            out[0] = b;
            return;
        }

        if k <= 16 {
            small::pow_small_dispatch(
                &self.m,
                &self.r_mod_m,
                self.inv4,
                self.d1,
                self.v1,
                self.shift1,
                b,
                e,
                out,
            );
        } else {
            medium::pow_large_dispatch(
                &self.m,
                &self.r_mod_m,
                [self.inv4[0], self.inv4[1]],
                &self.ip,
                self.d1,
                self.v1,
                self.shift1,
                b,
                e,
                out,
            );
        }

        // If working modulus was scaled M = scale * N, reduce canonical residue mod M down to mod N.
        if self.scaled {
            let mut r_len = k;
            while r_len > 0 && out[r_len - 1] == 0 {
                r_len -= 1;
            }
            if r_len == k {
                let mut q_tmp = [0u64; 1];
                if k <= 32 {
                    let mut rem = [0u64; 32];
                    unsafe {
                        __gmpn_tdiv_qr(
                            q_tmp.as_mut_ptr(),
                            rem.as_mut_ptr(),
                            0,
                            out.as_ptr(),
                            k as mp_size_t,
                            self.n.as_ptr(),
                            k as mp_size_t,
                        );
                    }
                    out.copy_from_slice(&rem[..k]);
                } else {
                    let mut rem = vec![0u64; k];
                    unsafe {
                        __gmpn_tdiv_qr(
                            q_tmp.as_mut_ptr(),
                            rem.as_mut_ptr(),
                            0,
                            out.as_ptr(),
                            k as mp_size_t,
                            self.n.as_ptr(),
                            k as mp_size_t,
                        );
                    }
                    out.copy_from_slice(&rem);
                }
            }
        }
    }

    /// Computes `out = base^e mod n` as a canonical residue in `[0, n)`.
    ///
    /// Preconditions:
    /// - `base.len() == self.limbs()` and `base < n` (canonical residue in little-endian `u64` limbs)
    /// - `e > 0` (little-endian `u64` limbs; leading zero limbs are permitted)
    /// - `out.len() == self.limbs()`
    pub fn pow_wide(&self, base: &[u64], e: &[u64], out: &mut [u64]) {
        let k = self.n.len();
        assert_eq!(base.len(), k, "base.len() must equal self.limbs()");
        assert_eq!(out.len(), k, "out.len() must equal self.limbs()");
        assert!(
            cmp_slices(base, &self.n) == Ordering::Less,
            "base must be a canonical residue (< N)"
        );

        let mut elen = e.len();
        while elen > 0 && e[elen - 1] == 0 {
            elen -= 1;
        }
        assert!(elen > 0, "exponent e must be > 0");
        let e = &e[..elen];

        if elen == 1 && e[0] == 1 {
            out.copy_from_slice(base);
            return;
        }
        let hi_zero = base[1..].iter().all(|&w| w == 0);
        if hi_zero {
            if base[0] == 0 {
                out.fill(0);
                return;
            }
            if base[0] == 1 {
                out.fill(0);
                out[0] = 1;
                return;
            }
        }

        wide::pow_wide_dispatch(
            &self.n,
            &self.r2_mod_n,
            self.n_inv4,
            self.n_ip_slice(),
            base,
            e,
            out,
        );
    }
}
