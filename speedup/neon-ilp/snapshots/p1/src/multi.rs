//! Multi-stream (SME2 + scalar) Montgomery arithmetic and modular exponentiation:
//! - P1: `pow_limb_multi`, `mont_sqr_multi`, `mont_mul_multi` (`1 <= S <= 8`)
//! - P2: `pow_wide_multi` (`1 <= S <= 8`)
//!
//! Dispatches between:
//! - SME2 Engine A (8-stream SoA double-buffered Short-Product REDC + 4-chunk bitwise carry +
//!   1-pass lazy-carry + complementary-paired 8-tile Mapping-B)
//! - SME2 Engine B (AoS-native 1..3-stream zero-wasted-lane Mapping-B Short-Product REDC)
//! - `r2` fixed-size 4-way unrolled / GMP path below SME2 thresholds and on non-SME hosts.

use crate::mont::MontScratch;
use crate::small::{cmp_slices, exp_bit_len};
use crate::sme::sme2_available;
use crate::Modulus;
use std::cmp::Ordering;

/// Minimum limb count for SME2 `pow_limb_multi` by stream count `S` (tuned from measured crossovers).
#[inline(always)]
fn sme_pow_limb_threshold(s: usize) -> usize {
    match s {
        1 => 36, // Engine B beats r2_powL from k >= 36 (1.78x at k=48, 3.46x at k=256)
        2 => 36, // Beats r2_powL from k >= 36 (at k=32 r2_powL is 4.41M vs 4.67M)
        3 => 25, // Engine A beats r2_powL from k >= 25 (1.48x at k=32, 3.35x at k=128)
        4 => 20, // Engine A beats r2_powL from k >= 20
        5 => 20,
        6 => 17,
        _ => 16, // S=7, 8: Engine A beats r2_powL starting at k = 16 (1024 bits!)
    }
}

/// Minimum limb count for SME2 `pow_wide_multi` by stream count `S`.
#[inline(always)]
fn sme_pow_wide_threshold(s: usize) -> usize {
    match s {
        1 => 32, // Engine B matches/beats r2_powW from k >= 32 (1.78x at k=48, 3.36x at k=256)
        2 => 32, // Engine A beats r2_powW at k = 32 (4.66M vs 5.16M)
        3 => 24, // Engine A beats r2_powW at k = 24 (1.96M vs 2.09M)
        4 => 20,
        5 => 18,
        _ => 16, // S=6..8: Engine A beats r2_powW starting at k = 16 (560k vs 704k!)
    }
}

/// Minimum limb count for single-call SME2 `mont_sqr_multi` / `mont_mul_multi`
/// (amortizing ~270 cyc smstart/smstop + SoA packing).
#[inline(always)]
fn sme_single_op_threshold(s: usize) -> usize {
    match s {
        1 => usize::MAX, // single call S=1 stays on scalar/GMP
        2 => 48,
        3 => 32,
        4 => 28,
        _ => 24, // S=5..8: beats r2 starting at k = 24 (774 vs 1156 cyc/str at S=8!)
    }
}

impl Modulus {
    /// Multi-stream one-limb-base modular exponentiation:
    /// `outs[s] = bases[s]^e mod N` for `s in 0..S`, canonical in `[0, N)`, plain representation.
    ///
    /// Preconditions: `1 <= S <= 8`, `e > 0` (leading zero limbs allowed), `outs[s].len() == self.limbs()`.
    pub fn pow_limb_multi<const S: usize>(
        &self,
        bases: &[u64; S],
        e: &[u64],
        outs: &mut [&mut [u64]; S],
    ) {
        assert!(S >= 1 && S <= 8, "pow_limb_multi requires 1 <= S <= 8");
        let k = self.n.len();
        for s in 0..S {
            assert_eq!(outs[s].len(), k, "outs[{s}].len() must equal self.limbs()");
        }
        let mut elen = e.len();
        while elen > 0 && e[elen - 1] == 0 {
            elen -= 1;
        }
        assert!(elen > 0, "exponent e must be > 0");
        let e = &e[..elen];

        if elen == 1 && e[0] == 1 {
            for s in 0..S {
                outs[s].fill(0);
                outs[s][0] = bases[s];
            }
            return;
        }

        // Dispatch to SME2 when available and above tuned size/stream threshold
        #[cfg(has_sme2_asm)]
        if sme2_available() && k >= sme_pow_limb_threshold(S) && exp_bit_len(e) >= 4 {
            crate::sme::pow_limb_multi_sme(self, bases, e, outs);
            return;
        }

        // Scalar/GMP path (below SME threshold or on non-SME hosts)
        for s in 0..S {
            self.pow_limb(bases[s], e, outs[s]);
        }
    }

    /// Multi-stream full-width-base modular exponentiation:
    /// `outs[s] = bases[s]^e mod N` for `s in 0..S`, canonical in `[0, N)`, plain representation.
    ///
    /// Preconditions: `1 <= S <= 8`, `bases[s].len() == self.limbs()`, `bases[s] < N`,
    /// `e > 0` (leading zero limbs allowed), `outs[s].len() == self.limbs()`.
    pub fn pow_wide_multi<const S: usize>(
        &self,
        bases: &[&[u64]; S],
        e: &[u64],
        outs: &mut [&mut [u64]; S],
    ) {
        assert!(S >= 1 && S <= 8, "pow_wide_multi requires 1 <= S <= 8");
        let k = self.n.len();
        for s in 0..S {
            assert_eq!(bases[s].len(), k, "bases[{s}].len() must equal self.limbs()");
            assert_eq!(outs[s].len(), k, "outs[{s}].len() must equal self.limbs()");
            assert!(
                cmp_slices(bases[s], &self.n) == Ordering::Less,
                "bases[{s}] must be canonical (< N)"
            );
        }
        let mut elen = e.len();
        while elen > 0 && e[elen - 1] == 0 {
            elen -= 1;
        }
        assert!(elen > 0, "exponent e must be > 0");
        let e = &e[..elen];

        if elen == 1 && e[0] == 1 {
            for s in 0..S {
                outs[s].copy_from_slice(bases[s]);
            }
            return;
        }

        #[cfg(has_sme2_asm)]
        if sme2_available() && k >= sme_pow_wide_threshold(S) && exp_bit_len(e) >= 4 {
            crate::sme::pow_wide_multi_sme(self, bases, e, outs);
            return;
        }

        for s in 0..S {
            self.pow_wide(bases[s], e, outs[s]);
        }
    }

    /// Multi-stream in-place canonical Montgomery squaring:
    /// `x[s] = (x[s]^2 * B^(-k)) mod N` for `s in 0..S` (`1 <= S <= 8`).
    /// Zero heap allocation per call.
    pub fn mont_sqr_multi<const S: usize>(
        &self,
        x: &mut [&mut [u64]; S],
        scratch: &mut MontScratch,
    ) {
        assert!(S >= 1 && S <= 8, "mont_sqr_multi requires 1 <= S <= 8");
        let k = self.n.len();
        // Checked in release builds too: the kernels write through raw pointers sized by `k`.
        assert!(scratch.limbs() >= k, "scratch.limbs() must be at least self.limbs()");
        for s in 0..S {
            assert_eq!(x[s].len(), k, "x[{s}].len() must equal self.limbs()");
        }

        #[cfg(has_sme2_asm)]
        if sme2_available() && (k & 3) == 0 && k >= sme_single_op_threshold(S) {
            if let Some(sme_scr) = scratch.sme_scratch_mut() {
                crate::sme::mont_sqr_multi_sme(self, x, sme_scr);
                return;
            }
        }

        for s in 0..S {
            self.mont_sqr_in_place(x[s], scratch);
        }
    }

    /// Multi-stream in-place canonical Montgomery multiplication:
    /// `x[s] = (x[s] * y[s] * B^(-k)) mod N` for `s in 0..S` (`1 <= S <= 8`).
    /// Zero heap allocation per call.
    pub fn mont_mul_multi<const S: usize>(
        &self,
        x: &mut [&mut [u64]; S],
        y: &[&[u64]; S],
        scratch: &mut MontScratch,
    ) {
        assert!(S >= 1 && S <= 8, "mont_mul_multi requires 1 <= S <= 8");
        let k = self.n.len();
        // Checked in release builds too: the kernels write through raw pointers sized by `k`.
        assert!(scratch.limbs() >= k, "scratch.limbs() must be at least self.limbs()");
        for s in 0..S {
            assert_eq!(x[s].len(), k, "x[{s}].len() must equal self.limbs()");
            assert_eq!(y[s].len(), k, "y[{s}].len() must equal self.limbs()");
        }

        #[cfg(has_sme2_asm)]
        if sme2_available() && (k & 3) == 0 && k >= sme_single_op_threshold(S) {
            if let Some(sme_scr) = scratch.sme_scratch_mut() {
                crate::sme::mont_mul_multi_sme(self, x, y, sme_scr);
                return;
            }
        }

        for s in 0..S {
            self.mont_mul_assign(x[s], y[s], scratch);
        }
    }
}
