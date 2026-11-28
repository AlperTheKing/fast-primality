//! Fixed-modulus fast and reference kernels for 64-bit GMP limbs.
//! GMP 6.3.0 exports four private routines used here: `__gmpn_redc_1`,
//! `__gmpn_redc_n`, `__gmpn_binvert`, and `__gmpn_binvert_itch`.
//! Their ABI must be rechecked when changing GMP versions. The remaining
//! limb operations belong to its public low-level interface.

use std::ffi::{CStr, c_char, c_int, c_long};
use std::sync::Once;

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq)]
pub enum Kernel {
    #[default]
    Neon,
    Ref,
}

pub(crate) fn check_gmp_abi() {
    unsafe extern "C" {
        static __gmp_version: *const c_char;
        static __gmp_bits_per_limb: c_int;
    }
    static CHECK: Once = Once::new();
    CHECK.call_once(|| {
        // GMP exports an immutable pointer to a static, NUL-terminated string.
        let version = unsafe { CStr::from_ptr(__gmp_version) };
        assert_eq!(version, c"6.3.0", "unsupported runtime GMP version");
        assert_eq!(
            unsafe { __gmp_bits_per_limb },
            64,
            "unsupported runtime GMP limb width"
        );
    });
}

/// The immutable modulus context selected for one decision.
pub struct Modulus(Implementation);

enum Implementation {
    Neon(neon_kernel::Modulus),
    Ref(Reference),
}

impl Modulus {
    pub fn new(n: &[u64]) -> Self {
        Self::with_kernel(n, Kernel::Neon)
    }

    pub fn with_kernel(n: &[u64], kernel: Kernel) -> Self {
        check_gmp_abi();
        Self(match kernel {
            Kernel::Neon => Implementation::Neon(neon_kernel::Modulus::new(n)),
            Kernel::Ref => Implementation::Ref(Reference::new(n)),
        })
    }

    pub fn limbs(&self) -> usize {
        match &self.0 {
            Implementation::Neon(m) => m.limbs(),
            Implementation::Ref(m) => m.limbs(),
        }
    }

    pub fn pow_limb(&self, b: u64, e: &[u64], out: &mut [u64]) {
        match &self.0 {
            Implementation::Neon(m) => m.pow_limb(b, e, out),
            Implementation::Ref(m) => m.pow_limb(b, e, out),
        }
    }

    /// The input is a canonical residue padded to exactly `limbs()` limbs.
    pub fn pow_wide(&self, base: &[u64], e: &[u64], out: &mut [u64]) {
        match &self.0 {
            Implementation::Neon(m) => m.pow_wide(base, e, out),
            Implementation::Ref(m) => m.pow_wide(base, e, out),
        }
    }
}

mod gmp {
    use super::c_long;

    unsafe extern "C" {
        pub fn __gmpn_mul_n(out: *mut u64, a: *const u64, b: *const u64, n: c_long);
        pub fn __gmpn_sqr(out: *mut u64, x: *const u64, n: c_long);
        pub fn __gmpn_mul_1(out: *mut u64, x: *const u64, n: c_long, b: u64) -> u64;
        pub fn __gmpn_submul_1(t: *mut u64, x: *const u64, n: c_long, q: u64) -> u64;
        pub fn __gmpn_sub_n(out: *mut u64, a: *const u64, b: *const u64, n: c_long) -> u64;
        pub fn __gmpn_cmp(a: *const u64, b: *const u64, n: c_long) -> i32;
        pub fn __gmpn_tdiv_qr(
            q: *mut u64,
            r: *mut u64,
            extra: c_long,
            a: *const u64,
            an: c_long,
            b: *const u64,
            bn: c_long,
        );
        pub fn __gmpn_redc_1(
            r: *mut u64,
            t: *mut u64,
            modulus: *const u64,
            n: c_long,
            inverse: u64,
        ) -> u64;
        pub fn __gmpn_redc_n(
            r: *mut u64,
            t: *mut u64,
            modulus: *const u64,
            n: c_long,
            inverse: *const u64,
        );
        pub fn __gmpn_binvert(r: *mut u64, a: *const u64, n: c_long, scratch: *mut u64);
        pub fn __gmpn_binvert_itch(n: c_long) -> c_long;
    }
}

// On arm64, the reference ladder ties around 52–56 limbs and redc_n wins
// at 60. See evidence/round2b1/kernel/crossover-prior.log.
const REDC_N_THRESHOLD: usize = 57;

enum Inverse {
    Low(u64),       // -1/N mod 2^64
    Full(Vec<u64>), //  1/N mod R, where R = 2^(64n)
}

struct Reference {
    modulus: Vec<u64>,
    inverse: Inverse,
    one_scaled: Vec<u64>,
    norm_shift: u32,
    norm_top_plus_one: u64,
}

impl Reference {
    /// `n` is odd and little-endian with at least two limbs and a nonzero top limb.
    fn new(n: &[u64]) -> Self {
        assert!(n.len() >= 2 && n[0] & 1 == 1 && n[n.len() - 1] != 0);
        let size = n.len() as c_long;
        let inverse = if n.len() < REDC_N_THRESHOLD {
            let mut inv = 1u64;
            for _ in 0..6 {
                inv = inv.wrapping_mul(2u64.wrapping_sub(n[0].wrapping_mul(inv)));
            }
            Inverse::Low(inv.wrapping_neg())
        } else {
            let mut inv = vec![0; n.len()];
            // SAFETY: the input and output are disjoint n-limb arrays, n[0] is
            // odd, and binvert_itch is the size of the separate scratch area.
            unsafe {
                let mut scratch = vec![0; gmp::__gmpn_binvert_itch(size) as usize];
                gmp::__gmpn_binvert(inv.as_mut_ptr(), n.as_ptr(), size, scratch.as_mut_ptr());
            }
            Inverse::Full(inv)
        };

        let mut radix = vec![0; n.len() + 1];
        radix[n.len()] = 1;
        let mut quotient = [0; 2];
        let mut one_scaled = vec![0; n.len()];
        // SAFETY: dividing n+1 limbs by n limbs needs two quotient limbs
        // and n remainder limbs. All buffers are disjoint.
        unsafe {
            gmp::__gmpn_tdiv_qr(
                quotient.as_mut_ptr(),
                one_scaled.as_mut_ptr(),
                0,
                radix.as_ptr(),
                size + 1,
                n.as_ptr(),
                size,
            );
        }

        let top = n[n.len() - 1];
        let norm_shift = top.leading_zeros();
        let norm_top = if norm_shift == 0 {
            top
        } else {
            (top << norm_shift) | (n[n.len() - 2] >> (64 - norm_shift))
        };
        Self {
            modulus: n.to_vec(),
            inverse,
            one_scaled,
            norm_shift,
            norm_top_plus_one: norm_top.wrapping_add(1),
        }
    }

    pub fn limbs(&self) -> usize {
        self.modulus.len()
    }

    // Input t < N*R has 2n limbs. Output is canonical and separate from t.
    #[inline]
    fn reduce(&self, out: &mut [u64], t: &mut [u64]) {
        let size = self.limbs() as c_long;
        let modulus = self.modulus.as_ptr();
        let result = out.as_mut_ptr();
        // SAFETY: all inputs and outputs have the sizes above. The only overlap
        // is the allowed in-place subtraction after redc_1.
        unsafe {
            match &self.inverse {
                Inverse::Low(inv) => {
                    let carry = gmp::__gmpn_redc_1(result, t.as_mut_ptr(), modulus, size, *inv);
                    if carry != 0 || gmp::__gmpn_cmp(result, modulus, size) >= 0 {
                        gmp::__gmpn_sub_n(result, result, modulus, size);
                    }
                }
                Inverse::Full(inv) => {
                    gmp::__gmpn_redc_n(result, t.as_mut_ptr(), modulus, size, inv.as_ptr());
                }
            }
        }
    }

    // Multiply a canonical residue by b. The product is smaller than 2^64*N.
    #[inline]
    fn mul_limb_mod(&self, x: &mut [u64], b: u64, t: &mut [u64]) {
        let n = self.limbs();
        let size = n as c_long;
        let modulus = self.modulus.as_ptr();
        // SAFETY: t has space for n+1 limbs. x and modulus have n limbs
        // each and all three buffers are disjoint.
        t[n] = unsafe { gmp::__gmpn_mul_1(t.as_mut_ptr(), x.as_ptr(), size, b) };

        // Normalize only the two leading product limbs used in the estimate.
        // The equally shifted divisor has high limb h >= 2^63. If A is the
        // leading two-limb numerator, floor(A/(h+1)) underestimates the true
        // quotient Q by at most two: A >= Q*h and Q < 2^64, so the
        // shortfall is at most ceil(Q/(h+1)) <= 2.
        let (hi, lo) = if self.norm_shift == 0 {
            (t[n], t[n - 1])
        } else {
            let s = self.norm_shift;
            (
                (t[n] << s) | (t[n - 1] >> (64 - s)),
                (t[n - 1] << s) | (t[n - 2] >> (64 - s)),
            )
        };
        let q = if self.norm_top_plus_one == 0 {
            hi
        } else {
            let numerator = (u128::from(hi) << 64) | u128::from(lo);
            (numerator / u128::from(self.norm_top_plus_one)) as u64
        };

        let product = t.as_mut_ptr();
        // SAFETY: submul_1 updates the low n limbs, returning the amount to
        // subtract from limb n. sub_n permits its first two operands to alias.
        unsafe {
            t[n] -= gmp::__gmpn_submul_1(product, modulus, size, q);
            while t[n] != 0 || gmp::__gmpn_cmp(product, modulus, size) >= 0 {
                t[n] -= gmp::__gmpn_sub_n(product, product, modulus, size);
            }
        }
        x.copy_from_slice(&t[..n]);
    }

    /// Compute the canonical residue `b^e mod n`. The positive little-endian
    /// exponent may have leading zero limbs. `out` has exactly `limbs()` limbs.
    pub fn pow_limb(&self, b: u64, e: &[u64], out: &mut [u64]) {
        self.ladder(e, out, |x, scratch| self.mul_limb_mod(x, b, scratch));
    }

    fn pow_wide(&self, base: &[u64], e: &[u64], out: &mut [u64]) {
        let n = self.limbs();
        assert_eq!(base.len(), n);
        assert!(
            base.iter().rev().lt(self.modulus.iter().rev()),
            "noncanonical base"
        );
        // Encode bR (mod N). All subsequent multiplies share the reductions
        // and squarings of the one-limb reference ladder.
        let mut encoded = vec![0; n];
        if let Some(top) = base.iter().rposition(|&v| v != 0) {
            let mut numerator = vec![0; n + top + 1];
            numerator[n..].copy_from_slice(&base[..=top]);
            let mut quotient = vec![0; top + 2];
            // SAFETY: numerator and divisor are normalized in length. The
            // disjoint quotient and remainder have nn-dn+1 and dn limbs.
            unsafe {
                gmp::__gmpn_tdiv_qr(
                    quotient.as_mut_ptr(),
                    encoded.as_mut_ptr(),
                    0,
                    numerator.as_ptr(),
                    numerator.len() as c_long,
                    self.modulus.as_ptr(),
                    n as c_long,
                );
            }
        }
        self.ladder(e, out, |x, scratch| {
            // SAFETY: the product of two distinct n-limb operands fits in
            // the disjoint 2n-limb scratch and is less than N*R.
            unsafe {
                gmp::__gmpn_mul_n(
                    scratch.as_mut_ptr(),
                    x.as_ptr(),
                    encoded.as_ptr(),
                    n as c_long,
                );
            }
            self.reduce(x, scratch);
        });
    }

    #[inline]
    fn ladder(&self, e: &[u64], out: &mut [u64], multiply: impl Fn(&mut [u64], &mut [u64])) {
        let n = self.limbs();
        assert_eq!(out.len(), n);
        let top = e.iter().rposition(|&v| v != 0).expect("positive exponent");
        let mut t = vec![0; 2 * n];
        out.copy_from_slice(&self.one_scaled);
        multiply(out, &mut t);
        let highest_bit = 63 - e[top].leading_zeros() as usize;
        for bit in (0..64 * top + highest_bit).rev() {
            // SAFETY: t is a separate 2n-limb buffer; out has n limbs.
            unsafe { gmp::__gmpn_sqr(t.as_mut_ptr(), out.as_ptr(), n as c_long) };
            self.reduce(out, &mut t);
            if e[bit / 64] & (1u64 << (bit % 64)) != 0 {
                multiply(out, &mut t);
            }
        }
        t[..n].copy_from_slice(out);
        t[n..].fill(0);
        self.reduce(out, &mut t);
    }
}
