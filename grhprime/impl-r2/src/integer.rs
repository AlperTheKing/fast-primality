//! Owning GMP integer. Native build assertions check the layout and limb size.
use std::{
    cmp::Ordering,
    ffi::{CString, c_char, c_int, c_void},
    mem::MaybeUninit,
    slice,
};

#[repr(C)]
struct Mpz {
    alloc: c_int,
    size: c_int,
    data: *mut u64,
}

unsafe extern "C" {
    fn __gmpz_init(x: *mut Mpz);
    fn __gmpz_clear(x: *mut Mpz);
    fn __gmpz_set_str(x: *mut Mpz, s: *const c_char, base: c_int) -> c_int;
    fn __gmpz_set_ui(x: *mut Mpz, n: u64);
    fn __gmpz_import(
        x: *mut Mpz,
        count: usize,
        order: c_int,
        size: usize,
        endian: c_int,
        nails: usize,
        data: *const c_void,
    );
    fn __gmpz_cmp(a: *const Mpz, b: *const Mpz) -> c_int;
    fn __gmpz_fdiv_ui(a: *const Mpz, b: u64) -> u64;
    fn __gmpz_perfect_square_p(a: *const Mpz) -> c_int;
    fn __gmpz_perfect_power_p(a: *const Mpz) -> c_int;
    fn __gmpz_mul_2exp(out: *mut Mpz, a: *const Mpz, shift: u64);
    fn __gmpz_add_ui(out: *mut Mpz, a: *const Mpz, b: u64);
    fn __gmpz_sub_ui(out: *mut Mpz, a: *const Mpz, b: u64);
    fn __gmpz_sub(out: *mut Mpz, a: *const Mpz, b: *const Mpz);
    fn __gmpz_add(out: *mut Mpz, a: *const Mpz, b: *const Mpz);
    fn __gmpz_gcd(out: *mut Mpz, a: *const Mpz, b: *const Mpz);
    fn __gmpz_invert(out: *mut Mpz, a: *const Mpz, n: *const Mpz) -> c_int;
    fn __gmpz_fdiv_q_ui(out: *mut Mpz, a: *const Mpz, b: u64) -> u64;
    fn __gmpz_fdiv_q_2exp(out: *mut Mpz, a: *const Mpz, shift: u64);
    fn __gmpz_jacobi(a: *const Mpz, n: *const Mpz) -> c_int;
    fn __gmpz_powm(out: *mut Mpz, a: *const Mpz, e: *const Mpz, n: *const Mpz);
    fn __gmpz_mul(out: *mut Mpz, a: *const Mpz, b: *const Mpz);
    fn __gmpz_mod(out: *mut Mpz, a: *const Mpz, n: *const Mpz);
    fn __gmpz_probab_prime_p(a: *const Mpz, reps: c_int) -> c_int;
    fn flint_cleanup();
    fn grh_flint_probable(n: *const Mpz) -> c_int;
    fn grh_prime_base_bound(n: *const Mpz, cutoff: *mut u64) -> c_int;
}

struct FlintThread;
impl Drop for FlintThread {
    fn drop(&mut self) {
        unsafe { flint_cleanup() };
    }
}

pub(crate) fn using_flint() {
    thread_local! { static GUARD: FlintThread = const { FlintThread }; }
    GUARD.with(|_| ());
}

pub struct Integer(Mpz);
// All native mutations require exclusive access or a fresh local result.
// GMP permits concurrent reads of a shared operand.
unsafe impl Send for Integer {}
unsafe impl Sync for Integer {}

impl Integer {
    fn new() -> Self {
        let mut x = MaybeUninit::uninit();
        unsafe {
            __gmpz_init(x.as_mut_ptr());
            Self(x.assume_init())
        }
    }

    pub fn parse(text: &str) -> Result<Self, String> {
        let input = text.trim();
        let (neg, digits) = if let Some(v) = input.strip_prefix('-') {
            (true, v)
        } else {
            (false, input.strip_prefix('+').unwrap_or(input))
        };
        let (base, digits) = digits
            .strip_prefix("0x")
            .or_else(|| digits.strip_prefix("0X"))
            .map_or((10, digits), |v| (16, v));
        if digits.is_empty()
            || !digits.bytes().all(|v| {
                if base == 16 {
                    v.is_ascii_hexdigit()
                } else {
                    v.is_ascii_digit()
                }
            })
        {
            return Err("expected a decimal integer or 0x-prefixed hexadecimal integer".into());
        }
        let s = CString::new(if neg {
            format!("-{digits}")
        } else {
            digits.to_owned()
        })
        .unwrap();
        let mut x = Self::new();
        if unsafe { __gmpz_set_str(&mut x.0, s.as_ptr(), base) } == 0 {
            Ok(x)
        } else {
            Err("invalid integer".into())
        }
    }

    pub fn from_u64(n: u64) -> Self {
        let mut x = Self::new();
        unsafe { __gmpz_set_ui(&mut x.0, n) };
        x
    }
    pub fn from_limbs(words: &[u64]) -> Self {
        let mut x = Self::new();
        unsafe { __gmpz_import(&mut x.0, words.len(), -1, 8, 0, 0, words.as_ptr().cast()) }
        x
    }
    /// Little-endian magnitude, with an empty slice for zero.
    pub fn limbs(&self) -> &[u64] {
        if self.0.size == 0 {
            return &[];
        }
        unsafe { slice::from_raw_parts(self.0.data, self.0.size.unsigned_abs() as usize) }
    }
    pub fn bits(&self) -> usize {
        self.limbs().last().map_or(0, |top| {
            self.limbs().len() * 64 - top.leading_zeros() as usize
        })
    }
    pub(crate) fn negative(&self) -> bool {
        self.0.size < 0
    }
    pub(crate) fn mod_word(&self, n: u64) -> u64 {
        unsafe { __gmpz_fdiv_ui(&self.0, n) }
    }
    pub(crate) fn is_square(&self) -> bool {
        unsafe { __gmpz_perfect_square_p(&self.0) != 0 }
    }
    pub(crate) fn is_perfect_power(&self) -> bool {
        unsafe { __gmpz_perfect_power_p(&self.0) != 0 }
    }
    pub(crate) fn discriminant(&self, shift: u64, offset: u64) -> Self {
        let mut x = Self::new();
        unsafe {
            __gmpz_mul_2exp(&mut x.0, &self.0, shift);
            let p = &raw mut x.0;
            __gmpz_add_ui(p, p, offset)
        }
        x
    }
    pub(crate) fn plus(&self, b: &Self) -> Self {
        let mut out = Self::new();
        unsafe { __gmpz_add(&mut out.0, &self.0, &b.0) };
        out
    }
    pub(crate) fn plus_word(&self, b: u64) -> Self {
        let mut out = Self::new();
        unsafe { __gmpz_add_ui(&mut out.0, &self.0, b) };
        out
    }
    pub(crate) fn times(&self, b: &Self) -> Self {
        let mut out = Self::new();
        unsafe { __gmpz_mul(&mut out.0, &self.0, &b.0) };
        out
    }
    pub(crate) fn gcd(&self, b: &Self) -> Self {
        let mut out = Self::new();
        unsafe { __gmpz_gcd(&mut out.0, &self.0, &b.0) };
        out
    }
    pub(crate) fn inverse_mod(&self, n: &Self) -> Option<Self> {
        let mut out = Self::new();
        let ok = unsafe { __gmpz_invert(&mut out.0, &self.0, &n.0) };
        (ok != 0).then_some(out)
    }
    pub(crate) fn div_word(&self, b: u64) -> Self {
        assert!(b != 0);
        let mut out = Self::new();
        unsafe { __gmpz_fdiv_q_ui(&mut out.0, &self.0, b) };
        out
    }
    pub(crate) fn minus_word(&self, b: u64) -> Self {
        let mut x = Self::new();
        unsafe { __gmpz_sub_ui(&mut x.0, &self.0, b) }
        x
    }
    pub(crate) fn minus(&self, b: &Self) -> Self {
        let mut x = Self::new();
        unsafe { __gmpz_sub(&mut x.0, &self.0, &b.0) }
        x
    }
    pub(crate) fn shift_right(&self, count: usize) -> Self {
        let mut x = Self::new();
        unsafe { __gmpz_fdiv_q_2exp(&mut x.0, &self.0, count as u64) }
        x
    }
    pub(crate) fn jacobi(&self, n: &Self) -> i32 {
        unsafe { __gmpz_jacobi(&self.0, &n.0) }
    }
    pub fn pow_mod(&self, e: &Self, n: &Self) -> Self {
        let mut x = Self::new();
        self.pow_mod_into(e, n, &mut x);
        x
    }
    pub(crate) fn pow_mod_into(&self, e: &Self, n: &Self, out: &mut Self) {
        assert!(n.0.size > 0 && !e.negative());
        unsafe { __gmpz_powm(&mut out.0, &self.0, &e.0, &n.0) }
    }
    pub(crate) fn mul_mod(&self, b: &Self, n: &Self) -> Self {
        let mut x = Self::new();
        unsafe {
            __gmpz_mul(&mut x.0, &self.0, &b.0);
            let p = &raw mut x.0;
            __gmpz_mod(p, p, &n.0)
        }
        x
    }
    /// Rigorous inclusive upper bound for (ln N)^2.
    /// Returns None below 3000 or when the proven cutoff exceeds a limb.
    pub fn grh_prime_base_bound(&self) -> Option<u64> {
        using_flint();
        let mut cutoff = 0;
        let ok = unsafe { grh_prime_base_bound(&self.0, &mut cutoff) };
        (ok != 0).then_some(cutoff)
    }
    pub(crate) fn gmp_test(&self, reps: i32) -> i32 {
        unsafe { __gmpz_probab_prime_p(&self.0, reps) }
    }
    pub(crate) fn flint_test(&self) -> bool {
        using_flint();
        unsafe { grh_flint_probable(&self.0) != 0 }
    }
}
impl Drop for Integer {
    fn drop(&mut self) {
        unsafe { __gmpz_clear(&mut self.0) }
    }
}
impl Ord for Integer {
    fn cmp(&self, other: &Self) -> Ordering {
        unsafe { __gmpz_cmp(&self.0, &other.0) }.cmp(&0)
    }
}
impl PartialOrd for Integer {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl PartialEq for Integer {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other).is_eq()
    }
}
impl Eq for Integer {}

#[cfg(test)]
mod bound_tests {
    use super::*;
    use crate::constants::*;

    unsafe extern "C" {
        fn __gmpz_mul_ui(out: *mut Mpz, a: *const Mpz, b: u64);
        fn __gmpz_cdiv_q(out: *mut Mpz, a: *const Mpz, b: *const Mpz);
    }

    // Multiply exact rational factors and round upward to units of 10^-16.
    fn rounded(factors: &[(u64, u64)]) -> u64 {
        let mut num = Integer::from_u64(10_u64.pow(16));
        let mut den = Integer::from_u64(1);
        for &(a, b) in factors {
            unsafe {
                let n = &raw mut num.0;
                let d = &raw mut den.0;
                __gmpz_mul_ui(n, n, a);
                __gmpz_mul_ui(d, d, b);
            }
        }
        let mut out = Integer::new();
        unsafe { __gmpz_cdiv_q(&mut out.0, &num.0, &den.0) };
        assert_eq!(out.limbs().len(), 1);
        out.limbs()[0]
    }

    #[test]
    fn six_bounds_rounded_up_from_exact_factors() {
        let (a, b) = (31, 1_000_000);
        assert_eq!(DELTA_FINAL, a as f64 / b as f64);
        let strong = (b + 3 * a, 4 * b);
        // For x=1/k, f(x)=(b-a+2a(k-1))/(k(b-a)).
        let f = |k| (b - a + 2 * a * (k - 1), k * (b - a));
        let check = |factors: &[(u64, u64)], digits: u64, public: f64| {
            assert_eq!(rounded(factors), digits);
            assert_eq!(public, digits as f64 / 1.0e16);
        };
        check(&[strong; 7], 610749012242, SHORT_STRONG_BOUND);
        check(
            &[f(4), f(16), f(16), f(16)],
            612169926379,
            SHORT_QUARTIC_BOUND,
        );
        check(&[f(4), f(64), f(64)], 615243506890, SHORT_OCTIC_BOUND);
        check(&[(1, 4); 7], 610351562500, WIDE_STRONG_BOUND);
        check(
            &[(1, 4), (1, 16), (1, 16), (1, 16)],
            610351562500,
            WIDE_QUARTIC_BOUND,
        );
        check(&[(1, 4), (1, 64), (1, 64)], 610351562500, WIDE_OCTIC_BOUND);
    }
}
