//! Independent GMP bindings for the reference side of the harness.
//! Written for this review; does not use the kernel crate's own `gmp` module.
#![allow(non_camel_case_types, dead_code)]

use std::ffi::{c_char, c_int, c_ulong, c_void, CString};

#[repr(C)]
pub struct MpzStruct {
    alloc: c_int,
    size: c_int,
    d: *mut u64,
}

unsafe extern "C" {
    fn __gmpz_init(x: *mut MpzStruct);
    fn __gmpz_clear(x: *mut MpzStruct);
    fn __gmpz_import(
        rop: *mut MpzStruct,
        count: usize,
        order: c_int,
        size: usize,
        endian: c_int,
        nails: usize,
        op: *const c_void,
    );
    fn __gmpz_powm(r: *mut MpzStruct, b: *const MpzStruct, e: *const MpzStruct, m: *const MpzStruct);
    fn __gmpz_set_ui(r: *mut MpzStruct, v: c_ulong);
    fn __gmpz_set(r: *mut MpzStruct, v: *const MpzStruct);
    fn __gmpz_mul(r: *mut MpzStruct, a: *const MpzStruct, b: *const MpzStruct);
    fn __gmpz_mul_ui(r: *mut MpzStruct, a: *const MpzStruct, b: c_ulong);
    fn __gmpz_add(r: *mut MpzStruct, a: *const MpzStruct, b: *const MpzStruct);
    fn __gmpz_sub(r: *mut MpzStruct, a: *const MpzStruct, b: *const MpzStruct);
    fn __gmpz_add_ui(r: *mut MpzStruct, a: *const MpzStruct, b: c_ulong);
    fn __gmpz_sub_ui(r: *mut MpzStruct, a: *const MpzStruct, b: c_ulong);
    fn __gmpz_mod(r: *mut MpzStruct, a: *const MpzStruct, m: *const MpzStruct);
    fn __gmpz_tdiv_q_2exp(r: *mut MpzStruct, a: *const MpzStruct, bits: c_ulong);
    fn __gmpz_mul_2exp(r: *mut MpzStruct, a: *const MpzStruct, bits: c_ulong);
    fn __gmpz_cmp(a: *const MpzStruct, b: *const MpzStruct) -> c_int;
    fn __gmpz_cmp_ui(a: *const MpzStruct, b: c_ulong) -> c_int;
    fn __gmpz_sizeinbase(a: *const MpzStruct, base: c_int) -> usize;
    fn __gmpz_jacobi(a: *const MpzStruct, b: *const MpzStruct) -> c_int;
    fn __gmpz_nextprime(r: *mut MpzStruct, a: *const MpzStruct);
    fn __gmpz_invert(r: *mut MpzStruct, a: *const MpzStruct, m: *const MpzStruct) -> c_int;
    fn __gmpz_probab_prime_p(a: *const MpzStruct, reps: c_int) -> c_int;
    fn __gmpz_set_str(r: *mut MpzStruct, s: *const c_char, base: c_int) -> c_int;
    fn __gmpz_tdiv_ui(a: *const MpzStruct, d: c_ulong) -> c_ulong;
    fn __gmpz_scan1(a: *const MpzStruct, start: c_ulong) -> c_ulong;
}

pub struct Mpz(MpzStruct);

unsafe impl Send for Mpz {}

impl Mpz {
    pub fn new() -> Mpz {
        let mut z = MpzStruct { alloc: 0, size: 0, d: std::ptr::null_mut() };
        unsafe { __gmpz_init(&mut z) };
        Mpz(z)
    }
    pub fn from_limbs(l: &[u64]) -> Mpz {
        let mut z = Mpz::new();
        z.set_limbs(l);
        z
    }
    pub fn from_u64(v: u64) -> Mpz {
        let mut z = Mpz::new();
        z.set_u64(v);
        z
    }
    pub fn from_hex(s: &str) -> Mpz {
        let t = s.trim();
        let t = t.strip_prefix("0x").or_else(|| t.strip_prefix("0X")).unwrap_or(t);
        let c = CString::new(t).unwrap();
        let mut z = Mpz::new();
        let rc = unsafe { __gmpz_set_str(&mut z.0, c.as_ptr(), 16) };
        assert_eq!(rc, 0, "bad hex string");
        z
    }
    #[inline]
    pub fn raw(&self) -> *const MpzStruct {
        &self.0
    }
    #[inline]
    pub fn raw_mut(&mut self) -> *mut MpzStruct {
        &mut self.0
    }
    pub fn set_limbs(&mut self, l: &[u64]) {
        unsafe { __gmpz_import(&mut self.0, l.len(), -1, 8, 0, 0, l.as_ptr() as *const c_void) };
    }
    pub fn set_u64(&mut self, v: u64) {
        unsafe { __gmpz_set_ui(&mut self.0, v as c_ulong) };
    }
    pub fn set(&mut self, o: &Mpz) {
        unsafe { __gmpz_set(&mut self.0, o.raw()) };
    }
    pub fn is_neg(&self) -> bool {
        self.0.size < 0
    }
    pub fn nlimbs(&self) -> usize {
        self.0.size.unsigned_abs() as usize
    }
    pub fn limbs(&self) -> &[u64] {
        let n = self.nlimbs();
        if n == 0 {
            &[]
        } else {
            unsafe { std::slice::from_raw_parts(self.0.d, n) }
        }
    }
    /// Zero-padded little-endian limbs; panics if it does not fit.
    pub fn write_limbs(&self, out: &mut [u64]) {
        assert!(!self.is_neg());
        let l = self.limbs();
        assert!(l.len() <= out.len(), "value does not fit");
        out[..l.len()].copy_from_slice(l);
        for x in &mut out[l.len()..] {
            *x = 0;
        }
    }
    pub fn to_limbs(&self, k: usize) -> Vec<u64> {
        let mut v = vec![0u64; k];
        self.write_limbs(&mut v);
        v
    }
    pub fn bits(&self) -> usize {
        if self.0.size == 0 {
            0
        } else {
            unsafe { __gmpz_sizeinbase(&self.0, 2) }
        }
    }
    pub fn cmp(&self, o: &Mpz) -> std::cmp::Ordering {
        let c = unsafe { __gmpz_cmp(self.raw(), o.raw()) };
        c.cmp(&0)
    }
    pub fn cmp_u64(&self, v: u64) -> std::cmp::Ordering {
        let c = unsafe { __gmpz_cmp_ui(self.raw(), v as c_ulong) };
        c.cmp(&0)
    }
    pub fn to_hex(&self) -> String {
        let l = self.limbs();
        if l.is_empty() {
            return "0x0".to_string();
        }
        let mut s = format!("0x{:x}", l[l.len() - 1]);
        for i in (0..l.len() - 1).rev() {
            s.push_str(&format!("{:016x}", l[i]));
        }
        s
    }
}

impl Drop for Mpz {
    fn drop(&mut self) {
        unsafe { __gmpz_clear(&mut self.0) };
    }
}

impl Clone for Mpz {
    fn clone(&self) -> Mpz {
        let mut z = Mpz::new();
        z.set(self);
        z
    }
}

pub fn powm(r: &mut Mpz, b: &Mpz, e: &Mpz, m: &Mpz) {
    unsafe { __gmpz_powm(r.raw_mut(), b.raw(), e.raw(), m.raw()) };
}
pub fn mul(r: &mut Mpz, a: &Mpz, b: &Mpz) {
    unsafe { __gmpz_mul(r.raw_mut(), a.raw(), b.raw()) };
}
pub fn mul_u64(r: &mut Mpz, a: &Mpz, b: u64) {
    unsafe { __gmpz_mul_ui(r.raw_mut(), a.raw(), b as c_ulong) };
}
pub fn add(r: &mut Mpz, a: &Mpz, b: &Mpz) {
    unsafe { __gmpz_add(r.raw_mut(), a.raw(), b.raw()) };
}
pub fn sub(r: &mut Mpz, a: &Mpz, b: &Mpz) {
    unsafe { __gmpz_sub(r.raw_mut(), a.raw(), b.raw()) };
}
pub fn add_u64(r: &mut Mpz, a: &Mpz, b: u64) {
    unsafe { __gmpz_add_ui(r.raw_mut(), a.raw(), b as c_ulong) };
}
pub fn sub_u64(r: &mut Mpz, a: &Mpz, b: u64) {
    unsafe { __gmpz_sub_ui(r.raw_mut(), a.raw(), b as c_ulong) };
}
/// Non-negative remainder.
pub fn modulo(r: &mut Mpz, a: &Mpz, m: &Mpz) {
    unsafe { __gmpz_mod(r.raw_mut(), a.raw(), m.raw()) };
}
pub fn shr(r: &mut Mpz, a: &Mpz, bits: u64) {
    unsafe { __gmpz_tdiv_q_2exp(r.raw_mut(), a.raw(), bits as c_ulong) };
}
pub fn shl(r: &mut Mpz, a: &Mpz, bits: u64) {
    unsafe { __gmpz_mul_2exp(r.raw_mut(), a.raw(), bits as c_ulong) };
}
pub fn jacobi(a: &Mpz, n: &Mpz) -> i32 {
    unsafe { __gmpz_jacobi(a.raw(), n.raw()) as i32 }
}
pub fn nextprime(r: &mut Mpz, a: &Mpz) {
    unsafe { __gmpz_nextprime(r.raw_mut(), a.raw()) };
}
pub fn invert(r: &mut Mpz, a: &Mpz, m: &Mpz) -> bool {
    unsafe { __gmpz_invert(r.raw_mut(), a.raw(), m.raw()) != 0 }
}
pub fn probab_prime(a: &Mpz, reps: i32) -> i32 {
    unsafe { __gmpz_probab_prime_p(a.raw(), reps as c_int) as i32 }
}
pub fn tdiv_u64(a: &Mpz, d: u64) -> u64 {
    unsafe { __gmpz_tdiv_ui(a.raw(), d as c_ulong) as u64 }
}
pub fn scan1(a: &Mpz, start: u64) -> u64 {
    unsafe { __gmpz_scan1(a.raw(), start as c_ulong) as u64 }
}
