//! Raw FFI bindings to libgmp 6.3.0.
//!
//! Public `mpn_*` symbols used in production kernel:
//! - `__gmpn_sqr`
//! - `__gmpn_mul_1`
//! - `__gmpn_submul_1`
//! - `__gmpn_sub_n`
//! - `__gmpn_tdiv_qr`
//! - `__gmpn_copyi`
//! - `__gmpn_cmp`
//!
//! Exported internal `mpn_*` symbols of libgmp 6.3.0 used in production kernel:
//! - `__gmpn_redc_1` (final Montgomery exit for k >= 17)
//! - `__gmpn_redc_2` (quadratic Montgomery reduction for 17 <= k < 60)
//! - `__gmpn_redc_n` (subquadratic Montgomery reduction for k >= 60)
//! - `__gmpn_binvert`, `__gmpn_binvert_itch` (n-limb 2-adic inverse for `__gmpn_redc_n`)
//! - `__gmpn_invert_limb` (precomputed 2-by-1 reciprocal limb in `Modulus::new`)
//!
//! Additional `mpz_*` / `mpn_*` symbols are bound for testing and benchmarking against `mpz_powm`.

#![allow(non_camel_case_types, dead_code)]

pub type mp_limb_t = u64;
pub type mp_size_t = isize;
pub type mp_ptr = *mut mp_limb_t;
pub type mp_srcptr = *const mp_limb_t;

#[repr(C)]
pub struct __mpz_struct {
    pub _mp_alloc: std::ffi::c_int,
    pub _mp_size: std::ffi::c_int,
    pub _mp_d: mp_ptr,
}

pub type mpz_t = [__mpz_struct; 1];

unsafe extern "C" {
    // Public mpn functions
    pub fn __gmpn_sqr(rp: mp_ptr, s1p: mp_srcptr, n: mp_size_t);
    pub fn __gmpn_mul_n(rp: mp_ptr, s1p: mp_srcptr, s2p: mp_srcptr, n: mp_size_t);
    pub fn __gmpn_mul(
        prodp: mp_ptr,
        s1p: mp_srcptr,
        s1n: mp_size_t,
        s2p: mp_srcptr,
        s2n: mp_size_t,
    ) -> mp_limb_t;
    pub fn __gmpn_mul_1(
        rp: mp_ptr,
        s1p: mp_srcptr,
        n: mp_size_t,
        s2limb: mp_limb_t,
    ) -> mp_limb_t;
    pub fn __gmpn_addmul_1(
        rp: mp_ptr,
        s1p: mp_srcptr,
        n: mp_size_t,
        s2limb: mp_limb_t,
    ) -> mp_limb_t;
    pub fn __gmpn_submul_1(
        rp: mp_ptr,
        s1p: mp_srcptr,
        n: mp_size_t,
        s2limb: mp_limb_t,
    ) -> mp_limb_t;
    pub fn __gmpn_add_n(rp: mp_ptr, s1p: mp_srcptr, s2p: mp_srcptr, n: mp_size_t) -> mp_limb_t;
    pub fn __gmpn_sub_n(rp: mp_ptr, s1p: mp_srcptr, s2p: mp_srcptr, n: mp_size_t) -> mp_limb_t;
    pub fn __gmpn_lshift(
        rp: mp_ptr,
        sp: mp_srcptr,
        n: mp_size_t,
        count: std::ffi::c_uint,
    ) -> mp_limb_t;
    pub fn __gmpn_rshift(
        rp: mp_ptr,
        sp: mp_srcptr,
        n: mp_size_t,
        count: std::ffi::c_uint,
    ) -> mp_limb_t;
    pub fn __gmpn_tdiv_qr(
        qp: mp_ptr,
        rp: mp_ptr,
        qxn: mp_size_t,
        np: mp_srcptr,
        nn: mp_size_t,
        dp: mp_srcptr,
        dn: mp_size_t,
    );
    pub fn __gmpn_copyi(rp: mp_ptr, sp: mp_srcptr, n: mp_size_t);
    pub fn __gmpn_zero(rp: mp_ptr, n: mp_size_t);
    pub fn __gmpn_cmp(s1p: mp_srcptr, s2p: mp_srcptr, n: mp_size_t) -> std::ffi::c_int;

    // Exported internal mpn symbols of libgmp 6.3.0
    pub fn __gmpn_sqr_basecase(rp: mp_ptr, up: mp_srcptr, n: mp_size_t);
    pub fn __gmpn_redc_1(
        rp: mp_ptr,
        up: mp_ptr,
        mp: mp_srcptr,
        n: mp_size_t,
        invm: mp_limb_t,
    ) -> mp_limb_t;
    pub fn __gmpn_redc_2(
        rp: mp_ptr,
        up: mp_ptr,
        mp: mp_srcptr,
        n: mp_size_t,
        mip: mp_srcptr,
    ) -> mp_limb_t;
    pub fn __gmpn_redc_n(
        rp: mp_ptr,
        up: mp_ptr,
        mp: mp_srcptr,
        n: mp_size_t,
        ip: mp_srcptr,
    );
    pub fn __gmpn_binvert(rp: mp_ptr, up: mp_srcptr, n: mp_size_t, scratch: mp_ptr);
    pub fn __gmpn_binvert_itch(n: mp_size_t) -> mp_size_t;
    pub fn __gmpn_invert_limb(d: mp_limb_t) -> mp_limb_t;

    // Public mpz functions (for tests and benchmarks)
    pub fn __gmpz_init(x: *mut __mpz_struct);
    pub fn __gmpz_clear(x: *mut __mpz_struct);
    pub fn __gmpz_set_ui(rop: *mut __mpz_struct, op: std::ffi::c_ulong);
    pub fn __gmpz_add(
        rop: *mut __mpz_struct,
        op1: *const __mpz_struct,
        op2: *const __mpz_struct,
    );
    pub fn __gmpz_sub(
        rop: *mut __mpz_struct,
        op1: *const __mpz_struct,
        op2: *const __mpz_struct,
    );
    pub fn __gmpz_mul(
        rop: *mut __mpz_struct,
        op1: *const __mpz_struct,
        op2: *const __mpz_struct,
    );
    pub fn __gmpz_mul_ui(
        rop: *mut __mpz_struct,
        op1: *const __mpz_struct,
        op2: std::ffi::c_ulong,
    );
    pub fn __gmpz_mul_2exp(
        rop: *mut __mpz_struct,
        op1: *const __mpz_struct,
        op2: std::ffi::c_ulong,
    );
    pub fn __gmpz_fdiv_r(
        r: *mut __mpz_struct,
        n: *const __mpz_struct,
        d: *const __mpz_struct,
    );
    pub fn __gmpz_neg(rop: *mut __mpz_struct, op: *const __mpz_struct);
    pub fn __gmpz_invert(
        rop: *mut __mpz_struct,
        op1: *const __mpz_struct,
        op2: *const __mpz_struct,
    ) -> std::ffi::c_int;
    pub fn __gmpz_cmp(op1: *const __mpz_struct, op2: *const __mpz_struct) -> std::ffi::c_int;
    pub fn __gmpz_import(
        rop: *mut __mpz_struct,
        count: usize,
        order: std::ffi::c_int,
        size: usize,
        endian: std::ffi::c_int,
        nails: usize,
        op: *const std::ffi::c_void,
    );
    pub fn __gmpz_export(
        rop: *mut std::ffi::c_void,
        countp: *mut usize,
        order: std::ffi::c_int,
        size: usize,
        endian: std::ffi::c_int,
        nails: usize,
        op: *const __mpz_struct,
    ) -> *mut std::ffi::c_void;
    pub fn __gmpz_powm(
        rop: *mut __mpz_struct,
        base: *const __mpz_struct,
        exp: *const __mpz_struct,
        modulus: *const __mpz_struct,
    );
}
