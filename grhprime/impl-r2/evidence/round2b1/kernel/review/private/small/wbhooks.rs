//! White-box review hooks (not kernel code). Child module of the crate root, so the private
//! fields of `Modulus` and the private precomputation functions are reachable without editing
//! the kernel source.

pub mod ffi;
pub mod generate;

use crate::Modulus;

pub struct Fields<'a> {
    pub n: &'a [u64],
    pub m: &'a [u64],
    pub scaled: bool,
    pub shift1: bool,
    pub inv4: [u64; 4],
    pub r_mod_m: &'a [u64],
    pub d1: u64,
    pub v1: u64,
}

pub fn fields(md: &Modulus) -> Fields<'_> {
    Fields {
        n: &md.n,
        m: &md.m,
        scaled: md.scaled,
        shift1: md.shift1,
        inv4: md.inv4,
        r_mod_m: &md.r_mod_m,
        d1: md.d1,
        v1: md.v1,
    }
}

/// The private Hensel inverse of lib.rs, unchanged.
pub fn neg_modinv_4(m: &[u64]) -> [u64; 4] {
    crate::neg_modinv_4(m)
}

pub use crate::small::wbsmall;
