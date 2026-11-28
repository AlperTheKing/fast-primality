//! Black-box access to the verbatim kernel copy (../crate): only the public API is used.

use grhprime::Modulus;

#[path = "generate.rs"]
pub mod generate;

#[unsafe(no_mangle)]
pub unsafe extern "C" fn bb_mod_new(k: usize, n: *const u64) -> *mut Modulus {
    let n = unsafe { std::slice::from_raw_parts(n, k) };
    Box::into_raw(Box::new(Modulus::new(n)))
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn bb_mod_free(p: *mut Modulus) {
    drop(unsafe { Box::from_raw(p) });
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn bb_mod_pow(p: *const Modulus, b: u64, e: *const u64, elen: usize, out: *mut u64) {
    let md = unsafe { &*p };
    let k = md.limbs();
    let e = unsafe { std::slice::from_raw_parts(e, elen) };
    let out = unsafe { std::slice::from_raw_parts_mut(out, k) };
    md.pow_limb(b, e, out);
}
