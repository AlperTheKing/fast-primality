//! C ABI entry points for the Python checker (ctypes). Review code, not kernel code.
//! Every routine is called on an explicit input, or in bulk on generated inputs (`wb_batch`).

use super::fields;
use super::generate::*;
use crate::Modulus;
use crate::small::wbsmall;

unsafe fn sl<'a>(p: *const u64, n: usize) -> &'a [u64] {
    unsafe { std::slice::from_raw_parts(p, n) }
}
unsafe fn slm<'a>(p: *mut u64, n: usize) -> &'a mut [u64] {
    unsafe { std::slice::from_raw_parts_mut(p, n) }
}

/// Modulus::new(n) and its private fields: out = [scaled, shift1, d1, v1, inv4[4], M[k], R[k]].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wb_modulus(k: usize, n: *const u64, out: *mut u64) {
    let n = unsafe { sl(n, k) };
    let md = Modulus::new(n);
    let f = fields(&md);
    let o = unsafe { slm(out, 8 + 2 * k) };
    o[0] = f.scaled as u64;
    o[1] = f.shift1 as u64;
    o[2] = f.d1;
    o[3] = f.v1;
    o[4..8].copy_from_slice(&f.inv4);
    o[8..8 + k].copy_from_slice(f.m);
    o[8 + k..8 + 2 * k].copy_from_slice(f.r_mod_m);
}

/// neg_modinv_4 on an explicit m (any length >= 1, odd m[0]).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wb_neg_modinv_4(k: usize, m: *const u64, out: *mut u64) {
    let m = unsafe { sl(m, k) };
    let r = super::neg_modinv_4(m);
    unsafe { slm(out, 4) }.copy_from_slice(&r);
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn wb_sqr(k: usize, x: *const u64, t: *mut u64) {
    wbsmall::sqr(unsafe { sl(x, k) }, unsafe { slm(t, 2 * k) });
}

/// kind 2: redc_2way_core (mip2 = inv4[0..2]); kind 4: redc_4way_unrolled; then redc_finish.
/// t (2k) is replaced by the core's output, x (k) receives redc_finish.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wb_redc(
    kind: u32,
    k: usize,
    m: *const u64,
    inv4: *const u64,
    t: *mut u64,
    x: *mut u64,
) {
    let m = unsafe { sl(m, k) };
    let inv = unsafe { sl(inv4, 4) };
    let t = unsafe { slm(t, 2 * k) };
    if kind == 4 {
        wbsmall::redc4core(t, m, [inv[0], inv[1], inv[2], inv[3]]);
    } else {
        wbsmall::redc2core(t, m, [inv[0], inv[1]]);
    }
    wbsmall::fin(unsafe { slm(x, k) }, t, m);
}

/// mul1_fixed::<k, shift1> in place on x.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wb_mul1(
    shift1: u32,
    k: usize,
    x: *mut u64,
    b: u64,
    m: *const u64,
    d1: u64,
    v1: u64,
    m_hi: u64,
) {
    wbsmall::mul1(shift1 != 0, unsafe { slm(x, k) }, b, unsafe { sl(m, k) }, d1, v1, m_hi);
}

/// Direct call of pow_k_bin / pow_k_win (win != 0), output mod the working modulus M.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wb_kernel(
    win: u32,
    shift1: u32,
    k: usize,
    m: *const u64,
    r: *const u64,
    inv4: *const u64,
    d1: u64,
    v1: u64,
    b: u64,
    e: *const u64,
    elen: usize,
    out: *mut u64,
) {
    let inv = unsafe { sl(inv4, 4) };
    wbsmall::kernel(
        win != 0,
        shift1 != 0,
        unsafe { sl(m, k) },
        unsafe { sl(r, k) },
        [inv[0], inv[1], inv[2], inv[3]],
        d1,
        v1,
        b,
        unsafe { sl(e, elen) },
        unsafe { slm(out, k) },
    );
}

/// Public API: Modulus::new(n).pow_limb(b, e, out).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wb_pow_limb(
    k: usize,
    n: *const u64,
    b: u64,
    e: *const u64,
    elen: usize,
    out: *mut u64,
) {
    let md = Modulus::new(unsafe { sl(n, k) });
    md.pow_limb(b, unsafe { sl(e, elen) }, unsafe { slm(out, k) });
}

/// Handle-based API for many calls on one modulus.
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wb_mod_new(k: usize, n: *const u64) -> *mut Modulus {
    Box::into_raw(Box::new(Modulus::new(unsafe { sl(n, k) })))
}
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wb_mod_free(p: *mut Modulus) {
    drop(unsafe { Box::from_raw(p) });
}
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wb_mod_pow(
    p: *const Modulus,
    b: u64,
    e: *const u64,
    elen: usize,
    out: *mut u64,
) {
    let md = unsafe { &*p };
    let k = md.limbs();
    md.pow_limb(b, unsafe { sl(e, elen) }, unsafe { slm(out, k) });
}

/// build_small_base_window(b): out = [w, tab[0..32]].
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wb_window(b: u64, out: *mut u64) {
    let (w, tab) = wbsmall::window(b);
    let o = unsafe { slm(out, 33) };
    o[0] = w as u64;
    o[1..33].copy_from_slice(&tab);
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn wb_exp_bit_len(e: *const u64, elen: usize) -> u64 {
    crate::small::exp_bit_len(unsafe { sl(e, elen) }) as u64
}

#[unsafe(no_mangle)]
pub unsafe extern "C" fn wb_get_bit(e: *const u64, elen: usize, idx: usize) -> u64 {
    crate::small::get_bit(unsafe { sl(e, elen) }, idx)
}

pub const TAG_MOD: u64 = 0x4D4F_4442_4C4B_0001;

pub const R_SQR: u32 = 1;
pub const R_REDC2: u32 = 2;
pub const R_REDC4: u32 = 3;
pub const R_MUL1N: u32 = 4;
pub const R_MUL1S: u32 = 5;
pub const R_POW: u32 = 6;

struct Out<'a> {
    buf: &'a mut [u64],
    pos: usize,
}
impl Out<'_> {
    fn push(&mut self, v: u64) {
        self.buf[self.pos] = v;
        self.pos += 1;
    }
    fn put(&mut self, v: &[u64]) {
        self.buf[self.pos..self.pos + v.len()].copy_from_slice(v);
        self.pos += v.len();
    }
}

fn pick_class(rng: &mut Rng, routine: u32) -> MClass {
    match routine {
        R_MUL1N => {
            if rng.below(2) == 0 {
                MClass::Norm
            } else {
                MClass::Scaled
            }
        }
        R_MUL1S => MClass::Band,
        _ => match rng.below(3) {
            0 => MClass::Norm,
            1 => MClass::Band,
            _ => MClass::Scaled,
        },
    }
}

/// Bulk run: `count` calls of `routine` at size k on generated extreme inputs.
/// Layout (u64 words): per modulus block
///   [TAG_MOD, k, scaled, shift1, d1, v1, inv4[4], N[k], M[k], R[k], ncalls]
/// followed by ncalls fixed-size call records:
///   SQR:   x[k] t[2k]
///   REDC*: T[2k] core[2k] x[k]
///   MUL1*: b xin[k] xout[k]
///   POW:   mode b elen e[elen] out[k]   (mode 0 = bin, 1 = win, 2 = pow_limb; elen <= 3k+4)
/// Returns the number of words written (the buffer must hold count * (8k + 40) + 4096 words).
#[unsafe(no_mangle)]
pub unsafe extern "C" fn wb_batch(
    routine: u32,
    k: usize,
    count: u64,
    seed: u64,
    buf: *mut u64,
    cap: usize,
) -> u64 {
    let buf = unsafe { slm(buf, cap) };
    let mut o = Out { buf, pos: 0 };
    let mut rng = Rng::new(seed ^ ((routine as u64) << 56) ^ ((k as u64) << 48));
    let mut n = vec![0u64; k];
    let mut x = vec![0u64; k];
    let mut t = vec![0u64; 2 * k];
    let mut e: Vec<u64> = Vec::new();
    let mut done = 0u64;
    while done < count {
        let class = pick_class(&mut rng, routine);
        gen_modulus(&mut rng, &mut n, class);
        let md = Modulus::new(&n);
        let f = fields(&md);
        let ncalls = (1 + rng.below(64)).min(count - done);
        o.push(TAG_MOD);
        o.push(k as u64);
        o.push(f.scaled as u64);
        o.push(f.shift1 as u64);
        o.push(f.d1);
        o.push(f.v1);
        o.put(&f.inv4);
        o.put(&n);
        o.put(f.m);
        o.put(f.r_mod_m);
        o.push(ncalls);
        let m = f.m;
        for _ in 0..ncalls {
            match routine {
                R_SQR => {
                    gen_residue(&mut rng, &mut x, m);
                    wbsmall::sqr(&x, &mut t);
                    o.put(&x);
                    o.put(&t);
                }
                R_REDC2 | R_REDC4 => {
                    gen_redc_input(&mut rng, &mut t, m);
                    o.put(&t);
                    if routine == R_REDC4 {
                        wbsmall::redc4core(&mut t, m, f.inv4);
                    } else {
                        wbsmall::redc2core(&mut t, m, [f.inv4[0], f.inv4[1]]);
                    }
                    wbsmall::fin(&mut x, &t, m);
                    o.put(&t);
                    o.put(&x);
                }
                R_MUL1N | R_MUL1S => {
                    gen_residue(&mut rng, &mut x, m);
                    let b = gen_mul_base(&mut rng);
                    o.push(b);
                    o.put(&x);
                    wbsmall::mul1(f.shift1, &mut x, b, m, f.d1, f.v1, m[k - 1]);
                    o.put(&x);
                }
                R_POW => {
                    let mode = rng.below(3);
                    let mut b = gen_base(&mut rng);
                    if mode == 2 && rng.below(40) == 0 {
                        b = rng.below(2); // the trivial bases are handled in pow_limb only
                    }
                    if mode == 1 {
                        // the window kernel is only reachable for b <= 2_642_245
                        b = match rng.below(4) {
                            // BASE_SPECIAL[0..16] are exactly the entries <= 2_642_245
                            0 => BASE_SPECIAL[rng.below(16) as usize],
                            1 => 2 + rng.below(16),
                            2 => 2 + rng.below(600),
                            _ => 2 + rng.below(wbsmall::WIN_MAX_BASE - 1),
                        };
                    }
                    gen_exp(&mut rng, k, &mut e, 3 * k + 1);
                    // the direct kernel entry requires a stripped exponent (pow_limb strips it)
                    let mut el = e.len();
                    if mode != 2 {
                        while el > 1 && e[el - 1] == 0 {
                            el -= 1;
                        }
                    }
                    let ee = &e[..el];
                    o.push(mode);
                    o.push(b);
                    o.push(el as u64);
                    o.put(ee);
                    if mode == 2 {
                        md.pow_limb(b, ee, &mut x);
                    } else {
                        wbsmall::kernel(
                            mode == 1,
                            f.shift1,
                            m,
                            f.r_mod_m,
                            f.inv4,
                            f.d1,
                            f.v1,
                            b,
                            ee,
                            &mut x,
                        );
                    }
                    o.put(&x);
                }
                _ => panic!("wb_batch: unknown routine"),
            }
        }
        done += ncalls;
    }
    o.pos as u64
}
