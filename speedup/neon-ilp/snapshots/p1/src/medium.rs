//! Medium and large limb-count Montgomery exponentiation kernels (k >= 17 limbs).
//!
//! - Even k in {18, 20, 22, 24, 26, 28}: specialized 1-level pure-Rust Karatsuba squaring
//!   (compile-time constant leaf size H = k/2 in 9..=14) + GMP `__gmpn_redc_2` + zero-copy
//!   buffer-swapping `mul1_recip`.
//! - Other k with 17 <= k < 60: GMP `__gmpn_sqr` + GMP `__gmpn_redc_2` + zero-copy `mul1_recip`
//!   (non-canonical residues `< B^k`, canonicalized once at the end).
//! - k >= 60: GMP `__gmpn_sqr` + GMP `__gmpn_redc_n` + canonical `mul1_recip` in a single
//!   cache-padded scratch allocation (keeping `x < M` so `__gmpn_redc_n` outputs `< M` directly
//!   and `x` stays in a compact `k`-limb working set without 4K aliasing).
//!
//! Binary and small-base 1-limb sliding-window loops are split into separate `#[inline(never)]`
//! functions so hot binary loops stay compact and fully inlined.

use crate::gmp::*;
use crate::small::{build_small_base_window, cmp_slices, exp_bit_len, get_bit, sqr_fast, sub_in_place};
use std::cmp::Ordering;

pub(crate) const REDC_N_THRESHOLD: usize = 60;

#[repr(C, align(128))]
#[derive(Copy, Clone)]
pub(crate) struct CacheLine(pub(crate) [u64; 16]);

/// Allocate a 128-byte-aligned contiguous scratch buffer containing two non-aliasing regions
/// (`first_limbs` and `second_limbs`) separated by an odd multiple of 128 bytes.
#[allow(dead_code)]
#[inline(always)]
pub(crate) fn alloc_aligned_pair(first_limbs: usize, second_limbs: usize) -> (Vec<CacheLine>, usize) {
    let lines1 = ((first_limbs + 15) / 16) | 1; // odd number of 128B cache lines -> never 4K/16K aliased
    let lines2 = (second_limbs + 15) / 16;
    let buf = vec![CacheLine([0u64; 16]); lines1 + lines2];
    (buf, lines1 * 16)
}

/// Compile-time-specialized 1-level Karatsuba squaring for even N = 2*H (e.g., 24 -> 12).
#[inline(always)]
pub(crate) fn sqr_kara_even<const N: usize, const N2: usize, const H: usize>(x: &[u64], t: &mut [u64]) {
    let mut lo = [0u64; H];
    let mut hi = [0u64; H];
    lo.copy_from_slice(&x[..H]);
    hi.copy_from_slice(&x[H..N]);
    let p0 = sqr_fast::<H, N>(&lo);
    let p2 = sqr_fast::<H, N>(&hi);
    let mut diff = [0u64; H];
    let ge = cmp_slices(&lo, &hi) != Ordering::Less;
    let (a, b) = if ge { (&lo, &hi) } else { (&hi, &lo) };
    let mut borrow = 0u64;
    for i in 0..H {
        let d = (a[i] as u128)
            .wrapping_sub(b[i] as u128)
            .wrapping_sub(borrow as u128);
        diff[i] = d as u64;
        borrow = (d >> 127) as u64;
    }
    let pm = sqr_fast::<H, N>(&diff);

    t[..N].copy_from_slice(&p0);
    t[N..N2].copy_from_slice(&p2);

    let mut mid = [0u64; N];
    let mut c = 0u128;
    for i in 0..N {
        let s = (p0[i] as u128) + (p2[i] as u128) + c;
        mid[i] = s as u64;
        c = s >> 64;
    }
    let mut mid_hi = c as u64;
    mid_hi -= sub_in_place(&mut mid, &pm);

    let mut carry = 0u64;
    for i in 0..N {
        let s = (t[H + i] as u128) + (mid[i] as u128) + (carry as u128);
        t[H + i] = s as u64;
        carry = (s >> 64) as u64;
    }
    let mut cc = mid_hi + carry;
    let mut pos = H + N;
    while cc != 0 && pos < N2 {
        let (s, o) = t[pos].overflowing_add(cc);
        t[pos] = s;
        cc = o as u64;
        pos += 1;
    }
    debug_assert_eq!(cc, 0);
}

/// Zero-copy multiply `src[..k]` by 1-limb `b` mod `m[..k]`, writing non-canonical result (`< B^k`)
/// into `dst[..k]`. Used by the `redc_2` path where residues stay `< B^k`.
#[inline(always)]
unsafe fn mul1_recip_noncanon<const SHIFT1: bool>(
    dst: *mut u64,
    src: *mut u64,
    m: *const u64,
    k: usize,
    d1: u64,
    v1: u64,
    b: u64,
) {
    let ks = k as mp_size_t;
    unsafe {
        if !SHIFT1 {
            *dst.add(k) = __gmpn_mul_1(dst, src, ks, b);
            if d1 != 0 && *dst.add(k) >= d1 {
                let _ = __gmpn_sub_n(dst.add(1), dst.add(1), m, ks);
            }
            let mut top = *dst.add(k);
            let q = if d1 == 0 {
                top
            } else {
                let u10 = ((top as u128) << 64) | (*dst.add(k - 1) as u128);
                (((top as u128) * (v1 as u128) + u10) >> 64) as u64
            };
            top -= __gmpn_submul_1(dst, m, ks, q);
            while top != 0 {
                top -= __gmpn_sub_n(dst, dst, m, ks);
            }
        } else {
            let m_hi = *m.add(k - 1);
            while *src.add(k - 1) > m_hi
                || (*src.add(k - 1) == m_hi && __gmpn_cmp(src, m, ks) >= 0)
            {
                __gmpn_sub_n(src, src, m, ks);
            }
            let mut top = __gmpn_mul_1(dst, src, ks, b);
            let d_km1 = *dst.add(k - 1);
            let d_km2 = *dst.add(k - 2);
            let u1 = (top << 1) | (d_km1 >> 63);
            let u0 = (d_km1 << 1) | (d_km2 >> 63);
            let q = if d1 == 0 {
                u1
            } else {
                let u10 = ((u1 as u128) << 64) | (u0 as u128);
                (((u1 as u128) * (v1 as u128) + u10) >> 64) as u64
            };
            top -= __gmpn_submul_1(dst, m, ks, q);
            while top != 0 {
                top -= __gmpn_sub_n(dst, dst, m, ks);
            }
        }
    }
}

/// Canonical `x <- (b * x) mod M` for `x < M`, using scratch `t[..k+1]` and precomputed reciprocal.
/// Used by the `redc_n` path (`k >= 60`) so `x` stays `< M` in a compact `k`-limb working buffer.
#[inline(always)]
unsafe fn mul1_recip_canon<const SHIFT1: bool>(
    x: *mut u64,
    t: *mut u64,
    m: *const u64,
    k: usize,
    d1: u64,
    v1: u64,
    b: u64,
) {
    let ks = k as mp_size_t;
    unsafe {
        let mut top = __gmpn_mul_1(t, x, ks, b);
        let q = if !SHIFT1 {
            if d1 == 0 {
                top
            } else {
                let u10 = ((top as u128) << 64) | (*t.add(k - 1) as u128);
                (((top as u128) * (v1 as u128) + u10) >> 64) as u64
            }
        } else {
            let t_km1 = *t.add(k - 1);
            let t_km2 = *t.add(k - 2);
            let u1 = (top << 1) | (t_km1 >> 63);
            let u0 = (t_km1 << 1) | (t_km2 >> 63);
            if d1 == 0 {
                u1
            } else {
                let u10 = ((u1 as u128) << 64) | (u0 as u128);
                (((u1 as u128) * (v1 as u128) + u10) >> 64) as u64
            }
        };
        top -= __gmpn_submul_1(t, m, ks, q);
        let m_hi = *m.add(k - 1);
        while top != 0
            || *t.add(k - 1) > m_hi
            || (*t.add(k - 1) == m_hi && __gmpn_cmp(t, m, ks) >= 0)
        {
            top -= __gmpn_sub_n(t, t, m, ks);
        }
        __gmpn_copyi(x, t, ks);
    }
}

/// Specialized 1-level Karatsuba squaring + GMP redc_2 for even N = 2*H in 18..=28.
#[inline(never)]
fn pow_kara_even_bin<const N: usize, const N2: usize, const H: usize, const SHIFT1: bool>(
    m: &[u64],
    r_mod_m: &[u64],
    mip2: [u64; 2],
    d1: u64,
    v1: u64,
    b: u64,
    e: &[u64],
    out: &mut [u64],
) {
    let mut buf_a = [0u64; N2];
    let mut buf_t = [0u64; N2];
    let mut buf_m = [0u64; N];
    buf_a[..N].copy_from_slice(r_mod_m);
    buf_m.copy_from_slice(m);

    let mut xp = buf_a.as_mut_ptr();
    let mut tp = buf_t.as_mut_ptr();
    let mp = buf_m.as_ptr();
    let ns = N as mp_size_t;

    unsafe {
        mul1_recip_noncanon::<SHIFT1>(tp, xp, mp, N, d1, v1, b);
        std::mem::swap(&mut xp, &mut tp);

        let top_limb = e.len();
        let mut w = e[top_limb - 1];
        let lz = w.leading_zeros();
        let mut bits = 63 - lz;
        w = if bits == 0 { 0 } else { w << (lz + 1) };
        let mut li = top_limb - 1;

        loop {
            for _ in 0..bits {
                let bit = (w as i64) < 0;
                w <<= 1;
                sqr_kara_even::<N, N2, H>(
                    std::slice::from_raw_parts(xp, N),
                    std::slice::from_raw_parts_mut(tp, N2),
                );
                let cy = __gmpn_redc_2(xp, tp, mp, ns, mip2.as_ptr());
                if cy != 0 {
                    __gmpn_sub_n(xp, xp, mp, ns);
                }
                if bit {
                    mul1_recip_noncanon::<SHIFT1>(tp, xp, mp, N, d1, v1, b);
                    std::mem::swap(&mut xp, &mut tp);
                }
            }
            if li == 0 {
                break;
            }
            li -= 1;
            w = e[li];
            bits = 64;
        }

        std::ptr::copy_nonoverlapping(xp, tp, N);
        std::ptr::write_bytes(tp.add(N), 0, N);
        let cy = __gmpn_redc_1(xp, tp, mp, ns, mip2[0]);
        if cy != 0 {
            __gmpn_sub_n(xp, xp, mp, ns);
        }
        while __gmpn_cmp(xp, mp, ns) >= 0 {
            __gmpn_sub_n(xp, xp, mp, ns);
        }
        std::ptr::copy_nonoverlapping(xp, out.as_mut_ptr(), N);
    }
}

/// Binary ladder using GMP `__gmpn_sqr` + `__gmpn_redc_2` (17 <= k < 60), non-canonical `< B^k`.
#[inline(never)]
fn pow_redc2_bin<const SHIFT1: bool>(
    m: &[u64],
    r_mod_m: &[u64],
    mip2: [u64; 2],
    d1: u64,
    v1: u64,
    b: u64,
    e: &[u64],
    out: &mut [u64],
) {
    let k = m.len();
    let s1 = (((2 * k + 2) + 15) / 16) | 1;
    let s2 = (((2 * k + 2) + 15) / 16) | 1;
    let sm = ((k + 15) / 16) | 1;
    let mut buf = vec![CacheLine([0u64; 16]); s1 + s2 + sm];
    let base = buf.as_mut_ptr() as *mut u64;
    let mut xp = base;
    let mut tp = unsafe { base.add(s1 * 16) };
    let mp_mut = unsafe { tp.add(s2 * 16) };
    unsafe {
        std::ptr::copy_nonoverlapping(m.as_ptr(), mp_mut, k);
    }
    let mp = mp_mut as *const u64;
    let ks = k as mp_size_t;
    let mip_ptr = mip2.as_ptr();

    unsafe {
        std::ptr::copy_nonoverlapping(r_mod_m.as_ptr(), xp, k);
        mul1_recip_noncanon::<SHIFT1>(tp, xp, mp, k, d1, v1, b);
        std::mem::swap(&mut xp, &mut tp);

        let top_limb = e.len();
        let mut w = e[top_limb - 1];
        let lz = w.leading_zeros();
        let mut bits = 63 - lz;
        w = if bits == 0 { 0 } else { w << (lz + 1) };
        let mut li = top_limb - 1;

        loop {
            for _ in 0..bits {
                let bit = (w as i64) < 0;
                w <<= 1;
                __gmpn_sqr(tp, xp, ks);
                let cy = __gmpn_redc_2(xp, tp, mp, ks, mip_ptr);
                if cy != 0 {
                    __gmpn_sub_n(xp, xp, mp, ks);
                }
                if bit {
                    mul1_recip_noncanon::<SHIFT1>(tp, xp, mp, k, d1, v1, b);
                    std::mem::swap(&mut xp, &mut tp);
                }
            }
            if li == 0 {
                break;
            }
            li -= 1;
            w = e[li];
            bits = 64;
        }

        std::ptr::copy_nonoverlapping(xp, tp, k);
        std::ptr::write_bytes(tp.add(k), 0, k);
        let cy = __gmpn_redc_1(xp, tp, mp, ks, mip2[0]);
        if cy != 0 {
            __gmpn_sub_n(xp, xp, mp, ks);
        }
        while __gmpn_cmp(xp, mp, ks) >= 0 {
            __gmpn_sub_n(xp, xp, mp, ks);
        }
        std::ptr::copy_nonoverlapping(xp, out.as_mut_ptr(), k);
    }
}

/// Binary ladder using GMP `__gmpn_sqr` + `__gmpn_redc_n` (k >= 60).
/// Uses a single 128-byte-aligned allocation with odd-cache-line stride (`x` of `k` limbs and `t`
/// of `2*k + 2` limbs), keeping `x < M` canonical so `__gmpn_redc_n` outputs `< M` directly.
#[inline(never)]
fn pow_redcn_bin<const SHIFT1: bool>(
    m: &[u64],
    r_mod_m: &[u64],
    ip: &[u64],
    d1: u64,
    v1: u64,
    b: u64,
    e: &[u64],
    out: &mut [u64],
) {
    let k = m.len();
    let sx = ((k + 15) / 16) | 1;
    let st = (((2 * k + 2) + 15) / 16) | 1;
    let sm = ((k + 15) / 16) | 1;
    let mut buf = vec![CacheLine([0u64; 16]); sx + st + sm + sm];
    let base = buf.as_mut_ptr() as *mut u64;
    let xp = base;
    let tp = unsafe { base.add(sx * 16) };
    let mp_mut = unsafe { tp.add(st * 16) };
    let ip_mut = unsafe { mp_mut.add(sm * 16) };
    unsafe {
        std::ptr::copy_nonoverlapping(m.as_ptr(), mp_mut, k);
        std::ptr::copy_nonoverlapping(ip.as_ptr(), ip_mut, k);
    }
    let mp = mp_mut as *const u64;
    let ks = k as mp_size_t;
    let ip_ptr = ip_mut as *const u64;

    unsafe {
        std::ptr::copy_nonoverlapping(r_mod_m.as_ptr(), xp, k);
        mul1_recip_canon::<SHIFT1>(xp, tp, mp, k, d1, v1, b);

        let top_limb = e.len();
        let mut w = e[top_limb - 1];
        let lz = w.leading_zeros();
        let mut bits = 63 - lz;
        w = if bits == 0 { 0 } else { w << (lz + 1) };
        let mut li = top_limb - 1;

        loop {
            for _ in 0..bits {
                let bit = (w as i64) < 0;
                w <<= 1;
                __gmpn_sqr(tp, xp, ks);
                __gmpn_redc_n(xp, tp, mp, ks, ip_ptr);
                if bit {
                    mul1_recip_canon::<SHIFT1>(xp, tp, mp, k, d1, v1, b);
                }
            }
            if li == 0 {
                break;
            }
            li -= 1;
            w = e[li];
            bits = 64;
        }

        std::ptr::copy_nonoverlapping(xp, tp, k);
        std::ptr::write_bytes(tp.add(k), 0, k);
        __gmpn_redc_n(xp, tp, mp, ks, ip_ptr);
        while __gmpn_cmp(xp, mp, ks) >= 0 {
            __gmpn_sub_n(xp, xp, mp, ks);
        }
        std::ptr::copy_nonoverlapping(xp, out.as_mut_ptr(), k);
    }
}

/// Small-base 1-limb sliding-window path for k >= 17 (b <= 2_642_245).
#[inline(never)]
fn pow_gmp_win<const SHIFT1: bool, const USE_REDC_N: bool>(
    m: &[u64],
    r_mod_m: &[u64],
    mip2: [u64; 2],
    ip: &[u64],
    d1: u64,
    v1: u64,
    b: u64,
    e: &[u64],
    out: &mut [u64],
) {
    let k = m.len();
    let sx = ((k + 15) / 16) | 1;
    let st = (((2 * k + 2) + 15) / 16) | 1;
    let sm = ((k + 15) / 16) | 1;
    let sip = if USE_REDC_N { sm } else { 0 };
    let mut buf = vec![CacheLine([0u64; 16]); sx + st + sm + sip];
    let base = buf.as_mut_ptr() as *mut u64;
    let xp = base;
    let tp = unsafe { base.add(sx * 16) };
    let mp_mut = unsafe { tp.add(st * 16) };
    let ip_mut = unsafe { mp_mut.add(sm * 16) };
    unsafe {
        std::ptr::copy_nonoverlapping(m.as_ptr(), mp_mut, k);
        if USE_REDC_N {
            std::ptr::copy_nonoverlapping(ip.as_ptr(), ip_mut, k);
        }
    }
    let mp = mp_mut as *const u64;
    let ks = k as mp_size_t;
    let mip_ptr = mip2.as_ptr();
    let ip_ptr = if USE_REDC_N {
        ip_mut as *const u64
    } else {
        ip.as_ptr()
    };

    let (w_win, tab) = build_small_base_window(b);
    let ebits = exp_bit_len(e);
    let mut pos = ebits as isize - 1;
    let mut started = false;

    unsafe {
        std::ptr::copy_nonoverlapping(r_mod_m.as_ptr(), xp, k);
        while pos >= 0 {
            if get_bit(e, pos as usize) == 0 {
                __gmpn_sqr(tp, xp, ks);
                if USE_REDC_N {
                    __gmpn_redc_n(xp, tp, mp, ks, ip_ptr);
                } else {
                    let cy = __gmpn_redc_2(xp, tp, mp, ks, mip_ptr);
                    if cy != 0 {
                        __gmpn_sub_n(xp, xp, mp, ks);
                    }
                }
                pos -= 1;
            } else {
                let mut end = (pos - (w_win as isize) + 1).max(0);
                while get_bit(e, end as usize) == 0 {
                    end += 1;
                }
                let len = (pos - end + 1) as usize;
                let mut val = 0usize;
                let mut idx = pos;
                while idx >= end {
                    val = (val << 1) | (get_bit(e, idx as usize) as usize);
                    idx -= 1;
                }
                if started {
                    for _ in 0..len {
                        __gmpn_sqr(tp, xp, ks);
                        if USE_REDC_N {
                            __gmpn_redc_n(xp, tp, mp, ks, ip_ptr);
                        } else {
                            let cy = __gmpn_redc_2(xp, tp, mp, ks, mip_ptr);
                            if cy != 0 {
                                __gmpn_sub_n(xp, xp, mp, ks);
                            }
                        }
                    }
                } else {
                    started = true;
                }
                if USE_REDC_N {
                    mul1_recip_canon::<SHIFT1>(xp, tp, mp, k, d1, v1, tab[val >> 1]);
                } else {
                    mul1_recip_noncanon::<SHIFT1>(tp, xp, mp, k, d1, v1, tab[val >> 1]);
                    __gmpn_copyi(xp, tp, ks);
                }
                pos = end - 1;
            }
        }

        std::ptr::copy_nonoverlapping(xp, tp, k);
        std::ptr::write_bytes(tp.add(k), 0, k);
        if USE_REDC_N {
            __gmpn_redc_n(xp, tp, mp, ks, ip_ptr);
        } else {
            let cy = __gmpn_redc_1(xp, tp, mp, ks, mip2[0]);
            if cy != 0 {
                __gmpn_sub_n(xp, xp, mp, ks);
            }
        }
        while __gmpn_cmp(xp, mp, ks) >= 0 {
            __gmpn_sub_n(xp, xp, mp, ks);
        }
        std::ptr::copy_nonoverlapping(xp, out.as_mut_ptr(), k);
    }
}

pub(crate) fn pow_large_dispatch(
    m: &[u64],
    r_mod_m: &[u64],
    mip2: [u64; 2],
    ip: &[u64],
    d1: u64,
    v1: u64,
    shift1: bool,
    b: u64,
    e: &[u64],
    out: &mut [u64],
) {
    let k = m.len();
    let use_win = b <= 2_642_245;

    if !use_win {
        macro_rules! kara_even {
            ($N:expr, $N2:expr, $H:expr) => {{
                if !shift1 {
                    pow_kara_even_bin::<$N, $N2, $H, false>(m, r_mod_m, mip2, d1, v1, b, e, out);
                } else {
                    pow_kara_even_bin::<$N, $N2, $H, true>(m, r_mod_m, mip2, d1, v1, b, e, out);
                }
                return;
            }};
        }
        match k {
            18 => kara_even!(18, 36, 9),
            20 => kara_even!(20, 40, 10),
            22 => kara_even!(22, 44, 11),
            24 => kara_even!(24, 48, 12),
            26 => kara_even!(26, 52, 13),
            28 => kara_even!(28, 56, 14),
            _ => {}
        }
        if k < REDC_N_THRESHOLD {
            if !shift1 {
                pow_redc2_bin::<false>(m, r_mod_m, mip2, d1, v1, b, e, out);
            } else {
                pow_redc2_bin::<true>(m, r_mod_m, mip2, d1, v1, b, e, out);
            }
        } else if !shift1 {
            pow_redcn_bin::<false>(m, r_mod_m, ip, d1, v1, b, e, out);
        } else {
            pow_redcn_bin::<true>(m, r_mod_m, ip, d1, v1, b, e, out);
        }
    } else if k < REDC_N_THRESHOLD {
        if !shift1 {
            pow_gmp_win::<false, false>(m, r_mod_m, mip2, ip, d1, v1, b, e, out);
        } else {
            pow_gmp_win::<true, false>(m, r_mod_m, mip2, ip, d1, v1, b, e, out);
        }
    } else if !shift1 {
        pow_gmp_win::<false, true>(m, r_mod_m, mip2, ip, d1, v1, b, e, out);
    } else {
        pow_gmp_win::<true, true>(m, r_mod_m, mip2, ip, d1, v1, b, e, out);
    }
}
