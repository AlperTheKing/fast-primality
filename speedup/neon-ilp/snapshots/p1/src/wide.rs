//! General full-width-base modular exponentiation (`base^e mod N`) built on the same kernels
//! as `pow_limb`, using sliding-window Montgomery exponentiation with zero allocation in the loop.
//!
//! Dispatch regimes (selected by cycle-count ablations):
//! - `2 <= k <= 16`: compact single-call-site sliding-window loop with pure-Rust `sqr_fast<N>`,
//!   deferred-carry 4-way (`k in {4, 8, 12}`) or 2-way REDC, and out-of-line 2-way blocked CIOS
//!   multiplication (`mul_redc_cios2`), non-canonical `< B^k` residues, stack-only (zero heap
//!   allocation when `w <= 7`).
//! - Even `k in {18, 20, 22, 24, 26, 28}` (for `w <= 7`): compile-time 1-level Karatsuba squaring
//!   (`sqr_kara_even`) + GMP `__gmpn_mul_n` + GMP `__gmpn_redc_1`, non-canonical `< B^k`.
//! - Other `17 <= k <= 36`: GMP `__gmpn_sqr` + `__gmpn_mul_n` + `__gmpn_redc_1`, non-canonical `< B^k`.
//! - `37 <= k <= 56`: GMP `__gmpn_sqr` + `__gmpn_mul_n` + `__gmpn_redc_2`, non-canonical `< B^k`.
//! - `k >= 57`: GMP `__gmpn_sqr` + `__gmpn_mul_n` + `__gmpn_redc_n`, canonical `< N`.

use crate::gmp::*;
use crate::medium::{sqr_kara_even, CacheLine};
use crate::small::{
    cmp_slices, exp_bit_len, get_bit, mul_redc_cios2, redc_2way_core, redc_4way_unrolled,
    redc_finish, sqr_fast, sub_in_place,
};
use std::cmp::Ordering;

pub(crate) const WIDE_REDC_N_THRESHOLD: usize = 57;
const WIDE_REDC2_START: usize = 37;

/// Optimal sliding-window width `w` as a function of exponent bit length `ebits`.
/// Verified against measured cycle sweeps across 256..16384 bits.
#[inline]
pub(crate) fn choose_window_size(ebits: usize) -> usize {
    if ebits <= 7 {
        1
    } else if ebits <= 25 {
        2
    } else if ebits <= 81 {
        3
    } else if ebits <= 241 {
        4
    } else if ebits <= 673 {
        5
    } else if ebits <= 1793 {
        6
    } else if ebits <= 4609 {
        7
    } else if ebits <= 11521 {
        8
    } else if ebits <= 28161 {
        9
    } else {
        10
    }
}

#[inline(always)]
fn get_bits_u64(e: &[u64], hi_bit: usize, count: usize) -> usize {
    debug_assert!(count >= 1 && count <= 16);
    let lo_bit = hi_bit + 1 - count;
    let limb = lo_bit >> 6;
    let shift = lo_bit & 63;
    let mask = (1u64 << count) - 1;
    let mut v = e[limb] >> shift;
    if shift + count > 64 {
        v |= e[limb + 1] << (64 - shift);
    }
    (v & mask) as usize
}

/// Fixed-size pure-Rust sliding-window exponentiation for `2 <= N <= 16`.
/// Uses a single squaring call site and out-of-line 2-way blocked CIOS multiplication
/// to keep the hot squaring loop compact in L1 I-cache.
#[inline(never)]
fn pow_wide_fixed<const N: usize, const N2: usize, const USE_4WAY: bool>(
    n_slice: &[u64],
    r2_slice: &[u64],
    inv4: [u64; 4],
    base: &[u64],
    e: &[u64],
    out: &mut [u64],
) {
    let mut m = [0u64; N];
    m.copy_from_slice(n_slice);
    let mut r2 = [0u64; N];
    r2.copy_from_slice(r2_slice);
    let mut b_arr = [0u64; N];
    b_arr.copy_from_slice(base);
    let mip2 = [inv4[0], inv4[1]];

    let ebits = exp_bit_len(e);
    // Stack table holds up to 64 odd powers (w <= 7); cap w at 7 for fixed-size stack allocation.
    let w = choose_window_size(ebits).min(7);
    let n_odd = 1usize << (w - 1);

    let mut tab = [[0u64; N]; 64];
    let g = mul_redc_cios2::<N, false>(&b_arr, &r2, &m, mip2);
    tab[0] = g;
    if n_odd > 1 {
        let mut t = sqr_fast::<N, N2>(&g);
        if USE_4WAY {
            redc_4way_unrolled::<N, N2>(&mut t, &m, inv4);
        } else {
            redc_2way_core::<N, N2>(&mut t, &m, mip2);
        }
        let mut g2 = [0u64; N];
        redc_finish::<N, N2>(&mut g2, &t, &m);
        for idx in 1..n_odd {
            tab[idx] = mul_redc_cios2::<N, false>(&tab[idx - 1], &g2, &m, mip2);
        }
    }

    let mut pos = ebits as isize - 1;
    let mut x = [0u64; N];
    let mut started = false;

    while pos >= 0 {
        let mut sqrs = 0usize;
        while pos >= 0 && get_bit(e, pos as usize) == 0 {
            sqrs += 1;
            pos -= 1;
        }
        let mut val = 0usize;
        if pos >= 0 {
            let max_len = w.min((pos + 1) as usize);
            let mut v = get_bits_u64(e, pos as usize, max_len);
            let tz = v.trailing_zeros() as usize;
            v >>= tz;
            let len = max_len - tz;
            sqrs += len;
            val = v;
            pos -= len as isize;
        }
        if started {
            for _ in 0..sqrs {
                let mut t = sqr_fast::<N, N2>(&x);
                if USE_4WAY {
                    redc_4way_unrolled::<N, N2>(&mut t, &m, inv4);
                } else {
                    redc_2way_core::<N, N2>(&mut t, &m, mip2);
                }
                redc_finish::<N, N2>(&mut x, &t, &m);
            }
            if val != 0 {
                x = mul_redc_cios2::<N, false>(&x, &tab[val >> 1], &m, mip2);
            }
        } else {
            x = tab[val >> 1];
            started = true;
        }
    }

    // Exit Montgomery form and canonicalize to [0, N).
    let mut t = [0u64; N2];
    t[..N].copy_from_slice(&x);
    redc_2way_core::<N, N2>(&mut t, &m, mip2);
    redc_finish::<N, N2>(&mut x, &t, &m);
    while cmp_slices(&x, &m) != Ordering::Less {
        sub_in_place(&mut x, &m);
    }
    out.copy_from_slice(&x);
}

/// 1-level Karatsuba squaring (`sqr_kara_even`) + GMP `__gmpn_mul_n` + GMP `__gmpn_redc_1`
/// for even `N = 2 * H` in `18..=28`.
#[inline(never)]
fn pow_wide_kara_even<const N: usize, const N2: usize, const H: usize>(
    n: &[u64],
    r2: &[u64],
    inv0: u64,
    base: &[u64],
    e: &[u64],
    out: &mut [u64],
) {
    let ks = N as mp_size_t;
    let ebits = exp_bit_len(e);
    let w = choose_window_size(ebits).min(7);
    let n_odd = 1usize << (w - 1);

    // Single aligned scratch buffer holding x, t, g2, a local aligned copy of n (prevents
    // 4 KiB heap aliasing against Modulus.n), and tab[0..n_odd].
    let x_stride = (((N + 15) / 16) | 1) * 16;
    let t_stride = (((N2 + 17) / 16) | 1) * 16;
    let n_stride = (((N + 15) / 16) | 1) * 16;
    let tab_lines = ((n_odd + 1) * N + 15) / 16;
    let mut buf = vec![CacheLine([0u64; 16]); (x_stride + t_stride + n_stride) / 16 + tab_lines + 2];
    let p_base = buf.as_mut_ptr() as *mut u64;
    let xp = p_base;
    let tp = unsafe { p_base.add(x_stride) };
    let np_mut = unsafe { tp.add(t_stride) };
    let g2p = unsafe { np_mut.add(n_stride) };
    let tabp = unsafe { g2p.add(N) };
    unsafe {
        std::ptr::copy_nonoverlapping(n.as_ptr(), np_mut, N);
    }
    let np = np_mut as *const u64;

    unsafe {
        // tab[0] = base * R mod N
        __gmpn_mul_n(tp, base.as_ptr(), r2.as_ptr(), ks);
        let cy = __gmpn_redc_1(tabp, tp, np, ks, inv0);
        if cy != 0 {
            __gmpn_sub_n(tabp, tabp, np, ks);
        }

        if n_odd > 1 {
            sqr_kara_even::<N, N2, H>(
                std::slice::from_raw_parts(tabp, N),
                std::slice::from_raw_parts_mut(tp, N2),
            );
            let cy = __gmpn_redc_1(g2p, tp, np, ks, inv0);
            if cy != 0 {
                __gmpn_sub_n(g2p, g2p, np, ks);
            }
            for idx in 1..n_odd {
                __gmpn_mul_n(tp, tabp.add((idx - 1) * N), g2p, ks);
                let dst = tabp.add(idx * N);
                let cy = __gmpn_redc_1(dst, tp, np, ks, inv0);
                if cy != 0 {
                    __gmpn_sub_n(dst, dst, np, ks);
                }
            }
        }

        let mut pos = ebits as isize - 1;
        let mut started = false;
        while pos >= 0 {
            let mut sqrs = 0usize;
            while pos >= 0 && get_bit(e, pos as usize) == 0 {
                sqrs += 1;
                pos -= 1;
            }
            let mut val = 0usize;
            if pos >= 0 {
                let max_len = w.min((pos + 1) as usize);
                let mut v = get_bits_u64(e, pos as usize, max_len);
                let tz = v.trailing_zeros() as usize;
                v >>= tz;
                let len = max_len - tz;
                sqrs += len;
                val = v;
                pos -= len as isize;
            }
            if started {
                for _ in 0..sqrs {
                    sqr_kara_even::<N, N2, H>(
                        std::slice::from_raw_parts(xp, N),
                        std::slice::from_raw_parts_mut(tp, N2),
                    );
                    let cy = __gmpn_redc_1(xp, tp, np, ks, inv0);
                    if cy != 0 {
                        __gmpn_sub_n(xp, xp, np, ks);
                    }
                }
                if val != 0 {
                    __gmpn_mul_n(tp, xp, tabp.add((val >> 1) * N), ks);
                    let cy = __gmpn_redc_1(xp, tp, np, ks, inv0);
                    if cy != 0 {
                        __gmpn_sub_n(xp, xp, np, ks);
                    }
                }
            } else {
                std::ptr::copy_nonoverlapping(tabp.add((val >> 1) * N), xp, N);
                started = true;
            }
        }

        std::ptr::copy_nonoverlapping(xp, tp, N);
        std::ptr::write_bytes(tp.add(N), 0, N);
        let cy = __gmpn_redc_1(xp, tp, np, ks, inv0);
        if cy != 0 {
            __gmpn_sub_n(xp, xp, np, ks);
        }
        while __gmpn_cmp(xp, np, ks) >= 0 {
            __gmpn_sub_n(xp, xp, np, ks);
        }
        std::ptr::copy_nonoverlapping(xp, out.as_mut_ptr(), N);
    }
}

/// Generic medium/large GMP sliding-window exponentiation.
/// `REDC_MODE`: 0 = `__gmpn_redc_1` (`17..=36`), 1 = `__gmpn_redc_2` (`37..=56`),
/// 2 = `__gmpn_redc_n` (`>= 57`, canonical `< N`).
#[inline(never)]
fn pow_wide_gmp<const REDC_MODE: u8>(
    n: &[u64],
    r2: &[u64],
    mip2: [u64; 2],
    ip: &[u64],
    base: &[u64],
    e: &[u64],
    out: &mut [u64],
) {
    let k = n.len();
    let ks = k as mp_size_t;
    let ebits = exp_bit_len(e);
    let w = choose_window_size(ebits);
    let n_odd = 1usize << (w - 1);

    // One 128B-aligned contiguous buffer before the loop (including local copies of n and ip
    // to eliminate any 4 KiB heap aliasing against Modulus.n / Modulus.ip); zero allocation in loop.
    let x_stride = (((k + 15) / 16) | 1) * 16;
    let t_stride = (((2 * k + 17) / 16) | 1) * 16;
    let n_stride = (((k + 15) / 16) | 1) * 16;
    let ip_stride = if REDC_MODE == 2 { n_stride } else { 0 };
    let tab_lines = ((n_odd + 1) * k + 15) / 16;
    let mut buf = vec![
        CacheLine([0u64; 16]);
        (x_stride + t_stride + n_stride + ip_stride) / 16 + tab_lines + 2
    ];
    let p_base = buf.as_mut_ptr() as *mut u64;
    let xp = p_base;
    let tp = unsafe { p_base.add(x_stride) };
    let np_mut = unsafe { tp.add(t_stride) };
    let ip_mut = unsafe { np_mut.add(n_stride) };
    let g2p = unsafe { ip_mut.add(ip_stride) };
    let tabp = unsafe { g2p.add(k) };
    unsafe {
        std::ptr::copy_nonoverlapping(n.as_ptr(), np_mut, k);
        if REDC_MODE == 2 {
            std::ptr::copy_nonoverlapping(ip.as_ptr(), ip_mut, k);
        }
    }
    let np = np_mut as *const u64;
    let mip_ptr = mip2.as_ptr();
    let ip_ptr = if REDC_MODE == 2 {
        ip_mut as *const u64
    } else {
        ip.as_ptr()
    };

    unsafe {
        let reduce = |dst: *mut u64| {
            if REDC_MODE == 2 {
                __gmpn_redc_n(dst, tp, np, ks, ip_ptr);
            } else if REDC_MODE == 1 {
                let cy = __gmpn_redc_2(dst, tp, np, ks, mip_ptr);
                if cy != 0 {
                    __gmpn_sub_n(dst, dst, np, ks);
                }
            } else {
                let cy = __gmpn_redc_1(dst, tp, np, ks, mip2[0]);
                if cy != 0 {
                    __gmpn_sub_n(dst, dst, np, ks);
                }
            }
        };

        // tab[0] = base * R mod N (since base < N and r2 < N, base * r2 < N^2 < N * B^k)
        __gmpn_mul_n(tp, base.as_ptr(), r2.as_ptr(), ks);
        reduce(tabp);

        if n_odd > 1 {
            __gmpn_sqr(tp, tabp, ks);
            reduce(g2p);
            for idx in 1..n_odd {
                __gmpn_mul_n(tp, tabp.add((idx - 1) * k), g2p, ks);
                reduce(tabp.add(idx * k));
            }
        }

        let mut pos = ebits as isize - 1;
        let mut started = false;
        while pos >= 0 {
            let mut sqrs = 0usize;
            while pos >= 0 && get_bit(e, pos as usize) == 0 {
                sqrs += 1;
                pos -= 1;
            }
            let mut val = 0usize;
            if pos >= 0 {
                let max_len = w.min((pos + 1) as usize);
                let mut v = get_bits_u64(e, pos as usize, max_len);
                let tz = v.trailing_zeros() as usize;
                v >>= tz;
                let len = max_len - tz;
                sqrs += len;
                val = v;
                pos -= len as isize;
            }
            if started {
                for _ in 0..sqrs {
                    __gmpn_sqr(tp, xp, ks);
                    reduce(xp);
                }
                if val != 0 {
                    __gmpn_mul_n(tp, xp, tabp.add((val >> 1) * k), ks);
                    reduce(xp);
                }
            } else {
                std::ptr::copy_nonoverlapping(tabp.add((val >> 1) * k), xp, k);
                started = true;
            }
        }

        std::ptr::copy_nonoverlapping(xp, tp, k);
        std::ptr::write_bytes(tp.add(k), 0, k);
        if REDC_MODE == 2 {
            __gmpn_redc_n(xp, tp, np, ks, ip_ptr);
        } else {
            let cy = __gmpn_redc_1(xp, tp, np, ks, mip2[0]);
            if cy != 0 {
                __gmpn_sub_n(xp, xp, np, ks);
            }
        }
        while __gmpn_cmp(xp, np, ks) >= 0 {
            __gmpn_sub_n(xp, xp, np, ks);
        }
        std::ptr::copy_nonoverlapping(xp, out.as_mut_ptr(), k);
    }
}

pub(crate) fn pow_wide_dispatch(
    n: &[u64],
    r2: &[u64],
    inv4: [u64; 4],
    ip: &[u64],
    base: &[u64],
    e: &[u64],
    out: &mut [u64],
) {
    let k = n.len();
    match k {
        2 => pow_wide_fixed::<2, 4, false>(n, r2, inv4, base, e, out),
        3 => pow_wide_fixed::<3, 6, false>(n, r2, inv4, base, e, out),
        4 => pow_wide_fixed::<4, 8, true>(n, r2, inv4, base, e, out),
        5 => pow_wide_fixed::<5, 10, false>(n, r2, inv4, base, e, out),
        6 => pow_wide_fixed::<6, 12, false>(n, r2, inv4, base, e, out),
        7 => pow_wide_fixed::<7, 14, false>(n, r2, inv4, base, e, out),
        8 => pow_wide_fixed::<8, 16, true>(n, r2, inv4, base, e, out),
        9 => pow_wide_fixed::<9, 18, false>(n, r2, inv4, base, e, out),
        10 => pow_wide_fixed::<10, 20, false>(n, r2, inv4, base, e, out),
        11 => pow_wide_fixed::<11, 22, false>(n, r2, inv4, base, e, out),
        12 => pow_wide_fixed::<12, 24, true>(n, r2, inv4, base, e, out),
        13 => pow_wide_fixed::<13, 26, false>(n, r2, inv4, base, e, out),
        14 => pow_wide_fixed::<14, 28, false>(n, r2, inv4, base, e, out),
        15 => pow_wide_fixed::<15, 30, false>(n, r2, inv4, base, e, out),
        16 => pow_wide_fixed::<16, 32, false>(n, r2, inv4, base, e, out),
        18 => pow_wide_kara_even::<18, 36, 9>(n, r2, inv4[0], base, e, out),
        20 => pow_wide_kara_even::<20, 40, 10>(n, r2, inv4[0], base, e, out),
        22 => pow_wide_kara_even::<22, 44, 11>(n, r2, inv4[0], base, e, out),
        24 => pow_wide_kara_even::<24, 48, 12>(n, r2, inv4[0], base, e, out),
        26 => pow_wide_kara_even::<26, 52, 13>(n, r2, inv4[0], base, e, out),
        28 => pow_wide_kara_even::<28, 56, 14>(n, r2, inv4[0], base, e, out),
        _ if k < WIDE_REDC2_START => {
            pow_wide_gmp::<0>(n, r2, [inv4[0], inv4[1]], ip, base, e, out)
        }
        _ if k < WIDE_REDC_N_THRESHOLD => {
            pow_wide_gmp::<1>(n, r2, [inv4[0], inv4[1]], ip, base, e, out)
        }
        _ => pow_wide_gmp::<2>(n, r2, [inv4[0], inv4[1]], ip, base, e, out),
    }
}
