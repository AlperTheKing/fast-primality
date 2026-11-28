//! Pure-Rust fixed-size Montgomery exponentiation kernels for 2 <= N <= 16 limbs (128..1024 bits).
//!
//! Binary (`b > 2_642_245`) and small-base 1-limb sliding-window (`b <= 2_642_245`) paths are kept
//! in separate `#[inline(never)]` functions so the hot binary path stays compact in L1 I-cache
//! and LLVM keeps limbs and inner loops fully unrolled without spilling.

use std::cmp::Ordering;

#[inline(always)]
pub(crate) fn cmp_slices(a: &[u64], b: &[u64]) -> Ordering {
    debug_assert_eq!(a.len(), b.len());
    for i in (0..a.len()).rev() {
        if a[i] != b[i] {
            return a[i].cmp(&b[i]);
        }
    }
    Ordering::Equal
}

#[inline(always)]
pub(crate) fn add_in_place(a: &mut [u64], b: &[u64]) -> u64 {
    debug_assert_eq!(a.len(), b.len());
    let mut carry = 0u64;
    for i in 0..a.len() {
        let s = (a[i] as u128) + (b[i] as u128) + (carry as u128);
        a[i] = s as u64;
        carry = (s >> 64) as u64;
    }
    carry
}

#[inline(always)]
pub(crate) fn sub_in_place(a: &mut [u64], b: &[u64]) -> u64 {
    debug_assert_eq!(a.len(), b.len());
    let mut borrow = 0u64;
    for i in 0..a.len() {
        let d = (a[i] as u128)
            .wrapping_sub(b[i] as u128)
            .wrapping_sub(borrow as u128);
        a[i] = d as u64;
        borrow = (d >> 127) as u64;
    }
    borrow
}

/// Fast symmetric squaring for fixed N >= 2 limbs.
#[inline(always)]
pub(crate) fn sqr_fast<const N: usize, const N2: usize>(x: &[u64; N]) -> [u64; N2] {
    let mut t = [0u64; N2];
    {
        let x0 = x[0] as u128;
        let mut c = 0u128;
        for j in 1..N {
            let s = x0 * (x[j] as u128) + c;
            t[j] = s as u64;
            c = s >> 64;
        }
        t[N] = c as u64;
    }
    for i in 1..(N - 1) {
        let xi = x[i] as u128;
        let mut c = 0u128;
        for j in (i + 1)..N {
            let s = (t[i + j] as u128) + xi * (x[j] as u128) + c;
            t[i + j] = s as u64;
            c = s >> 64;
        }
        t[i + N] = c as u64;
    }
    let x0 = x[0] as u128;
    let d0 = x0 * x0;
    t[0] = d0 as u64;
    let t1 = t[1];
    let s1 = ((t1 << 1) as u128) + (d0 >> 64);
    t[1] = s1 as u64;
    let mut sh = t1 >> 63;
    let mut carry = s1 >> 64;

    for i in 1..(N - 1) {
        let xi = x[i] as u128;
        let d = xi * xi;
        let te = t[2 * i];
        let to = t[2 * i + 1];
        let se = (te << 1) | sh;
        let so = (to << 1) | (te >> 63);
        sh = to >> 63;
        let s0 = (se as u128) + ((d as u64) as u128) + carry;
        t[2 * i] = s0 as u64;
        let s1 = (so as u128) + (d >> 64) + (s0 >> 64);
        t[2 * i + 1] = s1 as u64;
        carry = s1 >> 64;
    }
    {
        let xl = x[N - 1] as u128;
        let dl = xl * xl;
        let te = t[2 * N - 2];
        let se = (te << 1) | sh;
        let so = te >> 63;
        let s0 = (se as u128) + ((dl as u64) as u128) + carry;
        t[2 * N - 2] = s0 as u64;
        let s1 = (so as u128) + (dl >> 64) + (s0 >> 64);
        t[2 * N - 1] = s1 as u64;
    }
    t
}

/// Fast fixed-size schoolbook multiplication for N >= 2 limbs.
#[inline(always)]
pub(crate) fn mul_fast<const N: usize, const N2: usize>(a: &[u64; N], b: &[u64; N]) -> [u64; N2] {
    let mut t = [0u64; N2];
    {
        let a0 = a[0] as u128;
        let mut c = 0u128;
        for j in 0..N {
            let s = a0 * (b[j] as u128) + c;
            t[j] = s as u64;
            c = s >> 64;
        }
        t[N] = c as u64;
    }
    for i in 1..N {
        let ai = a[i] as u128;
        let mut c = 0u128;
        for j in 0..N {
            let s = (t[i + j] as u128) + ai * (b[j] as u128) + c;
            t[i + j] = s as u64;
            c = s >> 64;
        }
        t[i + N] = c as u64;
    }
    t
}

/// Inline core of overflow-free 2-way blocked CIOS Montgomery multiplication.
#[inline(always)]
pub(crate) fn mul_redc_cios2_inline<const N: usize, const CANON: bool>(
    a: &[u64; N],
    b: &[u64; N],
    m: &[u64; N],
    mip2: [u64; 2],
) -> [u64; N] {
    let mut t = [0u64; N];
    let mut t_hi = 0u64;
    let m0 = m[0] as u128;
    let inv0 = mip2[0];
    let inv1 = mip2[1];

    let mut i = 0usize;
    if (N & 1) != 0 {
        let bi = b[0] as u128;
        let mut c = 0u128;
        for j in 0..N {
            let s = (a[j] as u128) * bi + c;
            t[j] = s as u64;
            c = s >> 64;
        }
        let t_top = c as u64;
        let q = t[0].wrapping_mul(inv0) as u128;
        let mut c2 = ((t[0] as u128) + q * m0) >> 64;
        for j in 1..N {
            let s = (t[j] as u128) + q * (m[j] as u128) + c2;
            t[j - 1] = s as u64;
            c2 = s >> 64;
        }
        let s2 = (t_top as u128) + c2;
        t[N - 1] = s2 as u64;
        t_hi = (s2 >> 64) as u64;
        i = 1;
    }

    while i < N {
        let b0 = b[i] as u128;
        let b1 = b[i + 1] as u128;

        let mut c1 = 0u128;
        let p00 = (t[0] as u128) + (a[0] as u128) * b0;
        let t0 = p00 as u64;
        let mut c0 = p00 >> 64;
        t[0] = t0;
        for j in 1..N {
            let aj = a[j] as u128;
            let am = a[j - 1] as u128;
            let s0 = (t[j] as u128) + aj * b0 + c0;
            let s1 = (s0 as u64 as u128) + am * b1 + c1;
            t[j] = s1 as u64;
            c0 = s0 >> 64;
            c1 = s1 >> 64;
        }
        // Safe against u128 overflow: (t_hi + c0 + c1) <= 2*B - 1; adding a[N-1]*b1 can reach B^2.
        let (top_a, ov_a) = ((t_hi as u128) + c0 + c1).overflowing_add((a[N - 1] as u128) * b1);
        let top0 = top_a as u64;
        let top1 = (top_a >> 64) as u64;
        let top2 = ov_a as u64;

        let t1 = t[1];
        let qp = (t0 as u128) * (inv0 as u128);
        let q0 = qp as u64;
        let q1 = ((qp >> 64) as u64)
            .wrapping_add(t0.wrapping_mul(inv1))
            .wrapping_add(t1.wrapping_mul(inv0));
        let q0 = q0 as u128;
        let q1 = q1 as u128;

        let mut r0 = ((t0 as u128) + q0 * m0) >> 64;
        let s1_0 = (t1 as u128) + q0 * (m[1] as u128) + r0;
        r0 = s1_0 >> 64;
        let mut r1 = ((s1_0 as u64 as u128) + q1 * m0) >> 64;
        for j in 2..N {
            let mj = m[j] as u128;
            let mm = m[j - 1] as u128;
            let u0 = (t[j] as u128) + q0 * mj + r0;
            let u1 = (u0 as u64 as u128) + q1 * mm + r1;
            t[j - 2] = u1 as u64;
            r0 = u0 >> 64;
            r1 = u1 >> 64;
        }
        // Safe against u128 overflow: (top0 + r0 + r1) <= 3*(B - 1); adding q1*m[N-1] can exceed B^2 - 1.
        let (u_last0, ov_u) = ((top0 as u128) + r0 + r1).overflowing_add(q1 * (m[N - 1] as u128));
        t[N - 2] = u_last0 as u64;
        // Exact inductive bound guarantees next t < B^N + m < 2*B^N, so u_last1 < 2*B.
        let u_last1 =
            (top1 as u128) + (u_last0 >> 64) + (((top2 + (ov_u as u64)) as u128) << 64);
        t[N - 1] = u_last1 as u64;
        t_hi = (u_last1 >> 64) as u64;
        i += 2;
    }

    if CANON {
        if t_hi != 0
            || t[N - 1] > m[N - 1]
            || (t[N - 1] == m[N - 1] && cmp_slices(&t, m) != Ordering::Less)
        {
            sub_in_place(&mut t, m);
        }
    } else if t_hi != 0 {
        sub_in_place(&mut t, m);
    }
    t
}

/// Out-of-line wrapper for 2-way blocked CIOS Montgomery multiplication (keeps `pow_wide` loops
/// compact in L1 I-cache).
#[inline(never)]
pub(crate) fn mul_redc_cios2<const N: usize, const CANON: bool>(
    a: &[u64; N],
    b: &[u64; N],
    m: &[u64; N],
    mip2: [u64; 2],
) -> [u64; N] {
    mul_redc_cios2_inline::<N, CANON>(a, b, m, mip2)
}

/// Deferred-carry 2-way Montgomery reduction core (precomputes q0, q1 via -M^(-1) mod B^2).
#[inline(always)]
pub(crate) fn redc_2way_core<const N: usize, const N2: usize>(t: &mut [u64; N2], m: &[u64; N], mip2: [u64; 2]) {
    let m0 = m[0] as u128;
    let inv0 = mip2[0];
    let inv1 = mip2[1];
    let mut i = 0usize;
    if (N & 1) != 0 {
        let q = t[0].wrapping_mul(inv0) as u128;
        let mut c = ((t[0] as u128) + q * m0) >> 64;
        for j in 1..N {
            let s = (t[j] as u128) + q * (m[j] as u128) + c;
            t[j] = s as u64;
            c = s >> 64;
        }
        t[0] = c as u64;
        i = 1;
    }
    while i < N {
        let t0 = t[i];
        let t1 = t[i + 1];
        let p00 = (t0 as u128) * (inv0 as u128);
        let q0 = p00 as u64;
        let q1 = ((p00 >> 64) as u64)
            .wrapping_add(t0.wrapping_mul(inv1))
            .wrapping_add(t1.wrapping_mul(inv0));
        let q0 = q0 as u128;
        let q1 = q1 as u128;

        let mut c = ((t0 as u128) + q0 * m0) >> 64;
        for j in 1..N {
            let s = (t[i + j] as u128) + q0 * (m[j] as u128) + c;
            t[i + j] = s as u64;
            c = s >> 64;
        }
        t[i] = c as u64;

        let mut c = ((t[i + 1] as u128) + q1 * m0) >> 64;
        for j in 1..N {
            let s = (t[i + 1 + j] as u128) + q1 * (m[j] as u128) + c;
            t[i + 1 + j] = s as u64;
            c = s >> 64;
        }
        t[i + 1] = c as u64;
        i += 2;
    }
}

/// Explicitly unrolled 4-way deferred-carry Montgomery reduction core (for N = 4, 8, 12).
#[inline(always)]
pub(crate) fn redc_4way_unrolled<const N: usize, const N2: usize>(
    t: &mut [u64; N2],
    m: &[u64; N],
    inv4: [u64; 4],
) {
    let m0 = m[0] as u128;
    let inv0 = inv4[0];
    let inv1 = inv4[1];
    let inv2 = inv4[2];
    let inv3 = inv4[3];
    let mut i = 0usize;
    while i < N {
        let t0 = t[i];
        let t1 = t[i + 1];
        let t2 = t[i + 2];
        let t3 = t[i + 3];

        let p00 = (t0 as u128) * (inv0 as u128);
        let q0 = p00 as u64;
        let c1 = p00 >> 64;
        let (a1, ov1) = ((t0 as u128) * (inv1 as u128)).overflowing_add((t1 as u128) * (inv0 as u128));
        let (col1, ov1b) = a1.overflowing_add(c1);
        let q1 = col1 as u64;
        let c2 = (((ov1 as u128) + (ov1b as u128)) << 64) | (col1 >> 64);
        let a2a = ((t0 as u128) * (inv2 as u128)).wrapping_add((t1 as u128) * (inv1 as u128));
        let col2 = a2a.wrapping_add((t2 as u128) * (inv0 as u128)).wrapping_add(c2);
        let q2 = col2 as u64;
        let q3 = ((col2 >> 64) as u64)
            .wrapping_add(t0.wrapping_mul(inv3))
            .wrapping_add(t1.wrapping_mul(inv2))
            .wrapping_add(t2.wrapping_mul(inv1))
            .wrapping_add(t3.wrapping_mul(inv0));

        let q0 = q0 as u128;
        let mut c = ((t0 as u128) + q0 * m0) >> 64;
        for j in 1..N {
            let s = (t[i + j] as u128) + q0 * (m[j] as u128) + c;
            t[i + j] = s as u64;
            c = s >> 64;
        }
        t[i] = c as u64;

        let q1 = q1 as u128;
        let mut c = ((t[i + 1] as u128) + q1 * m0) >> 64;
        for j in 1..N {
            let s = (t[i + 1 + j] as u128) + q1 * (m[j] as u128) + c;
            t[i + 1 + j] = s as u64;
            c = s >> 64;
        }
        t[i + 1] = c as u64;

        let q2 = q2 as u128;
        let mut c = ((t[i + 2] as u128) + q2 * m0) >> 64;
        for j in 1..N {
            let s = (t[i + 2 + j] as u128) + q2 * (m[j] as u128) + c;
            t[i + 2 + j] = s as u64;
            c = s >> 64;
        }
        t[i + 2] = c as u64;

        let q3 = q3 as u128;
        let mut c = ((t[i + 3] as u128) + q3 * m0) >> 64;
        for j in 1..N {
            let s = (t[i + 3 + j] as u128) + q3 * (m[j] as u128) + c;
            t[i + 3 + j] = s as u64;
            c = s >> 64;
        }
        t[i + 3] = c as u64;

        i += 4;
    }
}

#[inline(always)]
pub(crate) fn redc_finish<const N: usize, const N2: usize>(x: &mut [u64; N], t: &[u64; N2], m: &[u64; N]) {
    let mut cy = 0u64;
    for i in 0..N {
        let s = (t[i] as u128) + (t[N + i] as u128) + (cy as u128);
        x[i] = s as u64;
        cy = (s >> 64) as u64;
    }
    if cy != 0 {
        sub_in_place(x, m);
    }
}

/// Finalize deferred-carry REDC to a canonical residue in `[0, m)` (assumes pre-REDC input `< m * B^N`).
#[inline(always)]
pub(crate) fn redc_finish_canon<const N: usize, const N2: usize>(x: &mut [u64; N], t: &[u64; N2], m: &[u64; N]) {
    let mut cy = 0u64;
    for i in 0..N {
        let s = (t[i] as u128) + (t[N + i] as u128) + (cy as u128);
        x[i] = s as u64;
        cy = (s >> 64) as u64;
    }
    if cy != 0 || x[N - 1] > m[N - 1] || (x[N - 1] == m[N - 1] && cmp_slices(x, m) != Ordering::Less) {
        sub_in_place(x, m);
    }
}

/// One-pass fused in-place x <- (b * x) mod M (non-canonical < B^N), using precomputed reciprocal.
#[inline(always)]
fn mul1_fixed<const N: usize, const SHIFT1: bool>(
    x: &mut [u64; N],
    b: u64,
    m: &[u64; N],
    d1: u64,
    v1: u64,
    m_hi: u64,
) {
    let q = if !SHIFT1 {
        let mut top =
            (b as u128) * (x[N - 1] as u128) + (((b as u128) * (x[N - 2] as u128)) >> 64);
        let mut u1 = (top >> 64) as u64;
        if d1 != 0 && u1 >= m_hi {
            if x[N - 1] > m_hi || (x[N - 1] == m_hi && cmp_slices(x, m) != Ordering::Less) {
                sub_in_place(x, m);
                top = (b as u128) * (x[N - 1] as u128)
                    + (((b as u128) * (x[N - 2] as u128)) >> 64);
                u1 = (top >> 64) as u64;
            }
        }
        if d1 == 0 {
            u1
        } else {
            (((u1 as u128) * (v1 as u128) + top) >> 64) as u64
        }
    } else {
        while x[N - 1] > m_hi || (x[N - 1] == m_hi && cmp_slices(x, m) != Ordering::Less) {
            sub_in_place(x, m);
        }
        let p_hi = (b as u128) * (x[N - 1] as u128);
        let p_mid = (b as u128) * (x[N - 2] as u128);
        let raw = p_hi + (p_mid >> 64);
        let top = (raw << 1) | (((p_mid as u64) >> 63) as u128);
        let u1 = (top >> 64) as u64;
        if d1 == 0 {
            u1
        } else {
            (((u1 as u128) * (v1 as u128) + top) >> 64) as u64
        }
    };

    let mut ca = 0u64;
    let mut cs = 0u64;
    let b128 = b as u128;
    let q128 = q as u128;
    for i in 0..N {
        let pa = b128 * (x[i] as u128) + (ca as u128);
        let ps = q128 * (m[i] as u128) + (cs as u128);
        let (d, borrow) = (pa as u64).overflowing_sub(ps as u64);
        x[i] = d;
        ca = (pa >> 64) as u64;
        cs = ((ps >> 64) as u64) + (borrow as u64);
    }
    let mut rem_top = ca - cs;
    while rem_top != 0 {
        rem_top -= sub_in_place(x, m);
    }
}

/// Build odd-power 1-limb table `[b^1, b^3, ..., b^(2^w - 1)]` when `b <= 2_642_245`.
#[inline]
pub(crate) fn build_small_base_window(b: u64) -> (usize, [u64; 32]) {
    let mut tab = [0u64; 32];
    let w: usize = if b == 2 {
        6
    } else if b == 3 {
        5
    } else if b <= 17 {
        4
    } else if b <= 565 {
        3
    } else {
        2
    };
    let count = 1usize << (w - 1);
    let b2 = b * b;
    tab[0] = b;
    for idx in 1..count {
        tab[idx] = tab[idx - 1] * b2;
    }
    (w, tab)
}

#[inline(always)]
pub(crate) fn get_bit(e: &[u64], idx: usize) -> u64 {
    (e[idx >> 6] >> (idx & 63)) & 1
}

#[inline(always)]
pub(crate) fn exp_bit_len(e: &[u64]) -> usize {
    let mut top = e.len();
    while top > 0 && e[top - 1] == 0 {
        top -= 1;
    }
    if top == 0 {
        return 0;
    }
    (top - 1) * 64 + (64 - e[top - 1].leading_zeros() as usize)
}

macro_rules! impl_fixed_kernel {
    ($fn_bin:ident, $fn_win:ident, $N:expr, $N2:expr, $use_4way:expr) => {
        /// Compact binary ladder hot path (single inlined sqr+redc loop body).
        #[inline(never)]
        fn $fn_bin<const SHIFT1: bool>(
            m_slice: &[u64],
            r_mod_m: &[u64],
            inv4: [u64; 4],
            d1: u64,
            v1: u64,
            b: u64,
            e: &[u64],
            out: &mut [u64],
        ) {
            let mut m = [0u64; $N];
            m.copy_from_slice(m_slice);
            let m_hi = m[$N - 1];
            let mip2 = [inv4[0], inv4[1]];

            let mut x = [0u64; $N];
            x.copy_from_slice(r_mod_m);
            mul1_fixed::<$N, SHIFT1>(&mut x, b, &m, d1, v1, m_hi);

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
                    let mut t = sqr_fast::<$N, $N2>(&x);
                    if $use_4way {
                        redc_4way_unrolled::<$N, $N2>(&mut t, &m, inv4);
                    } else {
                        redc_2way_core::<$N, $N2>(&mut t, &m, mip2);
                    }
                    redc_finish::<$N, $N2>(&mut x, &t, &m);
                    if bit {
                        mul1_fixed::<$N, SHIFT1>(&mut x, b, &m, d1, v1, m_hi);
                    }
                }
                if li == 0 {
                    break;
                }
                li -= 1;
                w = e[li];
                bits = 64;
            }

            let mut t = [0u64; $N2];
            t[..$N].copy_from_slice(&x);
            redc_2way_core::<$N, $N2>(&mut t, &m, mip2);
            redc_finish::<$N, $N2>(&mut x, &t, &m);
            while x[$N - 1] > m_hi || (x[$N - 1] == m_hi && cmp_slices(&x, &m) != Ordering::Less) {
                sub_in_place(&mut x, &m);
            }
            out.copy_from_slice(&x);
        }

        /// Separate small-base 1-limb sliding window path (b <= 2_642_245).
        #[inline(never)]
        fn $fn_win<const SHIFT1: bool>(
            m_slice: &[u64],
            r_mod_m: &[u64],
            inv4: [u64; 4],
            d1: u64,
            v1: u64,
            b: u64,
            e: &[u64],
            out: &mut [u64],
        ) {
            let mut m = [0u64; $N];
            m.copy_from_slice(m_slice);
            let m_hi = m[$N - 1];
            let mip2 = [inv4[0], inv4[1]];

            let mut x = [0u64; $N];
            x.copy_from_slice(r_mod_m);

            let (w_win, tab) = build_small_base_window(b);
            let ebits = exp_bit_len(e);
            let mut pos = ebits as isize - 1;
            let mut started = false;
            while pos >= 0 {
                if get_bit(e, pos as usize) == 0 {
                    let mut t = sqr_fast::<$N, $N2>(&x);
                    if $use_4way {
                        redc_4way_unrolled::<$N, $N2>(&mut t, &m, inv4);
                    } else {
                        redc_2way_core::<$N, $N2>(&mut t, &m, mip2);
                    }
                    redc_finish::<$N, $N2>(&mut x, &t, &m);
                    pos -= 1;
                } else {
                    let mut end = (pos - (w_win as isize) + 1).max(0);
                    while get_bit(e, end as usize) == 0 {
                        end += 1;
                    }
                    let len = (pos - end + 1) as usize;
                    let mut val = 0usize;
                    let mut k = pos;
                    while k >= end {
                        val = (val << 1) | (get_bit(e, k as usize) as usize);
                        k -= 1;
                    }
                    if started {
                        for _ in 0..len {
                            let mut t = sqr_fast::<$N, $N2>(&x);
                            if $use_4way {
                                redc_4way_unrolled::<$N, $N2>(&mut t, &m, inv4);
                            } else {
                                redc_2way_core::<$N, $N2>(&mut t, &m, mip2);
                            }
                            redc_finish::<$N, $N2>(&mut x, &t, &m);
                        }
                    } else {
                        started = true;
                    }
                    mul1_fixed::<$N, SHIFT1>(&mut x, tab[val >> 1], &m, d1, v1, m_hi);
                    pos = end - 1;
                }
            }

            let mut t = [0u64; $N2];
            t[..$N].copy_from_slice(&x);
            redc_2way_core::<$N, $N2>(&mut t, &m, mip2);
            redc_finish::<$N, $N2>(&mut x, &t, &m);
            while x[$N - 1] > m_hi || (x[$N - 1] == m_hi && cmp_slices(&x, &m) != Ordering::Less) {
                sub_in_place(&mut x, &m);
            }
            out.copy_from_slice(&x);
        }
    };
}

impl_fixed_kernel!(pow_2_bin, pow_2_win, 2, 4, false);
impl_fixed_kernel!(pow_3_bin, pow_3_win, 3, 6, false);
impl_fixed_kernel!(pow_4_bin, pow_4_win, 4, 8, true);
impl_fixed_kernel!(pow_5_bin, pow_5_win, 5, 10, false);
impl_fixed_kernel!(pow_6_bin, pow_6_win, 6, 12, false);
impl_fixed_kernel!(pow_7_bin, pow_7_win, 7, 14, false);
impl_fixed_kernel!(pow_8_bin, pow_8_win, 8, 16, true);
impl_fixed_kernel!(pow_9_bin, pow_9_win, 9, 18, false);
impl_fixed_kernel!(pow_10_bin, pow_10_win, 10, 20, false);
impl_fixed_kernel!(pow_11_bin, pow_11_win, 11, 22, false);
impl_fixed_kernel!(pow_12_bin, pow_12_win, 12, 24, true);
impl_fixed_kernel!(pow_13_bin, pow_13_win, 13, 26, false);
impl_fixed_kernel!(pow_14_bin, pow_14_win, 14, 28, false);
impl_fixed_kernel!(pow_15_bin, pow_15_win, 15, 30, false);
impl_fixed_kernel!(pow_16_bin, pow_16_win, 16, 32, false);

pub(crate) fn pow_small_dispatch(
    m: &[u64],
    r_mod_m: &[u64],
    inv4: [u64; 4],
    d1: u64,
    v1: u64,
    shift1: bool,
    b: u64,
    e: &[u64],
    out: &mut [u64],
) {
    let use_win = b <= 2_642_245;
    macro_rules! go {
        ($fbin:ident, $fwin:ident) => {
            if !use_win {
                if !shift1 {
                    $fbin::<false>(m, r_mod_m, inv4, d1, v1, b, e, out);
                } else {
                    $fbin::<true>(m, r_mod_m, inv4, d1, v1, b, e, out);
                }
            } else if !shift1 {
                $fwin::<false>(m, r_mod_m, inv4, d1, v1, b, e, out);
            } else {
                $fwin::<true>(m, r_mod_m, inv4, d1, v1, b, e, out);
            }
        };
    }
    match m.len() {
        2 => go!(pow_2_bin, pow_2_win),
        3 => go!(pow_3_bin, pow_3_win),
        4 => go!(pow_4_bin, pow_4_win),
        5 => go!(pow_5_bin, pow_5_win),
        6 => go!(pow_6_bin, pow_6_win),
        7 => go!(pow_7_bin, pow_7_win),
        8 => go!(pow_8_bin, pow_8_win),
        9 => go!(pow_9_bin, pow_9_win),
        10 => go!(pow_10_bin, pow_10_win),
        11 => go!(pow_11_bin, pow_11_win),
        12 => go!(pow_12_bin, pow_12_win),
        13 => go!(pow_13_bin, pow_13_win),
        14 => go!(pow_14_bin, pow_14_win),
        15 => go!(pow_15_bin, pow_15_win),
        16 => go!(pow_16_bin, pow_16_win),
        _ => unreachable!(),
    }
}
