//! High-speed quadratic extension arithmetic in `Z_N[x] / (x^2 - c)` on canonical Montgomery
//! residues, where `c = ±c_abs` has a one-limb (`u64`) magnitude.
//!
//! Dispatches to the empirically fastest strategy at every limb count (from `ablate_quad` and
//! `ablate_quad2`):
//! - `sqr_quadratic_small_c`:
//!   - `c == 0`: `(a^2, 2 a b)` (1 sqr + 1 mul).
//!   - `c == -1`: `((a + b)(a - b), 2 a b)` (2 muls, zero scaling).
//!   - `c == +1`: `((a + b)^2 - 2 a b, 2 a b)` (1 sqr + 1 mul, zero scaling).
//!   - `2 <= k <= 16` (`k != 12`): pure-Rust fixed-size S2 (`2 S + 1 M_cios2 + 2 R` with lazy
//!     reduction of `a^2 ± c_abs * b^2`).
//!   - `k == 12`: pure-Rust fixed-size S1 (`2 M_cios2 + 2 R`, `(a+b)(a+cb)` and `ab`).
//!   - `k >= 17`: S1 (`2 M + 2 R`, `(a+b)(a+cb)` and `ab` with corrections), which beats both
//!     `2 S + 1 M` and `3 S` by 10–20% across 1536..16384 bits.
//! - `mul_quadratic_small_c`:
//!   - `2 <= k <= 6`: pure-Rust fixed-size `M_lazy4` (`4 M + 2 R` with lazy reduction).
//!   - `7 <= k <= 16`: pure-Rust fixed-size `M_kara_lazy` (Karatsuba `3 M + 2 R` with lazy reduction).
//!   - `k >= 17`: `M_kara_lazy` (Karatsuba `3 M + 2 R` with lazy reduction), beating `3 M + 3 R`
//!     by 10–23% and `4 M + 2 R` by 5–15%.

use crate::mont::{estimate_q_k1, reduce_k1_mod_n, MontScratch};
use crate::small::{
    add_in_place, cmp_slices, exp_bit_len, get_bit, mul_fast, mul_redc_cios2_inline,
    redc_2way_core, redc_4way_unrolled, redc_finish_canon, sqr_fast, sub_in_place,
};
use crate::Modulus;
use std::cmp::Ordering;

// ---- Pure-Rust zero-FFI fixed-size building blocks for 2 <= N <= 16 ----

#[inline(always)]
fn add_mod_fixed<const N: usize>(a: &[u64; N], b: &[u64; N], m: &[u64; N]) -> [u64; N] {
    let mut r = [0u64; N];
    let mut cy = 0u64;
    for i in 0..N {
        let s = (a[i] as u128) + (b[i] as u128) + (cy as u128);
        r[i] = s as u64;
        cy = (s >> 64) as u64;
    }
    if cy != 0
        || r[N - 1] > m[N - 1]
        || (r[N - 1] == m[N - 1] && cmp_slices(&r, m) != Ordering::Less)
    {
        sub_in_place(&mut r, m);
    }
    r
}

#[inline(always)]
fn sub_mod_fixed<const N: usize>(a: &[u64; N], b: &[u64; N], m: &[u64; N]) -> [u64; N] {
    let mut r = [0u64; N];
    let mut bw = 0u64;
    for i in 0..N {
        let d = (a[i] as u128)
            .wrapping_sub(b[i] as u128)
            .wrapping_sub(bw as u128);
        r[i] = d as u64;
        bw = (d >> 127) as u64;
    }
    if bw != 0 {
        add_in_place(&mut r, m);
    }
    r
}

#[inline(always)]
fn double_mod_fixed<const N: usize>(a: &[u64; N], m: &[u64; N]) -> [u64; N] {
    let mut r = [0u64; N];
    let mut cy = 0u64;
    for i in 0..N {
        let v = a[i];
        r[i] = (v << 1) | cy;
        cy = v >> 63;
    }
    if cy != 0
        || r[N - 1] > m[N - 1]
        || (r[N - 1] == m[N - 1] && cmp_slices(&r, m) != Ordering::Less)
    {
        sub_in_place(&mut r, m);
    }
    r
}

#[inline(always)]
fn mul_u64_mod_fixed<const N: usize>(
    a: &[u64; N],
    c: u64,
    m: &[u64; N],
    n_lz: u32,
    n_d1: u64,
    n_v1: u64,
) -> [u64; N] {
    match c {
        0 => return [0u64; N],
        1 => return *a,
        2 => return double_mod_fixed(a, m),
        3 => {
            let d = double_mod_fixed(a, m);
            return add_mod_fixed(&d, a, m);
        }
        4 => {
            let d = double_mod_fixed(a, m);
            return double_mod_fixed(&d, m);
        }
        _ => {}
    }
    let mut t = [0u64; N];
    let c128 = c as u128;
    let mut ca = 0u128;
    for i in 0..N {
        let p = (a[i] as u128) * c128 + ca;
        t[i] = p as u64;
        ca = p >> 64;
    }
    let mut top = ca as u64;
    let q = estimate_q_k1(&t, top, n_lz, n_d1, n_v1);
    let q128 = q as u128;
    let mut cs = 0u64;
    for i in 0..N {
        let ps = q128 * (m[i] as u128) + (cs as u128);
        let (d, bw) = t[i].overflowing_sub(ps as u64);
        t[i] = d;
        cs = ((ps >> 64) as u64) + (bw as u64);
    }
    top -= cs;
    let m_hi = m[N - 1];
    while top != 0 || t[N - 1] > m_hi || (t[N - 1] == m_hi && cmp_slices(&t, m) != Ordering::Less) {
        top -= sub_in_place(&mut t, m);
    }
    t
}

#[inline(always)]
fn reduce_hi_fixed<const N: usize, const N2: usize>(
    t: &mut [u64; N2],
    mut top: u64,
    m: &[u64; N],
    n_lz: u32,
    n_d1: u64,
    n_v1: u64,
) {
    let m_hi = m[N - 1];
    if top == 0
        && (t[N2 - 1] < m_hi
            || (t[N2 - 1] == m_hi && cmp_slices(&t[N..N2], m) == Ordering::Less))
    {
        return;
    }
    if top <= 1 {
        let bw = sub_in_place(&mut t[N..N2], m);
        top -= bw;
        if top == 0
            && (t[N2 - 1] < m_hi
                || (t[N2 - 1] == m_hi && cmp_slices(&t[N..N2], m) == Ordering::Less))
        {
            return;
        }
    }
    let q = estimate_q_k1(&t[N..N2], top, n_lz, n_d1, n_v1);
    let q128 = q as u128;
    let mut cs = 0u64;
    for i in 0..N {
        let ps = q128 * (m[i] as u128) + (cs as u128);
        let (d, bw) = t[N + i].overflowing_sub(ps as u64);
        t[N + i] = d;
        cs = ((ps >> 64) as u64) + (bw as u64);
    }
    top -= cs;
    while top != 0
        || t[N2 - 1] > m_hi
        || (t[N2 - 1] == m_hi && cmp_slices(&t[N..N2], m) != Ordering::Less)
    {
        top -= sub_in_place(&mut t[N..N2], m);
    }
}

/// Fused `acc = (acc ± c_abs * b2)` on `2N`-limb double-length values (`acc, b2 < N^2 < N*B^N`),
/// returning the top carry limb `top` (with `acc + top*B^(2N) < B * N * B^N`).
#[inline(always)]
fn add_mul_c_fixed<const N: usize, const N2: usize>(
    acc: &mut [u64; N2],
    b2: &[u64; N2],
    c_abs: u64,
    c_neg: bool,
    m: &[u64; N],
    n_lz: u32,
    n_d1: u64,
    n_v1: u64,
) -> u64 {
    if c_abs == 0 {
        return 0;
    }
    if !c_neg {
        if c_abs == 1 {
            return add_in_place(acc, b2);
        }
        let c128 = c_abs as u128;
        let mut cy = 0u128;
        for i in 0..N2 {
            let s = (acc[i] as u128) + (b2[i] as u128) * c128 + cy;
            acc[i] = s as u64;
            cy = s >> 64;
        }
        cy as u64
    } else {
        let bw = if c_abs == 1 {
            sub_in_place(acc, b2)
        } else {
            let c128 = c_abs as u128;
            let mut b = 0u64;
            for i in 0..N2 {
                let p = (b2[i] as u128) * c128 + (b as u128);
                let (d, o) = acc[i].overflowing_sub(p as u64);
                acc[i] = d;
                b = ((p >> 64) as u64) + (o as u64);
            }
            b
        };
        if bw == 0 {
            return 0;
        }
        // Recover borrow using (N2 + 1)-limb arithmetic: top = (0 - bw) mod B with borrow 1.
        let mut top = 0u64.wrapping_sub(bw);
        let c0 = add_in_place(&mut acc[N..N2], m);
        let (nt, c1) = top.overflowing_add(c0);
        top = nt;
        if c1 {
            return top;
        }
        // General recovery via top 3 limbs of neg_hi = B^(N+1) - (top, acc[N..N2]).
        let low_nz = acc[N..(N2 - 2)].iter().any(|&w| w != 0);
        let mut bb = low_nz as u64;
        let d_km2 = 0u128
            .wrapping_sub(acc[N2 - 2] as u128)
            .wrapping_sub(bb as u128);
        let nh_km2 = d_km2 as u64;
        bb = (d_km2 >> 127) as u64;
        let d_km1 = 0u128
            .wrapping_sub(acc[N2 - 1] as u128)
            .wrapping_sub(bb as u128);
        let nh_km1 = d_km1 as u64;
        bb = (d_km1 >> 127) as u64;
        let nh_k = 0u64.wrapping_sub(top).wrapping_sub(bb);

        let (u1, u0) = if n_lz == 0 {
            (nh_k, nh_km1)
        } else {
            let rsh = 64 - n_lz;
            let u1 = (nh_k << n_lz) | (nh_km1 >> rsh);
            let u0 = (nh_km1 << n_lz) | (nh_km2 >> rsh);
            (u1, u0)
        };
        let q = if n_d1 == 0 {
            u1
        } else {
            let u10 = ((u1 as u128) << 64) | (u0 as u128);
            (((u1 as u128) * (n_v1 as u128) + u10) >> 64) as u64
        };
        let q128 = q as u128;
        let mut ca = 0u128;
        for i in 0..N {
            let s = (acc[N + i] as u128) + q128 * (m[i] as u128) + ca;
            acc[N + i] = s as u64;
            ca = s >> 64;
        }
        let (nt2, mut done) = top.overflowing_add(ca as u64);
        top = nt2;
        while !done {
            let cc = add_in_place(&mut acc[N..N2], m);
            let (nt3, o3) = top.overflowing_add(cc);
            top = nt3;
            done = o3;
        }
        top
    }
}

#[inline(always)]
fn redc_fixed_canon<const N: usize, const N2: usize, const USE_4WAY: bool>(
    t: &mut [u64; N2],
    top: u64,
    m: &[u64; N],
    inv4: [u64; 4],
    n_lz: u32,
    n_d1: u64,
    n_v1: u64,
) -> [u64; N] {
    reduce_hi_fixed::<N, N2>(t, top, m, n_lz, n_d1, n_v1);
    if USE_4WAY {
        redc_4way_unrolled::<N, N2>(t, m, inv4);
    } else {
        redc_2way_core::<N, N2>(t, m, [inv4[0], inv4[1]]);
    }
    let mut x = [0u64; N];
    redc_finish_canon::<N, N2>(&mut x, t, m);
    x
}

/// Fixed-size `sqr_quadratic_small_c` for `2 <= N <= 16`.
/// `USE_S1`: false -> S2 (`2 S + 1 M_cios2 + 2 R` lazy); true -> S1 (`2 M_cios2 + 2 R`).
#[inline(never)]
fn sqr_quad_fixed<const N: usize, const N2: usize, const USE_4WAY: bool, const USE_S1: bool>(
    a_s: &[u64],
    b_s: &[u64],
    c_abs: u64,
    c_neg: bool,
    n_s: &[u64],
    inv4: [u64; 4],
    n_lz: u32,
    n_d1: u64,
    n_v1: u64,
    oa: &mut [u64],
    ob: &mut [u64],
) {
    let mut a = [0u64; N];
    let mut b = [0u64; N];
    let mut m = [0u64; N];
    a.copy_from_slice(a_s);
    b.copy_from_slice(b_s);
    m.copy_from_slice(n_s);
    let mip2 = [inv4[0], inv4[1]];

    // Special c = 0, c = -1, c = +1 fast paths
    if c_abs == 0 {
        let mut da = sqr_fast::<N, N2>(&a);
        let ra = redc_fixed_canon::<N, N2, USE_4WAY>(&mut da, 0, &m, inv4, n_lz, n_d1, n_v1);
        let ab = mul_redc_cios2_inline::<N, true>(&a, &b, &m, mip2);
        let rb = double_mod_fixed(&ab, &m);
        oa.copy_from_slice(&ra);
        ob.copy_from_slice(&rb);
        return;
    }
    if c_abs == 1 {
        if c_neg {
            // c = -1: (a+b)(a-b) and 2ab
            let t1 = add_mod_fixed(&a, &b, &m);
            let t2 = sub_mod_fixed(&a, &b, &m);
            let ra = mul_redc_cios2_inline::<N, true>(&t1, &t2, &m, mip2);
            let ab = mul_redc_cios2_inline::<N, true>(&a, &b, &m, mip2);
            let rb = double_mod_fixed(&ab, &m);
            oa.copy_from_slice(&ra);
            ob.copy_from_slice(&rb);
            return;
        } else {
            // c = +1: (a+b)^2 - 2ab and 2ab (1 S + 1 M)
            let s = add_mod_fixed(&a, &b, &m);
            let mut ds = sqr_fast::<N, N2>(&s);
            let s2 = redc_fixed_canon::<N, N2, USE_4WAY>(&mut ds, 0, &m, inv4, n_lz, n_d1, n_v1);
            let ab = mul_redc_cios2_inline::<N, true>(&a, &b, &m, mip2);
            let rb = double_mod_fixed(&ab, &m);
            let ra = sub_mod_fixed(&s2, &rb, &m);
            oa.copy_from_slice(&ra);
            ob.copy_from_slice(&rb);
            return;
        }
    }

    if USE_S1 {
        let ab = mul_redc_cios2_inline::<N, true>(&a, &b, &m, mip2);
        let t1 = add_mod_fixed(&a, &b, &m);
        let cb = mul_u64_mod_fixed(&b, c_abs, &m, n_lz, n_d1, n_v1);
        let t2 = if c_neg {
            sub_mod_fixed(&a, &cb, &m)
        } else {
            add_mod_fixed(&a, &cb, &m)
        };
        let p = mul_redc_cios2_inline::<N, true>(&t1, &t2, &m, mip2);
        let ra = if c_neg {
            let corr = mul_u64_mod_fixed(&ab, c_abs - 1, &m, n_lz, n_d1, n_v1);
            add_mod_fixed(&p, &corr, &m)
        } else if c_abs < u64::MAX {
            let corr = mul_u64_mod_fixed(&ab, c_abs + 1, &m, n_lz, n_d1, n_v1);
            sub_mod_fixed(&p, &corr, &m)
        } else {
            let corr = mul_u64_mod_fixed(&ab, c_abs, &m, n_lz, n_d1, n_v1);
            let tmp = sub_mod_fixed(&p, &corr, &m);
            sub_mod_fixed(&tmp, &ab, &m)
        };
        let rb = double_mod_fixed(&ab, &m);
        oa.copy_from_slice(&ra);
        ob.copy_from_slice(&rb);
    } else {
        // S2: 2 S + 1 M_cios2 + 2 R (lazy)
        let mut da = sqr_fast::<N, N2>(&a);
        let db = sqr_fast::<N, N2>(&b);
        let top = add_mul_c_fixed::<N, N2>(&mut da, &db, c_abs, c_neg, &m, n_lz, n_d1, n_v1);
        let ra = redc_fixed_canon::<N, N2, USE_4WAY>(&mut da, top, &m, inv4, n_lz, n_d1, n_v1);
        let ab = mul_redc_cios2_inline::<N, true>(&a, &b, &m, mip2);
        let rb = double_mod_fixed(&ab, &m);
        oa.copy_from_slice(&ra);
        ob.copy_from_slice(&rb);
    }
}

/// Fixed-size `mul_quadratic_small_c` for `2 <= N <= 16`.
/// `USE_KARA`: false -> `M_lazy4` (`4 M + 2 R`, `N <= 6`); true -> `M_kara_lazy` (`3 M + 2 R`, `7 <= N <= 16`).
#[inline(never)]
fn mul_quad_fixed<const N: usize, const N2: usize, const USE_4WAY: bool, const USE_KARA: bool>(
    a_s: &[u64],
    b_s: &[u64],
    d_s: &[u64],
    e_s: &[u64],
    c_abs: u64,
    c_neg: bool,
    n_s: &[u64],
    inv4: [u64; 4],
    n_lz: u32,
    n_d1: u64,
    n_v1: u64,
    oa: &mut [u64],
    ob: &mut [u64],
) {
    let mut a = [0u64; N];
    let mut b = [0u64; N];
    let mut d = [0u64; N];
    let mut e = [0u64; N];
    let mut m = [0u64; N];
    a.copy_from_slice(a_s);
    b.copy_from_slice(b_s);
    d.copy_from_slice(d_s);
    e.copy_from_slice(e_s);
    m.copy_from_slice(n_s);

    if !USE_KARA {
        let mut dad = mul_fast::<N, N2>(&a, &d);
        let dbe = mul_fast::<N, N2>(&b, &e);
        let top_a = add_mul_c_fixed::<N, N2>(&mut dad, &dbe, c_abs, c_neg, &m, n_lz, n_d1, n_v1);
        let ra = redc_fixed_canon::<N, N2, USE_4WAY>(&mut dad, top_a, &m, inv4, n_lz, n_d1, n_v1);

        let mut dae = mul_fast::<N, N2>(&a, &e);
        let dbd = mul_fast::<N, N2>(&b, &d);
        let top_b = add_in_place(&mut dae, &dbd);
        let rb = redc_fixed_canon::<N, N2, USE_4WAY>(&mut dae, top_b, &m, inv4, n_lz, n_d1, n_v1);
        oa.copy_from_slice(&ra);
        ob.copy_from_slice(&rb);
    } else {
        let mut dad = mul_fast::<N, N2>(&a, &d);
        let dbe = mul_fast::<N, N2>(&b, &e);
        let ab = add_mod_fixed(&a, &b, &m);
        let de = add_mod_fixed(&d, &e, &m);
        let mut dm = mul_fast::<N, N2>(&ab, &de);

        // dm = ab * de - dad - dbe; since dad, dbe, ab*de < N^2 < N * B^N, each borrow is
        // cancelled by exactly one addition of N to dm[N..N2], leaving dm < N * B^N!
        if sub_in_place(&mut dm, &dad) != 0 {
            let cy = add_in_place(&mut dm[N..N2], &m);
            debug_assert_eq!(cy, 1);
        }
        if sub_in_place(&mut dm, &dbe) != 0 {
            let cy = add_in_place(&mut dm[N..N2], &m);
            debug_assert_eq!(cy, 1);
        }
        let top_a = add_mul_c_fixed::<N, N2>(&mut dad, &dbe, c_abs, c_neg, &m, n_lz, n_d1, n_v1);
        let ra = redc_fixed_canon::<N, N2, USE_4WAY>(&mut dad, top_a, &m, inv4, n_lz, n_d1, n_v1);
        let rb = redc_fixed_canon::<N, N2, USE_4WAY>(&mut dm, 0, &m, inv4, n_lz, n_d1, n_v1);
        oa.copy_from_slice(&ra);
        ob.copy_from_slice(&rb);
    }
}

impl Modulus {
    /// Compute `(out_a, out_b) = (a + b x)^2` in `Z_N[x] / (x^2 - c)`, where `c = -c_abs` if
    /// `c_neg` else `+c_abs`, on canonical Montgomery residues `a, b < N`.
    ///
    /// Produces canonical Montgomery residues `out_a, out_b < N` with zero heap allocation.
    pub fn sqr_quadratic_small_c(
        &self,
        a: &[u64],
        b: &[u64],
        c_abs: u64,
        c_neg: bool,
        out_a: &mut [u64],
        out_b: &mut [u64],
        scratch: &mut MontScratch,
    ) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert_eq!(b.len(), k);
        debug_assert_eq!(out_a.len(), k);
        debug_assert_eq!(out_b.len(), k);
        debug_assert!(scratch.limbs() >= k);

        macro_rules! go_small {
            ($N:expr, $N2:expr, $u4:expr, $s1:expr) => {{
                sqr_quad_fixed::<$N, $N2, $u4, $s1>(
                    a, b, c_abs, c_neg, &self.n, self.n_inv4, self.n_lz, self.n_d1, self.n_v1,
                    out_a, out_b,
                );
                return;
            }};
        }
        match k {
            2 => go_small!(2, 4, false, false),
            3 => go_small!(3, 6, false, false),
            4 => go_small!(4, 8, true, false),
            5 => go_small!(5, 10, false, false),
            6 => go_small!(6, 12, false, false),
            7 => go_small!(7, 14, false, false),
            8 => go_small!(8, 16, true, false),
            9 => go_small!(9, 18, false, false),
            10 => go_small!(10, 20, false, false),
            11 => go_small!(11, 22, false, false),
            12 => go_small!(12, 24, true, true),
            13 => go_small!(13, 26, false, false),
            14 => go_small!(14, 28, false, false),
            15 => go_small!(15, 30, false, false),
            16 => go_small!(16, 32, false, false),
            _ => {}
        }

        // k >= 17: S1 (2 M + 2 R) wins decisively across 1536..16384 bits (with c = 0, ±1 fast paths).
        let base = scratch.base_ptr();
        let t_off = scratch.t_off();
        let d_off = scratch.d_off();
        unsafe {
            let t0 = std::slice::from_raw_parts_mut(base.add(t_off[0]), k);
            let t1 = std::slice::from_raw_parts_mut(base.add(t_off[1]), k);
            let t2 = std::slice::from_raw_parts_mut(base.add(t_off[2]), k);
            let t3 = std::slice::from_raw_parts_mut(base.add(t_off[3]), k + 1);
            let d0 = std::slice::from_raw_parts_mut(base.add(d_off[0]), 2 * k + 1);

            if c_abs == 0 {
                self.sqr_unreduced(a, d0);
                self.reduce_prechecked_double(d0, out_a);
                self.mul_unreduced(a, b, d0);
                self.reduce_prechecked_double(d0, t0);
                self.mont_double(t0, out_b);
                return;
            }
            if c_abs == 1 {
                if c_neg {
                    self.mont_add(a, b, t1);
                    self.mont_sub(a, b, t2);
                    self.mul_unreduced(t1, t2, d0);
                    self.reduce_prechecked_double(d0, out_a);
                    self.mul_unreduced(a, b, d0);
                    self.reduce_prechecked_double(d0, t0);
                    self.mont_double(t0, out_b);
                    return;
                } else {
                    self.mont_add(a, b, t1);
                    self.sqr_unreduced(t1, d0);
                    self.reduce_prechecked_double(d0, t2);
                    self.mul_unreduced(a, b, d0);
                    self.reduce_prechecked_double(d0, t0);
                    self.mont_double(t0, out_b);
                    self.mont_sub(t2, out_b, out_a);
                    return;
                }
            }

            // Fast c = +2 S1: avoids 2 redundant modular doublings per squaring.
            if !c_neg && c_abs == 2 {
                self.mul_unreduced(a, b, d0);
                self.reduce_prechecked_double(d0, t0); // t0 = ab
                self.mont_double(t0, out_b); // out_b = 2*ab

                self.mont_add(a, b, t1); // t1 = a + b
                self.mont_add(t1, b, &mut t3[..k]); // t3 = a + 2*b
                self.mul_unreduced(t1, &t3[..k], d0);
                self.reduce_prechecked_double(d0, t2); // t2 = (a+b)(a+2b)

                self.mont_add(out_b, t0, t1); // t1 = 3*ab
                self.mont_sub(t2, t1, out_a);
                return;
            }

            // General S1: ab = a*b, p = (a + b)(a + c*b), out_a = p - (1 + c)*ab, out_b = 2*ab.
            self.mul_unreduced(a, b, d0);
            self.reduce_prechecked_double(d0, t0); // t0 = ab
            self.mont_double(t0, out_b); // out_b = 2*ab

            self.mont_add(a, b, t1); // t1 = a + b
            self.mul_u64_into(b, c_abs, t2, t3); // t2 = c_abs * b
            if c_neg {
                self.mont_sub(a, t2, &mut t3[..k]);
            } else {
                self.mont_add(a, t2, &mut t3[..k]);
            }
            // p = t1 * t3[..k]
            self.mul_unreduced(t1, &t3[..k], d0);
            self.reduce_prechecked_double(d0, t2); // t2 = p

            if c_neg {
                self.mul_u64_into(t0, c_abs - 1, t1, t3);
                self.mont_add(t2, t1, out_a);
            } else if c_abs < u64::MAX {
                self.mul_u64_into(t0, c_abs + 1, t1, t3);
                self.mont_sub(t2, t1, out_a);
            } else {
                self.mul_u64_into(t0, c_abs, t1, t3);
                self.mont_sub(t2, t1, &mut t3[..k]);
                self.mont_sub(&t3[..k], t0, out_a);
            }
        }
    }

    /// Compute `(out_a, out_b) = (a + b x)(d + e x)` in `Z_N[x] / (x^2 - c)`, where `c = -c_abs`
    /// if `c_neg` else `+c_abs`, on canonical Montgomery residues `a, b, d, e < N`.
    ///
    /// Produces canonical Montgomery residues `out_a, out_b < N` with zero heap allocation.
    pub fn mul_quadratic_small_c(
        &self,
        a: &[u64],
        b: &[u64],
        d: &[u64],
        e: &[u64],
        c_abs: u64,
        c_neg: bool,
        out_a: &mut [u64],
        out_b: &mut [u64],
        scratch: &mut MontScratch,
    ) {
        let k = self.n.len();
        debug_assert_eq!(a.len(), k);
        debug_assert_eq!(b.len(), k);
        debug_assert_eq!(d.len(), k);
        debug_assert_eq!(e.len(), k);
        debug_assert_eq!(out_a.len(), k);
        debug_assert_eq!(out_b.len(), k);
        debug_assert!(scratch.limbs() >= k);

        macro_rules! go_small {
            ($N:expr, $N2:expr, $u4:expr, $kara:expr) => {{
                mul_quad_fixed::<$N, $N2, $u4, $kara>(
                    a, b, d, e, c_abs, c_neg, &self.n, self.n_inv4, self.n_lz, self.n_d1, self.n_v1,
                    out_a, out_b,
                );
                return;
            }};
        }
        match k {
            2 => go_small!(2, 4, false, false),
            3 => go_small!(3, 6, false, false),
            4 => go_small!(4, 8, true, false),
            5 => go_small!(5, 10, false, false),
            6 => go_small!(6, 12, false, false),
            7 => go_small!(7, 14, false, true),
            8 => go_small!(8, 16, true, true),
            9 => go_small!(9, 18, false, true),
            10 => go_small!(10, 20, false, true),
            11 => go_small!(11, 22, false, true),
            12 => go_small!(12, 24, true, true),
            13 => go_small!(13, 26, false, true),
            14 => go_small!(14, 28, false, true),
            15 => go_small!(15, 30, false, true),
            16 => go_small!(16, 32, false, true),
            _ => {}
        }

        // k >= 17: Karatsuba 3 muls + lazy reduction (3 M + 2 R).
        let base = scratch.base_ptr();
        let t_off = scratch.t_off();
        let d_off = scratch.d_off();
        let dlen = 2 * k + 1;
        unsafe {
            let t0 = std::slice::from_raw_parts_mut(base.add(t_off[0]), k);
            let t1 = std::slice::from_raw_parts_mut(base.add(t_off[1]), k);
            let d0 = std::slice::from_raw_parts_mut(base.add(d_off[0]), dlen);
            let d1 = std::slice::from_raw_parts_mut(base.add(d_off[1]), dlen);
            let d2 = std::slice::from_raw_parts_mut(base.add(d_off[2]), dlen);

            self.mul_unreduced(a, d, d0);
            self.mul_unreduced(b, e, d1);
            self.mont_add(a, b, t0);
            self.mont_add(d, e, t1);
            self.mul_unreduced(t0, t1, d2);

            // d2 = (a+b)(d+e) - ad - be (stays strictly < N * B^k)
            self.double_sub_assign(d2, d0);
            self.double_sub_assign(d2, d1);

            // d0 = ad ± c_abs * be
            if c_neg {
                self.double_sub_mul_u64(d0, d1, c_abs);
            } else {
                self.double_add_mul_u64(d0, d1, c_abs);
            }

            reduce_k1_mod_n(&mut d0[k..=2 * k], &self.n, self.n_lz, self.n_d1, self.n_v1);
            self.reduce_prechecked_double(d0, out_a);
            // d2 is already < N * B^k (fast path check in reduce_k1_mod_n is O(1) for safety)
            reduce_k1_mod_n(&mut d2[k..=2 * k], &self.n, self.n_lz, self.n_d1, self.n_v1);
            self.reduce_prechecked_double(d2, out_b);
        }
    }

    #[inline(always)]
    fn mul_u64_into(&self, a: &[u64], c: u64, out: &mut [u64], tmp_k1: &mut [u64]) {
        let k = self.n.len();
        match c {
            0 => {
                out.fill(0);
                return;
            }
            1 => {
                out.copy_from_slice(a);
                return;
            }
            2 => {
                self.mont_double(a, out);
                return;
            }
            3 => {
                self.mont_double(a, out);
                self.mont_add_assign(out, a);
                return;
            }
            4 => {
                self.mont_double(a, out);
                self.mont_double_in_place(out);
                return;
            }
            _ => {}
        }
        tmp_k1[k] = unsafe {
            crate::gmp::__gmpn_mul_1(tmp_k1.as_mut_ptr(), a.as_ptr(), k as crate::gmp::mp_size_t, c)
        };
        reduce_k1_mod_n(tmp_k1, &self.n, self.n_lz, self.n_d1, self.n_v1);
        out.copy_from_slice(&tmp_k1[..k]);
    }

    fn mul_quadratic_preadded_large(
        &self,
        a: &[u64],
        b: &[u64],
        d: &[u64],
        e: &[u64],
        de: &[u64],
        c_abs: u64,
        c_neg: bool,
        out_a: &mut [u64],
        out_b: &mut [u64],
        scratch: &mut MontScratch,
    ) {
        let k = self.n.len();
        let base = scratch.base_ptr();
        let t_off = scratch.t_off();
        let d_off = scratch.d_off();
        let dlen = 2 * k + 1;
        unsafe {
            let t0 = std::slice::from_raw_parts_mut(base.add(t_off[0]), k);
            let d0 = std::slice::from_raw_parts_mut(base.add(d_off[0]), dlen);
            let d1 = std::slice::from_raw_parts_mut(base.add(d_off[1]), dlen);
            let d2 = std::slice::from_raw_parts_mut(base.add(d_off[2]), dlen);

            self.mul_unreduced(a, d, d0);
            self.mul_unreduced(b, e, d1);
            self.mont_add(a, b, t0);
            self.mul_unreduced(t0, de, d2);

            self.double_sub_assign(d2, d0);
            self.double_sub_assign(d2, d1);

            if c_neg {
                self.double_sub_mul_u64(d0, d1, c_abs);
            } else {
                self.double_add_mul_u64(d0, d1, c_abs);
            }

            reduce_k1_mod_n(&mut d0[k..=2 * k], &self.n, self.n_lz, self.n_d1, self.n_v1);
            self.reduce_prechecked_double(d0, out_a);
            reduce_k1_mod_n(&mut d2[k..=2 * k], &self.n, self.n_lz, self.n_d1, self.n_v1);
            self.reduce_prechecked_double(d2, out_b);
        }
    }

    /// Fused sliding-window exponentiation `(za + zb*x)^e` in `Z_N[x]/(x^2 - c)` on canonical
    /// Montgomery residues. Keeps state on stack for `k <= 16` and precomputes `d + e` in a
    /// contiguous table for all sizes.
    pub fn pow_quadratic_small_c(
        &self,
        za: &[u64],
        zb: &[u64],
        e: &[u64],
        c_abs: u64,
        c_neg: bool,
        width: usize,
        out_a: &mut [u64],
        out_b: &mut [u64],
        scratch: &mut MontScratch,
    ) {
        let k = self.n.len();
        debug_assert_eq!(za.len(), k);
        debug_assert_eq!(zb.len(), k);
        debug_assert_eq!(out_a.len(), k);
        debug_assert_eq!(out_b.len(), k);

        let ebits = exp_bit_len(e);
        if ebits == 0 {
            out_a.copy_from_slice(self.mont_one());
            out_b.fill(0);
            return;
        }

        macro_rules! go_pow {
            ($N:expr, $N2:expr, $u4:expr, $s1:expr, $kara:expr) => {{
                pow_quad_fixed::<$N, $N2, $u4, $s1, $kara>(
                    za, zb, e, ebits, c_abs, c_neg, width, &self.n, self.n_inv4, self.n_lz,
                    self.n_d1, self.n_v1, out_a, out_b,
                );
                return;
            }};
        }
        match k {
            2 => go_pow!(2, 4, false, false, false),
            3 => go_pow!(3, 6, false, false, false),
            4 => go_pow!(4, 8, true, false, false),
            5 => go_pow!(5, 10, false, false, false),
            6 => go_pow!(6, 12, false, false, false),
            7 => go_pow!(7, 14, false, false, true),
            8 => go_pow!(8, 16, true, true, true),
            9 => go_pow!(9, 18, false, true, true),
            10 => go_pow!(10, 20, false, true, true),
            11 => go_pow!(11, 22, false, true, true),
            12 => go_pow!(12, 24, true, true, true),
            13 => go_pow!(13, 26, false, true, true),
            14 => go_pow!(14, 28, false, true, true),
            15 => go_pow!(15, 30, false, true, true),
            16 => go_pow!(16, 32, false, true, true),
            _ => {}
        }

        // k >= 17: contiguous flat window table storing (d, e, d+e) per odd power.
        let w = width.min(ebits).max(1);
        let n_odd = 1usize << (w - 1);
        let entry = 3 * k;
        let mut table = vec![0u64; n_odd * entry];
        table[0..k].copy_from_slice(za);
        table[k..2 * k].copy_from_slice(zb);
        let (t_a0, rest0) = table.split_at_mut(k);
        let (t_b0, rest1) = rest0.split_at_mut(k);
        self.mont_add(t_a0, t_b0, &mut rest1[..k]);

        if n_odd > 1 {
            let mut z2a = vec![0u64; k];
            let mut z2b = vec![0u64; k];
            let mut z2ab = vec![0u64; k];
            self.sqr_quadratic_small_c(za, zb, c_abs, c_neg, &mut z2a, &mut z2b, scratch);
            self.mont_add(&z2a, &z2b, &mut z2ab);
            for j in 1..n_odd {
                let (prev_part, cur_part) = table.split_at_mut(j * entry);
                let prev = &prev_part[(j - 1) * entry..];
                let pa = &prev[0..k];
                let pb = &prev[k..2 * k];
                let (ca, rest) = cur_part[..entry].split_at_mut(k);
                let (cb, cab) = rest.split_at_mut(k);
                self.mul_quadratic_preadded_large(
                    pa, pb, &z2a, &z2b, &z2ab, c_abs, c_neg, ca, cb, scratch,
                );
                self.mont_add(ca, cb, cab);
            }
        }

        let mut cur_a = vec![0u64; k];
        let mut cur_b = vec![0u64; k];
        let mut tmp_a = vec![0u64; k];
        let mut tmp_b = vec![0u64; k];
        let mut hi = ebits;
        let mut first = true;
        while hi > 0 {
            if get_bit(e, hi - 1) == 0 {
                self.sqr_quadratic_small_c(&cur_a, &cur_b, c_abs, c_neg, &mut tmp_a, &mut tmp_b, scratch);
                std::mem::swap(&mut cur_a, &mut tmp_a);
                std::mem::swap(&mut cur_b, &mut tmp_b);
                hi -= 1;
                continue;
            }
            let mut lo = hi.saturating_sub(w);
            while get_bit(e, lo) == 0 {
                lo += 1;
            }
            let mut digit = 0usize;
            for i in (lo..hi).rev() {
                digit = (digit << 1) | (get_bit(e, i) as usize);
            }
            let off = (digit >> 1) * entry;
            let da = &table[off..off + k];
            let db = &table[off + k..off + 2 * k];
            let dab = &table[off + 2 * k..off + 3 * k];
            if first {
                cur_a.copy_from_slice(da);
                cur_b.copy_from_slice(db);
                first = false;
            } else {
                for _ in lo..hi {
                    self.sqr_quadratic_small_c(&cur_a, &cur_b, c_abs, c_neg, &mut tmp_a, &mut tmp_b, scratch);
                    std::mem::swap(&mut cur_a, &mut tmp_a);
                    std::mem::swap(&mut cur_b, &mut tmp_b);
                }
                self.mul_quadratic_preadded_large(
                    &cur_a, &cur_b, da, db, dab, c_abs, c_neg, &mut tmp_a, &mut tmp_b, scratch,
                );
                std::mem::swap(&mut cur_a, &mut tmp_a);
                std::mem::swap(&mut cur_b, &mut tmp_b);
            }
            hi = lo;
        }
        out_a.copy_from_slice(&cur_a);
        out_b.copy_from_slice(&cur_b);
    }
}

#[inline(always)]
fn sqr_quad_inline<const N: usize, const N2: usize, const USE_4WAY: bool, const USE_S1: bool>(
    a: &[u64; N],
    b: &[u64; N],
    c_abs: u64,
    c_neg: bool,
    m: &[u64; N],
    inv4: [u64; 4],
    n_lz: u32,
    n_d1: u64,
    n_v1: u64,
) -> ([u64; N], [u64; N]) {
    let mip2 = [inv4[0], inv4[1]];
    if c_abs == 0 {
        let mut da = sqr_fast::<N, N2>(a);
        let ra = redc_fixed_canon::<N, N2, USE_4WAY>(&mut da, 0, m, inv4, n_lz, n_d1, n_v1);
        let ab = mul_redc_cios2_inline::<N, true>(a, b, m, mip2);
        let rb = double_mod_fixed(&ab, m);
        return (ra, rb);
    }
    if c_abs == 1 {
        if c_neg {
            let t1 = add_mod_fixed(a, b, m);
            let t2 = sub_mod_fixed(a, b, m);
            let ra = mul_redc_cios2_inline::<N, true>(&t1, &t2, m, mip2);
            let ab = mul_redc_cios2_inline::<N, true>(a, b, m, mip2);
            let rb = double_mod_fixed(&ab, m);
            return (ra, rb);
        } else {
            let s = add_mod_fixed(a, b, m);
            let mut ds = sqr_fast::<N, N2>(&s);
            let s2 = redc_fixed_canon::<N, N2, USE_4WAY>(&mut ds, 0, m, inv4, n_lz, n_d1, n_v1);
            let ab = mul_redc_cios2_inline::<N, true>(a, b, m, mip2);
            let rb = double_mod_fixed(&ab, m);
            let ra = sub_mod_fixed(&s2, &rb, m);
            return (ra, rb);
        }
    }
    if USE_S1 {
        let ab = mul_redc_cios2_inline::<N, true>(a, b, m, mip2);
        let rb = double_mod_fixed(&ab, m);
        let t1 = add_mod_fixed(a, b, m);
        if !c_neg && c_abs == 2 {
            let t2 = add_mod_fixed(&t1, b, m);
            let p = mul_redc_cios2_inline::<N, true>(&t1, &t2, m, mip2);
            let corr = add_mod_fixed(&rb, &ab, m);
            let ra = sub_mod_fixed(&p, &corr, m);
            return (ra, rb);
        }
        let cb = mul_u64_mod_fixed(b, c_abs, m, n_lz, n_d1, n_v1);
        let t2 = if c_neg {
            sub_mod_fixed(a, &cb, m)
        } else {
            add_mod_fixed(a, &cb, m)
        };
        let p = mul_redc_cios2_inline::<N, true>(&t1, &t2, m, mip2);
        let ra = if c_neg {
            let corr = mul_u64_mod_fixed(&ab, c_abs - 1, m, n_lz, n_d1, n_v1);
            add_mod_fixed(&p, &corr, m)
        } else if c_abs < u64::MAX {
            let corr = mul_u64_mod_fixed(&ab, c_abs + 1, m, n_lz, n_d1, n_v1);
            sub_mod_fixed(&p, &corr, m)
        } else {
            let corr = mul_u64_mod_fixed(&ab, c_abs, m, n_lz, n_d1, n_v1);
            let tmp = sub_mod_fixed(&p, &corr, m);
            sub_mod_fixed(&tmp, &ab, m)
        };
        (ra, rb)
    } else {
        let mut da = sqr_fast::<N, N2>(a);
        let db = sqr_fast::<N, N2>(b);
        let top = add_mul_c_fixed::<N, N2>(&mut da, &db, c_abs, c_neg, m, n_lz, n_d1, n_v1);
        let ra = redc_fixed_canon::<N, N2, USE_4WAY>(&mut da, top, m, inv4, n_lz, n_d1, n_v1);
        let ab = mul_redc_cios2_inline::<N, true>(a, b, m, mip2);
        let rb = double_mod_fixed(&ab, m);
        (ra, rb)
    }
}

#[inline(always)]
fn mul_quad_preadded_inline<const N: usize, const N2: usize, const USE_4WAY: bool, const USE_KARA: bool>(
    a: &[u64; N],
    b: &[u64; N],
    d: &[u64; N],
    e: &[u64; N],
    de: &[u64; N],
    c_abs: u64,
    c_neg: bool,
    m: &[u64; N],
    inv4: [u64; 4],
    n_lz: u32,
    n_d1: u64,
    n_v1: u64,
) -> ([u64; N], [u64; N]) {
    if !USE_KARA {
        let mut dad = mul_fast::<N, N2>(a, d);
        let dbe = mul_fast::<N, N2>(b, e);
        let top_a = add_mul_c_fixed::<N, N2>(&mut dad, &dbe, c_abs, c_neg, m, n_lz, n_d1, n_v1);
        let ra = redc_fixed_canon::<N, N2, USE_4WAY>(&mut dad, top_a, m, inv4, n_lz, n_d1, n_v1);

        let mut dae = mul_fast::<N, N2>(a, e);
        let dbd = mul_fast::<N, N2>(b, d);
        let top_b = add_in_place(&mut dae, &dbd);
        let rb = redc_fixed_canon::<N, N2, USE_4WAY>(&mut dae, top_b, m, inv4, n_lz, n_d1, n_v1);
        (ra, rb)
    } else {
        let mut dad = mul_fast::<N, N2>(a, d);
        let dbe = mul_fast::<N, N2>(b, e);
        let ab = add_mod_fixed(a, b, m);
        let mut dm = mul_fast::<N, N2>(&ab, de);
        if sub_in_place(&mut dm, &dad) != 0 {
            let cy = add_in_place(&mut dm[N..N2], m);
            debug_assert_eq!(cy, 1);
        }
        if sub_in_place(&mut dm, &dbe) != 0 {
            let cy = add_in_place(&mut dm[N..N2], m);
            debug_assert_eq!(cy, 1);
        }
        let top_a = add_mul_c_fixed::<N, N2>(&mut dad, &dbe, c_abs, c_neg, m, n_lz, n_d1, n_v1);
        let ra = redc_fixed_canon::<N, N2, USE_4WAY>(&mut dad, top_a, m, inv4, n_lz, n_d1, n_v1);
        let rb = redc_fixed_canon::<N, N2, USE_4WAY>(&mut dm, 0, m, inv4, n_lz, n_d1, n_v1);
        (ra, rb)
    }
}

#[inline(never)]
fn pow_quad_fixed<
    const N: usize,
    const N2: usize,
    const USE_4WAY: bool,
    const USE_S1: bool,
    const USE_KARA: bool,
>(
    za_s: &[u64],
    zb_s: &[u64],
    e: &[u64],
    ebits: usize,
    c_abs: u64,
    c_neg: bool,
    width: usize,
    n_s: &[u64],
    inv4: [u64; 4],
    n_lz: u32,
    n_d1: u64,
    n_v1: u64,
    oa: &mut [u64],
    ob: &mut [u64],
) {
    let mut za = [0u64; N];
    let mut zb = [0u64; N];
    let mut m = [0u64; N];
    za.copy_from_slice(za_s);
    zb.copy_from_slice(zb_s);
    m.copy_from_slice(n_s);

    let w = width.min(ebits).clamp(1, 6);
    let n_odd = 1usize << (w - 1);
    let mut tab_a = [[0u64; N]; 32];
    let mut tab_b = [[0u64; N]; 32];
    let mut tab_ab = [[0u64; N]; 32];

    tab_a[0] = za;
    tab_b[0] = zb;
    tab_ab[0] = add_mod_fixed(&za, &zb, &m);
    if n_odd > 1 {
        let (z2a, z2b) = sqr_quad_inline::<N, N2, USE_4WAY, USE_S1>(
            &za, &zb, c_abs, c_neg, &m, inv4, n_lz, n_d1, n_v1,
        );
        let z2ab = add_mod_fixed(&z2a, &z2b, &m);
        for j in 1..n_odd {
            let (na, nb) = mul_quad_preadded_inline::<N, N2, USE_4WAY, USE_KARA>(
                &tab_a[j - 1], &tab_b[j - 1], &z2a, &z2b, &z2ab, c_abs, c_neg, &m, inv4, n_lz,
                n_d1, n_v1,
            );
            tab_a[j] = na;
            tab_b[j] = nb;
            tab_ab[j] = add_mod_fixed(&na, &nb, &m);
        }
    }

    let mut cur_a = [0u64; N];
    let mut cur_b = [0u64; N];
    let mut hi = ebits;
    let mut first = true;
    while hi > 0 {
        if get_bit(e, hi - 1) == 0 {
            let (na, nb) = sqr_quad_inline::<N, N2, USE_4WAY, USE_S1>(
                &cur_a, &cur_b, c_abs, c_neg, &m, inv4, n_lz, n_d1, n_v1,
            );
            cur_a = na;
            cur_b = nb;
            hi -= 1;
            continue;
        }
        let mut lo = hi.saturating_sub(w);
        while get_bit(e, lo) == 0 {
            lo += 1;
        }
        let mut digit = 0usize;
        for i in (lo..hi).rev() {
            digit = (digit << 1) | (get_bit(e, i) as usize);
        }
        let idx = digit >> 1;
        if first {
            cur_a = tab_a[idx];
            cur_b = tab_b[idx];
            first = false;
        } else {
            for _ in lo..hi {
                let (na, nb) = sqr_quad_inline::<N, N2, USE_4WAY, USE_S1>(
                    &cur_a, &cur_b, c_abs, c_neg, &m, inv4, n_lz, n_d1, n_v1,
                );
                cur_a = na;
                cur_b = nb;
            }
            let (na, nb) = mul_quad_preadded_inline::<N, N2, USE_4WAY, USE_KARA>(
                &cur_a, &cur_b, &tab_a[idx], &tab_b[idx], &tab_ab[idx], c_abs, c_neg, &m, inv4,
                n_lz, n_d1, n_v1,
            );
            cur_a = na;
            cur_b = nb;
        }
        hi = lo;
    }
    oa.copy_from_slice(&cur_a);
    ob.copy_from_slice(&cur_b);
}
