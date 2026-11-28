//! White-box review hooks. This is a child module of `small`, so the private routines of the
//! kernel file are reachable here without editing them. Nothing in this file is kernel code.

use super::*;

macro_rules! dispatch_n {
    ($k:expr, $mac:ident) => {
        match $k {
            2 => $mac!(2, 4),
            3 => $mac!(3, 6),
            4 => $mac!(4, 8),
            5 => $mac!(5, 10),
            6 => $mac!(6, 12),
            7 => $mac!(7, 14),
            8 => $mac!(8, 16),
            9 => $mac!(9, 18),
            10 => $mac!(10, 20),
            11 => $mac!(11, 22),
            12 => $mac!(12, 24),
            13 => $mac!(13, 26),
            14 => $mac!(14, 28),
            15 => $mac!(15, 30),
            16 => $mac!(16, 32),
            _ => panic!("wbsmall: k out of range"),
        }
    };
}

/// t (2k limbs) <- sqr_fast(x) (k limbs).
pub fn sqr(x: &[u64], t: &mut [u64]) {
    macro_rules! go {
        ($N:expr, $N2:expr) => {{
            let mut a = [0u64; $N];
            a.copy_from_slice(x);
            let r = sqr_fast::<$N, $N2>(&a);
            t.copy_from_slice(&r);
        }};
    }
    dispatch_n!(x.len(), go)
}

/// In-place redc_2way_core on t (2k limbs).
pub fn redc2core(t: &mut [u64], m: &[u64], mip2: [u64; 2]) {
    macro_rules! go {
        ($N:expr, $N2:expr) => {{
            let mut tt = [0u64; $N2];
            tt.copy_from_slice(t);
            let mut mm = [0u64; $N];
            mm.copy_from_slice(m);
            redc_2way_core::<$N, $N2>(&mut tt, &mm, mip2);
            t.copy_from_slice(&tt);
        }};
    }
    dispatch_n!(m.len(), go)
}

/// In-place redc_4way_unrolled on t (2k limbs); k must be a multiple of 4 (the kernel uses 4, 8, 12).
pub fn redc4core(t: &mut [u64], m: &[u64], inv4: [u64; 4]) {
    macro_rules! go {
        ($N:expr, $N2:expr) => {{
            let mut tt = [0u64; $N2];
            tt.copy_from_slice(t);
            let mut mm = [0u64; $N];
            mm.copy_from_slice(m);
            redc_4way_unrolled::<$N, $N2>(&mut tt, &mm, inv4);
            t.copy_from_slice(&tt);
        }};
    }
    match m.len() {
        4 => go!(4, 8),
        8 => go!(8, 16),
        12 => go!(12, 24),
        16 => go!(16, 32),
        _ => panic!("wbsmall: redc4core needs k in 4, 8, 12, 16"),
    }
}

/// x (k limbs) <- redc_finish(t, m).
pub fn fin(x: &mut [u64], t: &[u64], m: &[u64]) {
    macro_rules! go {
        ($N:expr, $N2:expr) => {{
            let mut tt = [0u64; $N2];
            tt.copy_from_slice(t);
            let mut mm = [0u64; $N];
            mm.copy_from_slice(m);
            let mut xx = [0u64; $N];
            xx.copy_from_slice(x);
            redc_finish::<$N, $N2>(&mut xx, &tt, &mm);
            x.copy_from_slice(&xx);
        }};
    }
    dispatch_n!(m.len(), go)
}

/// In-place mul1_fixed::<k, SHIFT1>.
pub fn mul1(shift1: bool, x: &mut [u64], b: u64, m: &[u64], d1: u64, v1: u64, m_hi: u64) {
    macro_rules! go {
        ($N:expr, $N2:expr) => {{
            let mut xx = [0u64; $N];
            xx.copy_from_slice(x);
            let mut mm = [0u64; $N];
            mm.copy_from_slice(m);
            if shift1 {
                mul1_fixed::<$N, true>(&mut xx, b, &mm, d1, v1, m_hi);
            } else {
                mul1_fixed::<$N, false>(&mut xx, b, &mm, d1, v1, m_hi);
            }
            x.copy_from_slice(&xx);
        }};
    }
    dispatch_n!(m.len(), go)
}

/// Direct call of the per-size kernel functions, bypassing `pow_small_dispatch`.
/// `win == false` forces the binary ladder (valid for every base >= 2);
/// `win == true` is only valid for b <= 2_642_245 (the caller must respect that).
#[allow(clippy::too_many_arguments)]
pub fn kernel(
    win: bool,
    shift1: bool,
    m: &[u64],
    r_mod_m: &[u64],
    inv4: [u64; 4],
    d1: u64,
    v1: u64,
    b: u64,
    e: &[u64],
    out: &mut [u64],
) {
    macro_rules! go {
        ($fbin:ident, $fwin:ident) => {
            if !win {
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
        _ => panic!("wbsmall: k out of range"),
    }
}

/// `build_small_base_window` as is.
pub fn window(b: u64) -> (usize, [u64; 32]) {
    build_small_base_window(b)
}

/// The dispatch predicate of `pow_small_dispatch` (copied constant, checked by the driver against
/// the behaviour of the real dispatch through `pow_limb`).
pub const WIN_MAX_BASE: u64 = 2_642_245;
