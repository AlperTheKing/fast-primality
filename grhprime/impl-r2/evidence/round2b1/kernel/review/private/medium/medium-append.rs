pub mod review_hooks {
    use super::*;

    pub fn sqr_kara(x: &[u64], t: &mut [u64]) {
        match x.len() {
            18 => sqr_kara_even::<18, 36, 9>(x, t),
            20 => sqr_kara_even::<20, 40, 10>(x, t),
            22 => sqr_kara_even::<22, 44, 11>(x, t),
            24 => sqr_kara_even::<24, 48, 12>(x, t),
            26 => sqr_kara_even::<26, 52, 13>(x, t),
            28 => sqr_kara_even::<28, 56, 14>(x, t),
            _ => panic!("no Karatsuba kernel for this size"),
        }
    }

    pub fn sqr_fast_any(x: &[u64], t: &mut [u64]) {
        macro_rules! go {
            ($n:expr, $n2:expr) => {{
                let mut a = [0u64; $n];
                a.copy_from_slice(x);
                t.copy_from_slice(&sqr_fast::<$n, $n2>(&a));
            }};
        }
        match x.len() {
            9 => go!(9, 18),
            10 => go!(10, 20),
            11 => go!(11, 22),
            12 => go!(12, 24),
            13 => go!(13, 26),
            14 => go!(14, 28),
            _ => panic!("size not hooked"),
        }
    }

    /// dst: k+1 limbs writable, src: k limbs (modified in place when shift1), m: k limbs.
    pub unsafe fn mul1_noncanon(shift1: bool, dst: *mut u64, src: *mut u64, m: *const u64, k: usize, d1: u64, v1: u64, b: u64) {
        unsafe {
            if shift1 {
                mul1_recip_noncanon::<true>(dst, src, m, k, d1, v1, b)
            } else {
                mul1_recip_noncanon::<false>(dst, src, m, k, d1, v1, b)
            }
        }
    }

    /// x: k limbs (in/out), t: k limbs scratch, m: k limbs.
    pub unsafe fn mul1_canon(shift1: bool, x: *mut u64, t: *mut u64, m: *const u64, k: usize, d1: u64, v1: u64, b: u64) {
        unsafe {
            if shift1 {
                mul1_recip_canon::<true>(x, t, m, k, d1, v1, b)
            } else {
                mul1_recip_canon::<false>(x, t, m, k, d1, v1, b)
            }
        }
    }

    /// Which kernel a given (k, b) is routed to, restated from `pow_large_dispatch` for reporting only.
    pub fn alloc_pair_layout(first: usize, second: usize) -> (usize, usize, usize, usize) {
        let (buf, stride) = alloc_aligned_pair(first, second);
        (buf.as_ptr() as usize, buf.len() * 16, stride, std::mem::align_of::<CacheLine>())
    }

    /// Direct entry points of the four ladders, so that each can be run at sizes the dispatcher
    /// would route elsewhere (cross-checks between kernels).
    #[allow(clippy::too_many_arguments)]
    pub fn ladder(which: u32, shift1: bool, m: &[u64], r_mod_m: &[u64], mip2: [u64; 2], ip: &[u64], d1: u64, v1: u64, b: u64, e: &[u64], out: &mut [u64]) {
        match (which, shift1) {
            (0, false) => pow_redc2_bin::<false>(m, r_mod_m, mip2, d1, v1, b, e, out),
            (0, true) => pow_redc2_bin::<true>(m, r_mod_m, mip2, d1, v1, b, e, out),
            (1, false) => pow_redcn_bin::<false>(m, r_mod_m, ip, d1, v1, b, e, out),
            (1, true) => pow_redcn_bin::<true>(m, r_mod_m, ip, d1, v1, b, e, out),
            (2, false) => pow_gmp_win::<false, false>(m, r_mod_m, mip2, ip, d1, v1, b, e, out),
            (2, true) => pow_gmp_win::<true, false>(m, r_mod_m, mip2, ip, d1, v1, b, e, out),
            (3, false) => pow_gmp_win::<false, true>(m, r_mod_m, mip2, ip, d1, v1, b, e, out),
            (3, true) => pow_gmp_win::<true, true>(m, r_mod_m, mip2, ip, d1, v1, b, e, out),
            (4, s) => {
                macro_rules! kara {
                    ($N:expr, $N2:expr, $H:expr) => {{
                        if !s {
                            pow_kara_even_bin::<$N, $N2, $H, false>(m, r_mod_m, mip2, d1, v1, b, e, out)
                        } else {
                            pow_kara_even_bin::<$N, $N2, $H, true>(m, r_mod_m, mip2, d1, v1, b, e, out)
                        }
                    }};
                }
                match m.len() {
                    18 => kara!(18, 36, 9),
                    20 => kara!(20, 40, 10),
                    22 => kara!(22, 44, 11),
                    24 => kara!(24, 48, 12),
                    26 => kara!(26, 52, 13),
                    28 => kara!(28, 56, 14),
                    _ => panic!("no Karatsuba ladder for this size"),
                }
            }
            _ => panic!("unknown ladder"),
        }
    }
}
