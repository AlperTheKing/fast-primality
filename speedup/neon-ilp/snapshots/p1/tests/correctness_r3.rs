//! Comprehensive differential correctness tests for r3 P1 & P2 APIs:
//! - `pow_limb_multi::<S>` for S = 1..=8
//! - `pow_wide_multi::<S>` for S = 1..=8
//! - `mont_sqr_multi::<S>` and `mont_mul_multi::<S>` for S = 1..=8
//!
//! Tests all size/engine boundaries (2..=256 limbs, including odd limbs, non-mult-of-8
//! multiples of 4 like 12/20/28/48, and all 8 edge modulus shapes) against GMP `mpz_powm`
//! and single-stream Montgomery operations.

use neon_kernel::gmp::*;
use neon_kernel::Modulus;
use std::ffi::c_void;

struct Rng(u64);
impl Rng {
    #[inline]
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }

    fn fill_limbs(&mut self, dst: &mut [u64]) {
        for x in dst.iter_mut() {
            *x = self.next_u64();
        }
    }
}

struct Mpz(mpz_t);
impl Mpz {
    fn new() -> Self {
        unsafe {
            let mut z: mpz_t = std::mem::zeroed();
            __gmpz_init(z.as_mut_ptr());
            Self(z)
        }
    }
    fn ptr(&self) -> *const __mpz_struct {
        self.0.as_ptr()
    }
    fn mut_ptr(&mut self) -> *mut __mpz_struct {
        self.0.as_mut_ptr()
    }
    fn set_limbs(&mut self, limbs: &[u64]) {
        unsafe {
            __gmpz_import(
                self.mut_ptr(),
                limbs.len(),
                -1,
                8,
                0,
                0,
                limbs.as_ptr() as *const c_void,
            );
        }
    }
    fn set_u64(&mut self, v: u64) {
        unsafe {
            __gmpz_import(
                self.mut_ptr(),
                1,
                -1,
                8,
                0,
                0,
                (&v as *const u64) as *const c_void,
            );
        }
    }
    fn export_limbs(&self, out: &mut [u64]) {
        out.fill(0);
        let mut cnt = 0usize;
        unsafe {
            __gmpz_export(
                out.as_mut_ptr() as *mut c_void,
                &mut cnt,
                -1,
                8,
                0,
                0,
                self.ptr(),
            );
        }
        assert!(cnt <= out.len(), "mpz export overflowed output buffer");
    }
}
impl Drop for Mpz {
    fn drop(&mut self) {
        unsafe {
            __gmpz_clear(self.mut_ptr());
        }
    }
}

fn mpz_powm_limb(base: u64, e: &[u64], n: &[u64]) -> Vec<u64> {
    let mut mb = Mpz::new();
    let mut me = Mpz::new();
    let mut mn = Mpz::new();
    let mut mr = Mpz::new();
    mb.set_u64(base);
    me.set_limbs(e);
    mn.set_limbs(n);
    unsafe {
        __gmpz_powm(mr.mut_ptr(), mb.ptr(), me.ptr(), mn.ptr());
    }
    let mut out = vec![0u64; n.len()];
    mr.export_limbs(&mut out);
    out
}

fn mpz_powm_wide(base: &[u64], e: &[u64], n: &[u64]) -> Vec<u64> {
    let mut mb = Mpz::new();
    let mut me = Mpz::new();
    let mut mn = Mpz::new();
    let mut mr = Mpz::new();
    mb.set_limbs(base);
    me.set_limbs(e);
    mn.set_limbs(n);
    unsafe {
        __gmpz_powm(mr.mut_ptr(), mb.ptr(), me.ptr(), mn.ptr());
    }
    let mut out = vec![0u64; n.len()];
    mr.export_limbs(&mut out);
    out
}

/// Generate edge-case odd moduli of exact length `k >= 2`:
/// 0: random normalized (MSB = 1)
/// 1: random unnormalized (top_limb = 1, n_lz = 63)
/// 2: all_ones (2^(64k) - 1)
/// 3: 2^(64k-1) + 1 (MSB=1, all mid zeros, low=1)
/// 4: 2^(64(k-1)) + 1 (top_limb=1, all mid zeros, low=1)
/// 5: random with n_lz = 1 (top bit 62 set, bit 63 clear)
/// 6: all 0xffff... except top_limb = 1
/// 7: alternating 0xaaaa.../0x5555...
fn make_modulus(k: usize, shape: usize, rng: &mut Rng) -> Vec<u64> {
    let mut n = vec![0u64; k];
    match shape % 8 {
        0 => {
            rng.fill_limbs(&mut n);
            n[0] |= 1;
            n[k - 1] |= 1u64 << 63;
        }
        1 => {
            rng.fill_limbs(&mut n);
            n[0] |= 1;
            n[k - 1] = 1;
        }
        2 => {
            n.fill(u64::MAX);
        }
        3 => {
            n[0] = 1;
            n[k - 1] = 1u64 << 63;
        }
        4 => {
            n[0] = 1;
            n[k - 1] = 1;
        }
        5 => {
            rng.fill_limbs(&mut n);
            n[0] |= 1;
            n[k - 1] = (n[k - 1] & !(1u64 << 63)) | (1u64 << 62);
        }
        6 => {
            n.fill(u64::MAX);
            n[k - 1] = 1;
        }
        _ => {
            for i in 0..k {
                n[i] = if i % 2 == 0 {
                    0x5555_5555_5555_5555
                } else {
                    0xaaaa_aaaa_aaaa_aaaa
                };
            }
            n[0] |= 1;
            if n[k - 1] == 0 {
                n[k - 1] = 1;
            }
        }
    }
    n
}

fn rand_canonical(n: &[u64], rng: &mut Rng) -> Vec<u64> {
    let k = n.len();
    let mut x = vec![0u64; k];
    rng.fill_limbs(&mut x);
    let top = n[k - 1];
    if top == 1 {
        x[k - 1] = 0;
    } else {
        x[k - 1] %= top;
    }
    x
}

fn sub_one(n: &[u64]) -> Vec<u64> {
    let mut r = n.to_vec();
    r[0] -= 1; // n is odd so n[0] >= 1
    r
}

fn half_minus_one(n: &[u64]) -> Vec<u64> {
    let k = n.len();
    let mut e = vec![0u64; k];
    for i in 0..k {
        let hi = if i + 1 < k { n[i + 1] << 63 } else { 0 };
        e[i] = (n[i] >> 1) | hi;
    }
    while e.len() > 1 && *e.last().unwrap() == 0 {
        e.pop();
    }
    e
}

fn check_pow_limb_s<const S: usize>(
    m: &Modulus,
    n: &[u64],
    bases: [u64; S],
    e: &[u64],
    tag: &str,
) {
    let k = n.len();
    let mut bufs: Vec<Vec<u64>> = (0..S).map(|_| vec![0xdead_beefu64; k]).collect();
    {
        let mut refs: [&mut [u64]; S] = bufs
            .iter_mut()
            .map(|v| v.as_mut_slice())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        m.pow_limb_multi::<S>(&bases, e, &mut refs);
    }
    for s in 0..S {
        let expected = mpz_powm_limb(bases[s], e, n);
        assert_eq!(
            bufs[s], expected,
            "pow_limb_multi mismatch: {tag} k={k} S={S} stream={s} base={} e_len={}",
            bases[s],
            e.len()
        );
    }
}

fn check_pow_wide_s<const S: usize>(
    m: &Modulus,
    n: &[u64],
    bases_vec: &[Vec<u64>],
    e: &[u64],
    tag: &str,
) {
    let k = n.len();
    let base_refs: [&[u64]; S] = (0..S)
        .map(|s| bases_vec[s].as_slice())
        .collect::<Vec<_>>()
        .try_into()
        .unwrap();
    let mut bufs: Vec<Vec<u64>> = (0..S).map(|_| vec![0xbeef_cafeu64; k]).collect();
    {
        let mut refs: [&mut [u64]; S] = bufs
            .iter_mut()
            .map(|v| v.as_mut_slice())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        m.pow_wide_multi::<S>(&base_refs, e, &mut refs);
    }
    for s in 0..S {
        let expected = mpz_powm_wide(&bases_vec[s], e, n);
        assert_eq!(
            bufs[s], expected,
            "pow_wide_multi mismatch: {tag} k={k} S={S} stream={s} e_len={}",
            e.len()
        );
    }
}

fn check_mont_ops_s<const S: usize>(
    m: &Modulus,
    xs_init: &[Vec<u64>],
    ys_init: &[Vec<u64>],
    scr_multi: &mut neon_kernel::MontScratch,
    scr_ref: &mut neon_kernel::MontScratch,
    tag: &str,
) {
    let k = m.limbs();
    // 1. mont_sqr_multi
    let mut sqr_got: Vec<Vec<u64>> = xs_init[..S].to_vec();
    {
        let mut refs: [&mut [u64]; S] = sqr_got
            .iter_mut()
            .map(|v| v.as_mut_slice())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        m.mont_sqr_multi::<S>(&mut refs, scr_multi);
    }
    for s in 0..S {
        let mut expected = xs_init[s].clone();
        m.mont_sqr_in_place(&mut expected, scr_ref);
        assert_eq!(
            sqr_got[s], expected,
            "mont_sqr_multi mismatch: {tag} k={k} S={S} stream={s}"
        );
    }

    // 2. mont_mul_multi
    let mut mul_got: Vec<Vec<u64>> = xs_init[..S].to_vec();
    let y_refs: [&[u64]; S] = (0..S)
        .map(|s| ys_init[s].as_slice())
        .collect::<Vec<_>>()
        .try_into()
        .unwrap();
    {
        let mut refs: [&mut [u64]; S] = mul_got
            .iter_mut()
            .map(|v| v.as_mut_slice())
            .collect::<Vec<_>>()
            .try_into()
            .unwrap();
        m.mont_mul_multi::<S>(&mut refs, &y_refs, scr_multi);
    }
    for s in 0..S {
        let mut expected = xs_init[s].clone();
        m.mont_mul_assign(&mut expected, &ys_init[s], scr_ref);
        assert_eq!(
            mul_got[s], expected,
            "mont_mul_multi mismatch: {tag} k={k} S={S} stream={s}"
        );
    }
}

macro_rules! check_all_s_limb {
    ($m:expr, $n:expr, $b8:expr, $e:expr, $tag:expr) => {{
        check_pow_limb_s::<1>($m, $n, [$b8[0]], $e, $tag);
        check_pow_limb_s::<2>($m, $n, [$b8[0], $b8[1]], $e, $tag);
        check_pow_limb_s::<3>($m, $n, [$b8[0], $b8[1], $b8[2]], $e, $tag);
        check_pow_limb_s::<4>($m, $n, [$b8[0], $b8[1], $b8[2], $b8[3]], $e, $tag);
        check_pow_limb_s::<5>($m, $n, [$b8[0], $b8[1], $b8[2], $b8[3], $b8[4]], $e, $tag);
        check_pow_limb_s::<6>(
            $m,
            $n,
            [$b8[0], $b8[1], $b8[2], $b8[3], $b8[4], $b8[5]],
            $e,
            $tag,
        );
        check_pow_limb_s::<7>(
            $m,
            $n,
            [$b8[0], $b8[1], $b8[2], $b8[3], $b8[4], $b8[5], $b8[6]],
            $e,
            $tag,
        );
        check_pow_limb_s::<8>($m, $n, $b8, $e, $tag);
    }};
}

macro_rules! check_all_s_wide {
    ($m:expr, $n:expr, $b8:expr, $e:expr, $tag:expr) => {{
        check_pow_wide_s::<1>($m, $n, $b8, $e, $tag);
        check_pow_wide_s::<2>($m, $n, $b8, $e, $tag);
        check_pow_wide_s::<3>($m, $n, $b8, $e, $tag);
        check_pow_wide_s::<4>($m, $n, $b8, $e, $tag);
        check_pow_wide_s::<5>($m, $n, $b8, $e, $tag);
        check_pow_wide_s::<6>($m, $n, $b8, $e, $tag);
        check_pow_wide_s::<7>($m, $n, $b8, $e, $tag);
        check_pow_wide_s::<8>($m, $n, $b8, $e, $tag);
    }};
}

macro_rules! check_all_s_mont {
    ($m:expr, $x8:expr, $y8:expr, $sm:expr, $sr:expr, $tag:expr) => {{
        check_mont_ops_s::<1>($m, $x8, $y8, $sm, $sr, $tag);
        check_mont_ops_s::<2>($m, $x8, $y8, $sm, $sr, $tag);
        check_mont_ops_s::<3>($m, $x8, $y8, $sm, $sr, $tag);
        check_mont_ops_s::<4>($m, $x8, $y8, $sm, $sr, $tag);
        check_mont_ops_s::<5>($m, $x8, $y8, $sm, $sr, $tag);
        check_mont_ops_s::<6>($m, $x8, $y8, $sm, $sr, $tag);
        check_mont_ops_s::<7>($m, $x8, $y8, $sm, $sr, $tag);
        check_mont_ops_s::<8>($m, $x8, $y8, $sm, $sr, $tag);
    }};
}

#[test]
fn test_r3_sme2_detection() {
    let avail = neon_kernel::sme::sme2_available();
    eprintln!("sme2_available() = {avail}");
    #[cfg(all(target_os = "macos", target_arch = "aarch64"))]
    assert!(avail, "expected SME2 available on Apple M4 Max");
}

#[test]
fn test_r3_pow_limb_multi_matrix() {
    let mut rng = Rng(0x1122_3344_5566_7788);
    let sizes = [
        2, 3, 4, 5, 7, 8, 9, 11, 12, 13, 15, 16, 17, 20, 23, 24, 25, 28, 31, 32, 33, 40, 48, 56,
        64, 96, 128, 192, 256,
    ];

    for &k in &sizes {
        // Test all 8 edge shapes on key sizes, and 3 shapes on every size
        let n_shapes = if matches!(k, 2 | 8 | 12 | 16 | 17 | 24 | 32 | 33 | 48 | 64 | 128 | 256) {
            8
        } else {
            3
        };
        for shape in 0..n_shapes {
            let n = make_modulus(k, shape, &mut rng);
            let m = Modulus::new(&n);

            // Edge bases: small primes + edge values 0, 1, u64::MAX
            let edge_bases = [2, 3, 5, 7, 0, 1, 13, u64::MAX];
            let rand_bases: [u64; 8] = std::array::from_fn(|_| rng.next_u64());
            let small_primes = [2, 3, 5, 7, 11, 13, 17, 19];

            // Edge exponents: 1, 2, 3, 17, 2^64-1, leading-zero limbs, and random / (N-1)/2
            let e_half = half_minus_one(&n);
            let e_lz = vec![0x8000_0001_0000_0013u64, 0x0000_0000_0001_0005u64, 0, 0];

            // Full S=1..=8 sweep with small_primes and (N-1)/2 (trimmed to 2..=4 limbs for speed at k>=128, plus full (N-1)/2 on shape 0)
            if shape == 0 && k <= 64 {
                check_all_s_limb!(&m, &n, small_primes, &e_half, "half_small_primes");
                check_all_s_limb!(&m, &n, edge_bases, &e_lz, "lz_edge_bases");
                check_all_s_limb!(&m, &n, rand_bases, &[1], "e1");
                check_all_s_limb!(&m, &n, edge_bases, &[2], "e2");
                check_all_s_limb!(&m, &n, edge_bases, &[3], "e3");
                check_all_s_limb!(&m, &n, edge_bases, &[17], "e17");
                check_all_s_limb!(&m, &n, rand_bases, &[u64::MAX, 1], "e_u64max_plus");
            } else if shape == 0 {
                // Large sizes: full (N-1)/2 on S=1, 3, 4, 8 and short exponent on all S=1..=8
                check_pow_limb_s::<1>(&m, &n, [2], &e_half, "large_half_s1");
                check_pow_limb_s::<3>(&m, &n, [2, 3, 5], &e_half, "large_half_s3");
                check_pow_limb_s::<8>(&m, &n, small_primes, &e_half, "large_half_s8");
                check_all_s_limb!(&m, &n, edge_bases, &e_lz, "large_lz_edge");
            } else {
                // Other edge shapes: test S=1, 2, 3, 7, 8 with edge & random bases
                let short_e = [rng.next_u64() | 1, (rng.next_u64() & 0xffff) | 0x8000];
                check_pow_limb_s::<1>(&m, &n, [edge_bases[7]], &short_e, "shape_s1_max");
                check_pow_limb_s::<2>(&m, &n, [2, u64::MAX], &short_e, "shape_s2");
                check_pow_limb_s::<3>(&m, &n, [0, 1, 2], &short_e, "shape_s3_012");
                check_pow_limb_s::<7>(
                    &m,
                    &n,
                    [2, 3, 5, 7, 11, 13, 17],
                    &short_e,
                    "shape_s7",
                );
                check_pow_limb_s::<8>(&m, &n, edge_bases, &short_e, "shape_s8_edge");
                check_pow_limb_s::<8>(&m, &n, rand_bases, &short_e, "shape_s8_rand");
            }
        }
    }
}

#[test]
fn test_r3_pow_wide_multi_matrix() {
    let mut rng = Rng(0x9988_7766_5544_3322);
    let sizes = [
        2, 3, 4, 7, 8, 9, 12, 13, 16, 17, 20, 24, 25, 32, 33, 48, 64, 96, 128, 192, 256,
    ];

    for &k in &sizes {
        let n_shapes = if matches!(k, 2 | 8 | 12 | 16 | 24 | 32 | 48 | 64 | 128 | 256) {
            8
        } else {
            2
        };
        for shape in 0..n_shapes {
            let n = make_modulus(k, shape, &mut rng);
            let m = Modulus::new(&n);

            let mut zero = vec![0u64; k];
            let mut one = vec![0u64; k];
            one[0] = 1;
            let mut two = vec![0u64; k];
            two[0] = 2;
            let n_minus_1 = sub_one(&n);
            let mut n_minus_2 = sub_one(&n);
            if n_minus_2[0] > 0 {
                n_minus_2[0] -= 1;
            }
            let bases_vec: Vec<Vec<u64>> = vec![
                rand_canonical(&n, &mut rng),
                n_minus_1,
                zero.clone(),
                one,
                two,
                n_minus_2,
                rand_canonical(&n, &mut rng),
                rand_canonical(&n, &mut rng),
            ];
            let _ = &mut zero;

            let e_lz = vec![0xdead_beef_0001_0003u64, 0x0000_0000_0000_001fu64, 0, 0];
            if shape == 0 && k <= 64 {
                let e_half = half_minus_one(&n);
                check_all_s_wide!(&m, &n, &bases_vec, &e_half, "wide_half");
                check_all_s_wide!(&m, &n, &bases_vec, &e_lz, "wide_lz");
                check_all_s_wide!(&m, &n, &bases_vec, &[1], "wide_e1");
                check_all_s_wide!(&m, &n, &bases_vec, &[2], "wide_e2");
                check_all_s_wide!(&m, &n, &bases_vec, &[15], "wide_e15");
            } else if shape == 0 {
                let e_half = half_minus_one(&n);
                check_pow_wide_s::<1>(&m, &n, &bases_vec, &e_half, "wide_large_s1");
                check_pow_wide_s::<3>(&m, &n, &bases_vec, &e_half, "wide_large_s3");
                check_pow_wide_s::<8>(&m, &n, &bases_vec, &e_half, "wide_large_s8");
                check_all_s_wide!(&m, &n, &bases_vec, &e_lz, "wide_large_lz");
            } else {
                let short_e = [rng.next_u64() | 1, (rng.next_u64() & 0xfff) | 0x800];
                check_pow_wide_s::<1>(&m, &n, &bases_vec, &short_e, "wide_shape_s1");
                check_pow_wide_s::<2>(&m, &n, &bases_vec, &short_e, "wide_shape_s2");
                check_pow_wide_s::<3>(&m, &n, &bases_vec, &short_e, "wide_shape_s3");
                check_pow_wide_s::<8>(&m, &n, &bases_vec, &short_e, "wide_shape_s8");
            }
        }
    }
}

#[test]
fn test_r3_mont_sqr_mul_multi_matrix() {
    let mut rng = Rng(0xabcd_ef01_2345_6789);
    let sizes = [
        2, 3, 4, 7, 8, 9, 12, 15, 16, 17, 20, 24, 32, 33, 48, 64, 96, 128, 192, 256,
    ];
    let mut big_scr = neon_kernel::MontScratch::new(256);

    for &k in &sizes {
        for shape in 0..8 {
            let n = make_modulus(k, shape, &mut rng);
            let m = Modulus::new(&n);
            let mut scr = m.new_scratch();
            let mut scr_ref = m.new_scratch();

            let zero = vec![0u64; k];
            let mut one = vec![0u64; k];
            one[0] = 1;
            let n_minus_1 = sub_one(&n);
            let xs: Vec<Vec<u64>> = vec![
                rand_canonical(&n, &mut rng),
                n_minus_1.clone(),
                zero.clone(),
                one.clone(),
                m.mont_one().to_vec(),
                rand_canonical(&n, &mut rng),
                rand_canonical(&n, &mut rng),
                n_minus_1.clone(),
            ];
            let ys: Vec<Vec<u64>> = vec![
                rand_canonical(&n, &mut rng),
                n_minus_1.clone(),
                rand_canonical(&n, &mut rng),
                m.mont_one().to_vec(),
                one,
                zero,
                rand_canonical(&n, &mut rng),
                rand_canonical(&n, &mut rng),
            ];

            check_all_s_mont!(&m, &xs, &ys, &mut scr, &mut scr_ref, "exact_scr");
            // Also verify reusing a larger MontScratch across smaller moduli!
            check_mont_ops_s::<8>(&m, &xs, &ys, &mut big_scr, &mut scr_ref, "big_scr_s8");
            check_mont_ops_s::<3>(&m, &xs, &ys, &mut big_scr, &mut scr_ref, "big_scr_s3");
        }
    }
}

/// A `MontScratch` may be reused with moduli of any size up to its capacity, in any order.
///
/// Regression test: the matrix test above only walks the sizes upwards. After a use with a larger
/// modulus, `mont_sqr_multi` and `mont_mul_multi` returned wrong residues for a smaller one,
/// because the SME2 kernels read the earlier operands where they expect zero padding.
#[test]
fn test_r3_mont_multi_scratch_reuse_any_order() {
    let mut rng = Rng(0x1357_9bdf_0246_8ace);
    // Descending, ascending and repeated sizes. From 24 limbs up (32 for three residues) the
    // calls take the SME2 single-call path; the smaller sizes take the scalar path.
    let order = [256, 64, 128, 32, 48, 24, 96, 16, 192, 28, 8, 64, 20, 256, 24];
    let mut shared = neon_kernel::MontScratch::new(256);

    for (step, &k) in order.iter().enumerate() {
        let n = make_modulus(k, step % 8, &mut rng);
        let m = Modulus::new(&n);
        let mut scr_ref = m.new_scratch();
        let xs: Vec<Vec<u64>> = (0..8).map(|_| rand_canonical(&n, &mut rng)).collect();
        let ys: Vec<Vec<u64>> = (0..8).map(|_| rand_canonical(&n, &mut rng)).collect();

        check_mont_ops_s::<8>(&m, &xs, &ys, &mut shared, &mut scr_ref, "shared_scr_s8");
        check_mont_ops_s::<5>(&m, &xs, &ys, &mut shared, &mut scr_ref, "shared_scr_s5");
        check_mont_ops_s::<3>(&m, &xs, &ys, &mut shared, &mut scr_ref, "shared_scr_s3");
    }
}
