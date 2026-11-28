//! Comprehensive correctness suite for `neon_kernel::Modulus`:
//! - Exhaustive edge-case matrix across all regimes (2..=512 limbs)
//! - 1,000,000+ randomized differential comparisons against GMP's `mpz_powm` over 2..=512 limbs
//! - Concurrency check verifying `Modulus: Send + Sync`

use neon_kernel::gmp::*;
use neon_kernel::Modulus;
use std::ffi::c_void;
use std::sync::atomic::{AtomicUsize, Ordering};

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
}

struct MpzScratch {
    mz: mpz_t,
    ez: mpz_t,
    bz: mpz_t,
    rz: mpz_t,
}

impl MpzScratch {
    fn new() -> Self {
        unsafe {
            let mut s = Self {
                mz: std::mem::zeroed(),
                ez: std::mem::zeroed(),
                bz: std::mem::zeroed(),
                rz: std::mem::zeroed(),
            };
            __gmpz_init(s.mz.as_mut_ptr());
            __gmpz_init(s.ez.as_mut_ptr());
            __gmpz_init(s.bz.as_mut_ptr());
            __gmpz_init(s.rz.as_mut_ptr());
            s
        }
    }

    #[inline]
    fn powm(&mut self, b: u64, e: &[u64], n: &[u64], out: &mut [u64]) {
        unsafe {
            __gmpz_import(
                self.mz.as_mut_ptr(),
                n.len(),
                -1,
                8,
                0,
                0,
                n.as_ptr() as *const c_void,
            );
            __gmpz_import(
                self.ez.as_mut_ptr(),
                e.len(),
                -1,
                8,
                0,
                0,
                e.as_ptr() as *const c_void,
            );
            __gmpz_import(
                self.bz.as_mut_ptr(),
                1,
                -1,
                8,
                0,
                0,
                (&b as *const u64) as *const c_void,
            );
            __gmpz_powm(
                self.rz.as_mut_ptr(),
                self.bz.as_ptr(),
                self.ez.as_ptr(),
                self.mz.as_ptr(),
            );
            out.fill(0);
            let mut cnt = 0usize;
            __gmpz_export(
                out.as_mut_ptr() as *mut c_void,
                &mut cnt,
                -1,
                8,
                0,
                0,
                self.rz.as_ptr(),
            );
        }
    }
}

impl Drop for MpzScratch {
    fn drop(&mut self) {
        unsafe {
            __gmpz_clear(self.mz.as_mut_ptr());
            __gmpz_clear(self.ez.as_mut_ptr());
            __gmpz_clear(self.bz.as_mut_ptr());
            __gmpz_clear(self.rz.as_mut_ptr());
        }
    }
}

fn check_case(mpz: &mut MpzScratch, m: &Modulus, n: &[u64], b: u64, e: &[u64], label: &str) {
    let k = n.len();
    assert_eq!(m.limbs(), k);
    let mut got = vec![0xDEAD_BEEF_DEAD_BEEFu64; k];
    let mut want = vec![0u64; k];
    m.pow_limb(b, e, &mut got);
    mpz.powm(b, e, n, &mut want);
    assert_eq!(
        got, want,
        "MISMATCH on {} (k={}, b={:#x}, n_top={:#x}, e_len={})",
        label, k, b, n[k - 1], e.len()
    );
    // Also verify canonical range [0, n)
    let mut lt = false;
    for i in (0..k).rev() {
        if got[i] != n[i] {
            lt = got[i] < n[i];
            break;
        }
    }
    assert!(lt, "Non-canonical result (>= n) on {}", label);
}

#[test]
fn edge_cases_all_regimes() {
    let mut mpz = MpzScratch::new();
    let mut rng = Rng(0xC0FFEE_2026);

    // Representative limb counts spanning every dispatch boundary:
    // fixed 2..=16, Karatsuba 17..=28, GMP redc_2 29..=59, GMP redc_n >= 60 up to 512!
    let ks = [
        2usize, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 20, 23, 24, 27, 28, 29,
        32, 48, 59, 60, 61, 64, 96, 128, 256, 512,
    ];

    let bases = [
        0u64,
        1,
        2,
        3,
        5,
        17,
        565,
        566,
        2_642_245,
        2_642_246,
        (1u64 << 32) - 1,
        1u64 << 32,
        (1u64 << 63) - 1,
        1u64 << 63,
        u64::MAX - 1,
        u64::MAX,
    ];

    for &k in &ks {
        // Construct edge-case moduli for this k:
        let mut moduli: Vec<(&str, Vec<u64>)> = Vec::new();

        // 1. Top limb = 1, rest zeros except bit 0: N = B^(k-1) + 1
        {
            let mut n = vec![0u64; k];
            n[0] = 1;
            n[k - 1] = 1;
            moduli.push(("top_limb_1_min", n));
        }
        // 2. Top limb = 1, rest all ones: N = 2*B^(k-1) - 1
        {
            let mut n = vec![u64::MAX; k];
            n[k - 1] = 1;
            moduli.push(("top_limb_1_max", n));
        }
        // 3. Top bit set minimal: N = 2^(64k-1) + 1
        {
            let mut n = vec![0u64; k];
            n[0] = 1;
            n[k - 1] = 1u64 << 63;
            moduli.push(("top_bit_min", n));
        }
        // 4. All-ones limbs: N = 2^(64k) - 1 (tests d1 == 0!)
        {
            let n = vec![u64::MAX; k];
            moduli.push(("all_ones", n));
        }
        // 5. Boundary of scale/shift1: top limb = 0x5555_5555_5555_5554 (c_est = 3 -> scaled)
        {
            let mut n = vec![0u64; k];
            n[0] = 1;
            n[k - 1] = 0x5555_5555_5555_5554;
            moduli.push(("scale_boundary_3", n));
        }
        // 6. Boundary of shift1 lower: top limb = 0x5555_5555_5555_5555, rest all ones (c_est = 2 -> shift1)
        {
            let mut n = vec![u64::MAX; k];
            n[k - 1] = 0x5555_5555_5555_5555;
            moduli.push(("shift1_lower", n));
        }
        // 7. Boundary of shift1 upper: top limb = 0x7FFF_FFFF_FFFF_FFFF, rest all ones (c_est = 1 -> shift1, d1_s1 == 0!)
        {
            let mut n = vec![u64::MAX; k];
            n[k - 1] = (1u64 << 63) - 1;
            moduli.push(("shift1_upper_d1_zero", n));
        }
        // 8. Random modulus with small factor (multiple of 3 * 5 * 7 * 11 * 65537)
        {
            let mut n = vec![0u64; k];
            for l in &mut n {
                *l = rng.next_u64();
            }
            n[k - 1] |= 1u64 << 63;
            // Make divisible by 3*5*7*11*65537 = 75_695_235 (odd)
            let f: u64 = 75_695_235;
            let mut rem = 0u128;
            for i in (0..k).rev() {
                rem = ((rem << 64) | (n[i] as u128)) % (f as u128);
            }
            let r = rem as u64;
            let mut borrow = r;
            for i in 0..k {
                let (d, b) = n[i].overflowing_sub(borrow);
                n[i] = d;
                borrow = b as u64;
            }
            if n[0] & 1 == 0 {
                // Add f to make odd while staying divisible by f
                let mut carry = f;
                for i in 0..k {
                    let (s, c) = n[i].overflowing_add(carry);
                    n[i] = s;
                    carry = c as u64;
                }
            }
            moduli.push(("composite_factor", n));
        }

        // Edge-case exponents:
        let mut exps: Vec<(&str, Vec<u64>)> = vec![
            ("e=1", vec![1]),
            ("e=1_padded", vec![1, 0, 0]),
            ("e=2", vec![2]),
            ("e=3", vec![3]),
            ("e=63", vec![63]),
            ("e=64", vec![64]),
            ("e=2^63", vec![1u64 << 63]),
            ("e=2^64", vec![0, 1]),
            ("e=2^64+1", vec![1, 1]),
            ("e=2^64-1", vec![u64::MAX]),
            ("e=2^128", vec![0, 0, 1]),
            ("e=long_zeros", vec![1, 0, 0, 0, 1u64 << 63]),
            ("e=long_ones", vec![u64::MAX, u64::MAX, u64::MAX]),
            ("e=alt_bits", vec![0xAAAA_AAAA_AAAA_AAAA, 0x5555_5555_5555_5555]),
        ];
        if k <= 64 {
            // Also include an exponent of length k with long runs of zeros and ones
            let mut e_run = vec![0u64; k];
            e_run[0] = 0xFFFF_FFFF_0000_0001;
            e_run[k / 2] = u64::MAX;
            e_run[k - 1] = 1u64 << 62;
            exps.push(("e=full_runs", e_run));
        }

        for (mname, n) in &moduli {
            let modulus = Modulus::new(n);
            for (ename, e) in &exps {
                // Test subset of bases for very large k (256, 512), all bases for k <= 64
                if k <= 64 {
                    for &b in &bases {
                        check_case(&mut mpz, &modulus, n, b, e, &format!("{}/{}", mname, ename));
                    }
                    // Also b = multiple of small factor of N
                    if *mname == "composite_factor" {
                        for &bf in &[3u64, 5, 7, 11, 65537, 75_695_235, 75_695_235 * 3] {
                            check_case(&mut mpz, &modulus, n, bf, e, &format!("factor/{}", ename));
                        }
                    }
                } else {
                    for &b in &[0u64, 1, 2, 3, 2_642_245, 2_642_246, u64::MAX, 75_695_235] {
                        check_case(&mut mpz, &modulus, n, b, e, &format!("{}/{}", mname, ename));
                    }
                }
            }
        }
    }
}

#[test]
fn send_sync_concurrent_stress() {
    let mut rng = Rng(0x5A5A_1234);
    let k = 16;
    let mut n = vec![0u64; k];
    for l in &mut n {
        *l = rng.next_u64();
    }
    n[0] |= 1;
    n[k - 1] |= 1u64 << 63;
    let modulus = Modulus::new(&n);

    std::thread::scope(|s| {
        for tid in 0..4u64 {
            let mref = &modulus;
            let nref = &n;
            s.spawn(move || {
                let mut mpz = MpzScratch::new();
                let mut trng = Rng(0x1000 + tid * 99991);
                for _ in 0..200 {
                    let b = trng.next_u64();
                    let mut e = vec![0u64; k];
                    for l in &mut e {
                        *l = trng.next_u64();
                    }
                    e[0] |= 1;
                    check_case(&mut mpz, mref, nref, b, &e, "concurrent");
                }
            });
        }
    });
}

#[test]
fn random_one_million_vs_mpz_powm() {
    // 1,000,000+ randomized comparisons spanning 2 to 512 limbs across 8 worker threads.
    // Every single limb count in 2..=512 is tested, with heavy coverage across all regimes,
    // normalized and unnormalized moduli (top limb 1, shift1, random top limb, top bit set),
    // tiny/small/medium/full 64-bit bases, and short/medium/full exponents.
    let total_checked = AtomicUsize::new(0);
    let nthreads = 8usize;

    // Schedule of (k_min, k_max, total_tests_across_all_threads, max_exp_limbs_cap)
    // Sum = 1,000,500 random comparisons!
    let buckets: &[(usize, usize, usize, usize)] = &[
        (2, 2, 250_000, 2),
        (3, 3, 200_000, 3),
        (4, 4, 180_000, 4),
        (5, 8, 220_000, 8),
        (9, 16, 110_000, 16),
        (17, 28, 25_000, 28),
        (29, 59, 10_000, 59),
        (60, 64, 2_500, 64),
        (65, 128, 2_000, 16),
        (129, 256, 700, 8),
        (257, 512, 300, 4),
    ];

    std::thread::scope(|s| {
        for tid in 0..nthreads {
            let counter = &total_checked;
            s.spawn(move || {
                let mut mpz = MpzScratch::new();
                let mut rng = Rng(0x2026_1127_0000_0001u64.wrapping_add((tid as u64).wrapping_mul(0x9e3779b97f4a7c15)));
                let mut local_count = 0usize;

                for &(kmin, kmax, total_n, ecap) in buckets {
                    let per_thread = (total_n + nthreads - 1) / nthreads;
                    let span = kmax - kmin + 1;
                    // Reuse each generated modulus for 5 random (b, e) pairs to also exercise
                    // both Modulus::new and multi-base pow_limb reuse.
                    let mut done = 0usize;
                    while done < per_thread {
                        let k = kmin + ((rng.next_u64() as usize) % span);
                        let mut n = vec![0u64; k];
                        for l in &mut n {
                            *l = rng.next_u64();
                        }
                        n[0] |= 1;
                        // Mix top-limb distributions: normalized, random nonzero, shift1 band, top limb = 1, all-ones top
                        match rng.next_u64() & 7 {
                            0..=3 => n[k - 1] |= 1u64 << 63, // normalized
                            4 => n[k - 1] = 1,               // minimal unnormalized
                            5 => {
                                // shift1 band [0x5555_5555_5555_5555, 0x7FFF_FFFF_FFFF_FFFF]
                                n[k - 1] = 0x5555_5555_5555_5555
                                    + (rng.next_u64() % 0x2AAA_AAAA_AAAA_AAAB);
                            }
                            6 => n[k - 1] = u64::MAX, // d1 == 0
                            _ => {
                                if n[k - 1] == 0 {
                                    n[k - 1] = 1;
                                }
                            }
                        }
                        let modulus = Modulus::new(&n);
                        let batch = 5.min(per_thread - done);
                        let mut got = vec![0u64; k];
                        let mut want = vec![0u64; k];

                        for _ in 0..batch {
                            let b = match rng.next_u64() & 15 {
                                0 => 2,
                                1 => 3,
                                2 => rng.next_u64() % 2_642_246,
                                3 => u64::MAX,
                                _ => rng.next_u64(),
                            };
                            let elen = 1 + ((rng.next_u64() as usize) % ecap);
                            let mut e = vec![0u64; elen];
                            for l in &mut e {
                                *l = rng.next_u64();
                            }
                            if e.iter().all(|&w| w == 0) {
                                e[0] = 1;
                            }
                            modulus.pow_limb(b, &e, &mut got);
                            mpz.powm(b, &e, &n, &mut want);
                            assert_eq!(
                                got, want,
                                "RANDOM MISMATCH k={}, b={:#x}, n_top={:#x}, elen={}",
                                k, b, n[k - 1], elen
                            );
                            local_count += 1;
                        }
                        done += batch;
                    }
                }

                // Also guarantee every single limb count 129..=512 is hit at least once with full-width e on 512!
                if tid == 0 {
                    for k in 129..=512 {
                        let mut n = vec![0u64; k];
                        for l in &mut n {
                            *l = rng.next_u64();
                        }
                        n[0] |= 1;
                        if n[k - 1] == 0 {
                            n[k - 1] = 1;
                        }
                        let modulus = Modulus::new(&n);
                        let elen = if k == 256 || k == 512 { k } else { 2 };
                        let mut e = vec![0u64; elen];
                        for l in &mut e {
                            *l = rng.next_u64();
                        }
                        e[0] |= 1;
                        let b = rng.next_u64() | (1u64 << 63) | 1;
                        check_case(&mut mpz, &modulus, &n, b, &e, "exhaustive_k_coverage");
                        local_count += 1;
                    }
                }

                counter.fetch_add(local_count, Ordering::Relaxed);
            });
        }
    });

    let total = total_checked.load(Ordering::Relaxed);
    assert!(total >= 1_000_000, "Expected >= 1,000,000 comparisons, got {}", total);
    eprintln!("Verified {} random comparisons against mpz_powm (2..=512 limbs): ALL MATCH", total);
}
