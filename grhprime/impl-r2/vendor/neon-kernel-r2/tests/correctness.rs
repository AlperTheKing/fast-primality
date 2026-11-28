//! Comprehensive correctness suite for `neon_kernel`:
//! 1. Round-1 `pow_limb` edge-case matrix, `Send + Sync` stress, and 1,000,000+ random comparisons.
//! 2. `pow_wide` edge-case matrix (all dispatch boundaries & modulus shapes) and 1,000,000+ random
//!    comparisons against GMP's `mpz_powm` over 2..=512 limbs.
//! 3. Exhaustive Montgomery arithmetic, lazy-reduction layer (including maximal documented headroom
//!    `B * N * B^k - 1`), and `sqr_quadratic_small_c` / `mul_quadratic_small_c` differential checks
//!    against an `mpz` schoolbook reference (edge-case matrix + 1,000,000+ operations over 2..=512 limbs).
//!
//! Uses at most 4 worker threads.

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

struct Mpz(mpz_t);
impl Mpz {
    fn new() -> Self {
        unsafe {
            let mut z: mpz_t = std::mem::zeroed();
            __gmpz_init(z.as_mut_ptr());
            Self(z)
        }
    }
    #[inline]
    fn ptr(&self) -> *const __mpz_struct {
        self.0.as_ptr()
    }
    #[inline]
    fn mut_ptr(&mut self) -> *mut __mpz_struct {
        self.0.as_mut_ptr()
    }
    #[inline]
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
    #[inline]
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
    #[inline]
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

struct MpzRef {
    n: Mpz,
    e: Mpz,
    b: Mpz,
    r: Mpz,
    t0: Mpz,
    t1: Mpz,
    t2: Mpz,
    t3: Mpz,
    r_inv: Mpz,
}

impl MpzRef {
    fn new() -> Self {
        Self {
            n: Mpz::new(),
            e: Mpz::new(),
            b: Mpz::new(),
            r: Mpz::new(),
            t0: Mpz::new(),
            t1: Mpz::new(),
            t2: Mpz::new(),
            t3: Mpz::new(),
            r_inv: Mpz::new(),
        }
    }

    #[inline]
    fn powm_limb(&mut self, b: u64, e: &[u64], n: &[u64], out: &mut [u64]) {
        self.n.set_limbs(n);
        self.e.set_limbs(e);
        self.b.set_u64(b);
        unsafe {
            __gmpz_powm(self.r.mut_ptr(), self.b.ptr(), self.e.ptr(), self.n.ptr());
        }
        self.r.export_limbs(out);
    }

    #[inline]
    fn powm_wide(&mut self, base: &[u64], e: &[u64], n: &[u64], out: &mut [u64]) {
        self.n.set_limbs(n);
        self.e.set_limbs(e);
        self.b.set_limbs(base);
        unsafe {
            __gmpz_powm(self.r.mut_ptr(), self.b.ptr(), self.e.ptr(), self.n.ptr());
        }
        self.r.export_limbs(out);
    }

    /// Set modulus `n` and precompute `R^(-1) = (2^(64*k))^(-1) mod n` for Montgomery reference ops.
    fn set_modulus(&mut self, n: &[u64]) {
        self.n.set_limbs(n);
        unsafe {
            __gmpz_set_ui(self.t0.mut_ptr(), 1);
            __gmpz_mul_2exp(self.t0.mut_ptr(), self.t0.ptr(), (n.len() * 64) as u64);
            let ok = __gmpz_invert(self.r_inv.mut_ptr(), self.t0.ptr(), self.n.ptr());
            assert_ne!(ok, 0, "odd modulus must be invertible mod 2^(64k)");
        }
    }

    fn to_mont_ref(&mut self, a: &[u64], k: usize, out: &mut [u64]) {
        self.t0.set_limbs(a);
        unsafe {
            __gmpz_mul_2exp(self.t1.mut_ptr(), self.t0.ptr(), (k * 64) as u64);
            __gmpz_fdiv_r(self.r.mut_ptr(), self.t1.ptr(), self.n.ptr());
        }
        self.r.export_limbs(out);
    }

    fn from_mont_ref(&mut self, a: &[u64], out: &mut [u64]) {
        self.t0.set_limbs(a);
        unsafe {
            __gmpz_mul(self.t1.mut_ptr(), self.t0.ptr(), self.r_inv.ptr());
            __gmpz_fdiv_r(self.r.mut_ptr(), self.t1.ptr(), self.n.ptr());
        }
        self.r.export_limbs(out);
    }

    fn mont_mul_ref(&mut self, a: &[u64], b: &[u64], out: &mut [u64]) {
        self.t0.set_limbs(a);
        self.t1.set_limbs(b);
        unsafe {
            __gmpz_mul(self.t2.mut_ptr(), self.t0.ptr(), self.t1.ptr());
            __gmpz_mul(self.t3.mut_ptr(), self.t2.ptr(), self.r_inv.ptr());
            __gmpz_fdiv_r(self.r.mut_ptr(), self.t3.ptr(), self.n.ptr());
        }
        self.r.export_limbs(out);
    }

    fn add_mod_ref(&mut self, a: &[u64], b: &[u64], out: &mut [u64]) {
        self.t0.set_limbs(a);
        self.t1.set_limbs(b);
        unsafe {
            __gmpz_add(self.t2.mut_ptr(), self.t0.ptr(), self.t1.ptr());
            __gmpz_fdiv_r(self.r.mut_ptr(), self.t2.ptr(), self.n.ptr());
        }
        self.r.export_limbs(out);
    }

    fn sub_mod_ref(&mut self, a: &[u64], b: &[u64], out: &mut [u64]) {
        self.t0.set_limbs(a);
        self.t1.set_limbs(b);
        unsafe {
            __gmpz_sub(self.t2.mut_ptr(), self.t0.ptr(), self.t1.ptr());
            __gmpz_fdiv_r(self.r.mut_ptr(), self.t2.ptr(), self.n.ptr());
        }
        self.r.export_limbs(out);
    }

    fn neg_mod_ref(&mut self, a: &[u64], out: &mut [u64]) {
        self.t0.set_limbs(a);
        unsafe {
            __gmpz_neg(self.t1.mut_ptr(), self.t0.ptr());
            __gmpz_fdiv_r(self.r.mut_ptr(), self.t1.ptr(), self.n.ptr());
        }
        self.r.export_limbs(out);
    }

    fn mul_u64_mod_ref(&mut self, a: &[u64], c: u64, out: &mut [u64]) {
        self.t0.set_limbs(a);
        unsafe {
            __gmpz_mul_ui(self.t1.mut_ptr(), self.t0.ptr(), c);
            __gmpz_fdiv_r(self.r.mut_ptr(), self.t1.ptr(), self.n.ptr());
        }
        self.r.export_limbs(out);
    }

    fn halve_mod_ref(&mut self, a: &[u64], out: &mut [u64]) {
        self.t0.set_limbs(a);
        unsafe {
            __gmpz_set_ui(self.t1.mut_ptr(), 2);
            __gmpz_invert(self.t2.mut_ptr(), self.t1.ptr(), self.n.ptr());
            __gmpz_mul(self.t3.mut_ptr(), self.t0.ptr(), self.t2.ptr());
            __gmpz_fdiv_r(self.r.mut_ptr(), self.t3.ptr(), self.n.ptr());
        }
        self.r.export_limbs(out);
    }

    fn reduce_double_ref(&mut self, acc: &[u64], out: &mut [u64]) {
        self.t0.set_limbs(acc);
        unsafe {
            __gmpz_mul(self.t1.mut_ptr(), self.t0.ptr(), self.r_inv.ptr());
            __gmpz_fdiv_r(self.r.mut_ptr(), self.t1.ptr(), self.n.ptr());
        }
        self.r.export_limbs(out);
    }

    /// Schoolbook reference for `(a + b x)^2` in `Z_N[x] / (x^2 - c)` on Montgomery residues.
    fn sqr_quad_ref(
        &mut self,
        a: &[u64],
        b: &[u64],
        c_abs: u64,
        c_neg: bool,
        oa: &mut [u64],
        ob: &mut [u64],
    ) {
        self.t0.set_limbs(a);
        self.t1.set_limbs(b);
        unsafe {
            // a^2 + c * b^2 (in Montgomery form: (a^2 + c * b^2) * R^-1 mod N)
            __gmpz_mul(self.t2.mut_ptr(), self.t0.ptr(), self.t0.ptr()); // a^2
            __gmpz_mul(self.t3.mut_ptr(), self.t1.ptr(), self.t1.ptr()); // b^2
            __gmpz_mul_ui(self.t3.mut_ptr(), self.t3.ptr(), c_abs); // c_abs * b^2
            if c_neg {
                __gmpz_sub(self.t2.mut_ptr(), self.t2.ptr(), self.t3.ptr());
            } else {
                __gmpz_add(self.t2.mut_ptr(), self.t2.ptr(), self.t3.ptr());
            }
            __gmpz_mul(self.t2.mut_ptr(), self.t2.ptr(), self.r_inv.ptr());
            __gmpz_fdiv_r(self.r.mut_ptr(), self.t2.ptr(), self.n.ptr());
            self.r.export_limbs(oa);

            // 2 * a * b * R^-1 mod N
            __gmpz_mul(self.t2.mut_ptr(), self.t0.ptr(), self.t1.ptr());
            __gmpz_mul_ui(self.t2.mut_ptr(), self.t2.ptr(), 2);
            __gmpz_mul(self.t2.mut_ptr(), self.t2.ptr(), self.r_inv.ptr());
            __gmpz_fdiv_r(self.r.mut_ptr(), self.t2.ptr(), self.n.ptr());
            self.r.export_limbs(ob);
        }
    }

    /// Schoolbook reference for `(a + b x)(d + e x)` in `Z_N[x] / (x^2 - c)` on Montgomery residues.
    fn mul_quad_ref(
        &mut self,
        a: &[u64],
        b: &[u64],
        d: &[u64],
        e: &[u64],
        c_abs: u64,
        c_neg: bool,
        oa: &mut [u64],
        ob: &mut [u64],
    ) {
        let mut ma = Mpz::new();
        let mut mb = Mpz::new();
        let mut md = Mpz::new();
        let mut me = Mpz::new();
        ma.set_limbs(a);
        mb.set_limbs(b);
        md.set_limbs(d);
        me.set_limbs(e);
        unsafe {
            // (a*d + c * b*e) * R^-1 mod N
            __gmpz_mul(self.t0.mut_ptr(), ma.ptr(), md.ptr());
            __gmpz_mul(self.t1.mut_ptr(), mb.ptr(), me.ptr());
            __gmpz_mul_ui(self.t1.mut_ptr(), self.t1.ptr(), c_abs);
            if c_neg {
                __gmpz_sub(self.t0.mut_ptr(), self.t0.ptr(), self.t1.ptr());
            } else {
                __gmpz_add(self.t0.mut_ptr(), self.t0.ptr(), self.t1.ptr());
            }
            __gmpz_mul(self.t0.mut_ptr(), self.t0.ptr(), self.r_inv.ptr());
            __gmpz_fdiv_r(self.r.mut_ptr(), self.t0.ptr(), self.n.ptr());
            self.r.export_limbs(oa);

            // (a*e + b*d) * R^-1 mod N
            __gmpz_mul(self.t0.mut_ptr(), ma.ptr(), me.ptr());
            __gmpz_mul(self.t1.mut_ptr(), mb.ptr(), md.ptr());
            __gmpz_add(self.t0.mut_ptr(), self.t0.ptr(), self.t1.ptr());
            __gmpz_mul(self.t0.mut_ptr(), self.t0.ptr(), self.r_inv.ptr());
            __gmpz_fdiv_r(self.r.mut_ptr(), self.t0.ptr(), self.n.ptr());
            self.r.export_limbs(ob);
        }
    }
}

fn assert_canonical(val: &[u64], n: &[u64], label: &str) {
    assert_eq!(val.len(), n.len());
    let mut lt = false;
    for i in (0..n.len()).rev() {
        if val[i] != n[i] {
            lt = val[i] < n[i];
            break;
        }
    }
    assert!(lt, "Non-canonical result (>= N) on {}", label);
}

fn gen_canonical_residue(rng: &mut Rng, n: &[u64]) -> Vec<u64> {
    let k = n.len();
    let mut x = vec![0u64; k];
    for l in &mut x {
        *l = rng.next_u64();
    }
    let top = n[k - 1];
    if top == 1 {
        x[k - 1] = rng.next_u64() & 1;
        if x[k - 1] == 1 {
            // Ensure strictly < n
            for i in (0..k).rev() {
                if x[i] != n[i] {
                    if x[i] > n[i] {
                        x[k - 1] = 0;
                    }
                    break;
                }
                if i == 0 {
                    x[0] = n[0] - 1;
                }
            }
        }
    } else {
        x[k - 1] %= top;
    }
    x
}

fn n_minus_1(n: &[u64]) -> Vec<u64> {
    let mut v = n.to_vec();
    v[0] -= 1; // n is odd, so n[0] >= 1
    v
}

/// Construct the exact maximal documented double-length accumulator `D_max = B * N * B^k - 1`
/// (in `2*k + 1` limbs), where `B = 2^64`.
fn build_max_headroom_double(n: &[u64]) -> Vec<u64> {
    let k = n.len();
    let mut d = vec![0u64; 2 * k + 1];
    // B * N * B^k has limbs: d[0..k+1] = 0, d[k+1..=2k] = n[0..k].
    // Wait: B * N * B^k = N * B^(k+1), which sits at indices k+1 ..= 2*k (length k)!
    // Subtracting 1 borrows across indices 0..=k (setting them to u64::MAX) and subtracts 1
    // from d[k+1] = n[0] (which is odd >= 1, so n[0] - 1 >= 0, no further borrow!).
    for i in 0..=k {
        d[i] = u64::MAX;
    }
    d[k + 1] = n[0] - 1;
    for i in 1..k {
        d[k + 1 + i] = n[i];
    }
    d
}

fn build_edge_moduli(rng: &mut Rng, k: usize) -> Vec<(&'static str, Vec<u64>)> {
    let mut moduli: Vec<(&'static str, Vec<u64>)> = Vec::new();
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
    // 4. All-ones limbs: N = 2^(64k) - 1 (tests d1 == 0)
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
    // 6. Boundary of shift1 lower: top limb = 0x5555_5555_5555_5555, rest all ones (shift1)
    {
        let mut n = vec![u64::MAX; k];
        n[k - 1] = 0x5555_5555_5555_5555;
        moduli.push(("shift1_lower", n));
    }
    // 7. Boundary of shift1 upper: top limb = 2^63 - 1, rest all ones (shift1, d1 == 0)
    {
        let mut n = vec![u64::MAX; k];
        n[k - 1] = (1u64 << 63) - 1;
        moduli.push(("shift1_upper_d1_zero", n));
    }
    // 8. Composite modulus divisible by 3 * 5 * 7 * 11 * 65537 = 75_695_235
    {
        let mut n = vec![0u64; k];
        for l in &mut n {
            *l = rng.next_u64();
        }
        n[k - 1] |= 1u64 << 63;
        let f: u64 = 75_695_235;
        let mut rem = 0u128;
        for i in (0..k).rev() {
            rem = ((rem << 64) | (n[i] as u128)) % (f as u128);
        }
        let mut borrow = rem as u64;
        for i in 0..k {
            let (d, b) = n[i].overflowing_sub(borrow);
            n[i] = d;
            borrow = b as u64;
        }
        if n[0] & 1 == 0 {
            let mut carry = f;
            for i in 0..k {
                let (s, c) = n[i].overflowing_add(carry);
                n[i] = s;
                carry = c as u64;
            }
        }
        moduli.push(("composite_factor", n));
    }
    moduli
}

fn check_pow_limb(mpz: &mut MpzRef, m: &Modulus, n: &[u64], b: u64, e: &[u64], label: &str) {
    let k = n.len();
    assert_eq!(m.limbs(), k);
    let mut got = vec![0xDEAD_BEEF_DEAD_BEEFu64; k];
    let mut want = vec![0u64; k];
    m.pow_limb(b, e, &mut got);
    mpz.powm_limb(b, e, n, &mut want);
    assert_eq!(got, want, "pow_limb MISMATCH on {} (k={}, b={:#x})", label, k, b);
    assert_canonical(&got, n, label);
}

fn check_pow_wide(mpz: &mut MpzRef, m: &Modulus, n: &[u64], base: &[u64], e: &[u64], label: &str) {
    let k = n.len();
    assert_eq!(m.limbs(), k);
    let mut got = vec![0xCAFE_BABE_CAFE_BABEu64; k];
    let mut want = vec![0u64; k];
    m.pow_wide(base, e, &mut got);
    mpz.powm_wide(base, e, n, &mut want);
    assert_eq!(got, want, "pow_wide MISMATCH on {} (k={}, n_top={:#x})", label, k, n[k - 1]);
    assert_canonical(&got, n, label);
}

#[test]
fn edge_cases_all_regimes() {
    let mut mpz = MpzRef::new();
    let mut rng = Rng(0xC0FFEE_2026);

    // Every dispatch boundary: fixed 2..=16 (inc. 6/7, 11/12/13), Karatsuba 17..=28,
    // redc_1/redc_2 36/37, redc_2/redc_n 56/57 and 59/60, up to 512 limbs.
    let ks = [
        2usize, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 20, 23, 24, 27, 28, 29,
        32, 36, 37, 38, 48, 56, 57, 58, 59, 60, 61, 64, 96, 128, 256, 512,
    ];

    let limb_bases = [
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

    let quad_cs = [
        0u64,
        1,
        2,
        3,
        4,
        5,
        7,
        17,
        (1u64 << 32) - 1,
        1u64 << 63,
        u64::MAX - 1,
        u64::MAX,
    ];

    for &k in &ks {
        let moduli = build_edge_moduli(&mut rng, k);

        let mut exps: Vec<(&str, Vec<u64>)> = vec![
            ("e=1", vec![1]),
            ("e=1_padded", vec![1, 0, 0]),
            ("e=2", vec![2]),
            ("e=3", vec![3]),
            ("e=7", vec![7]),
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
            let mut e_run = vec![0u64; k];
            e_run[0] = 0xFFFF_FFFF_0000_0001;
            e_run[k / 2] = u64::MAX;
            e_run[k - 1] = 1u64 << 62;
            exps.push(("e=full_runs", e_run));
        }

        for (mname, n) in &moduli {
            let modulus = Modulus::new(n);
            mpz.set_modulus(n);
            let mut scr = modulus.new_scratch();
            let nm1 = n_minus_1(n);
            let zero = vec![0u64; k];
            let mut one = vec![0u64; k];
            one[0] = 1;
            let rand_a = gen_canonical_residue(&mut rng, n);
            let rand_b = gen_canonical_residue(&mut rng, n);
            let rand_d = gen_canonical_residue(&mut rng, n);
            let rand_e = gen_canonical_residue(&mut rng, n);

            // ---- 1. pow_limb & pow_wide edge cases ----
            let wide_bases: [(&str, Vec<u64>); 5] = [
                ("b=0", zero.clone()),
                ("b=1", one.clone()),
                ("b=2", {
                    let mut v = vec![0u64; k];
                    v[0] = 2;
                    v
                }),
                ("b=N-1", nm1.clone()),
                ("b=rand", rand_a.clone()),
            ];

            for (ename, e) in &exps {
                if k <= 64 {
                    for &b in &limb_bases {
                        check_pow_limb(&mut mpz, &modulus, n, b, e, &format!("{}/{}", mname, ename));
                    }
                    if *mname == "composite_factor" {
                        for &bf in &[3u64, 5, 7, 11, 65537, 75_695_235, 75_695_235 * 3] {
                            check_pow_limb(&mut mpz, &modulus, n, bf, e, &format!("factor/{}", ename));
                        }
                    }
                    for (bname, wb) in &wide_bases {
                        check_pow_wide(
                            &mut mpz,
                            &modulus,
                            n,
                            wb,
                            e,
                            &format!("{}/{}/{}", mname, ename, bname),
                        );
                    }
                } else {
                    for &b in &[0u64, 1, 2, 3, 2_642_245, 2_642_246, u64::MAX, 75_695_235] {
                        check_pow_limb(&mut mpz, &modulus, n, b, e, &format!("{}/{}", mname, ename));
                    }
                    for (bname, wb) in &[&wide_bases[0], &wide_bases[1], &wide_bases[3], &wide_bases[4]] {
                        check_pow_wide(
                            &mut mpz,
                            &modulus,
                            n,
                            wb,
                            e,
                            &format!("{}/{}/{}", mname, ename, bname),
                        );
                    }
                }
            }

            // ---- 2. Montgomery + Lazy maximal headroom + Quadratic helpers edge cases ----
            let mut got = vec![0u64; k];
            let mut got2 = vec![0u64; k];
            let mut want = vec![0u64; k];
            let mut want2 = vec![0u64; k];
            let mut ma = vec![0u64; k];
            let mut mb = vec![0u64; k];
            let mut md = vec![0u64; k];
            let mut me = vec![0u64; k];
            let mut mnm1 = vec![0u64; k];

            modulus.to_mont(&rand_a, &mut ma, &mut scr);
            mpz.to_mont_ref(&rand_a, k, &mut want);
            assert_eq!(ma, want, "to_mont edge k={} {}", k, mname);
            assert_canonical(&ma, n, "to_mont");

            modulus.from_mont(&ma, &mut got, &mut scr);
            mpz.from_mont_ref(&ma, &mut want);
            assert_eq!(got, rand_a, "from_mont roundtrip k={} {}", k, mname);
            assert_eq!(got, want, "from_mont ref k={} {}", k, mname);

            modulus.to_mont(&rand_b, &mut mb, &mut scr);
            modulus.to_mont(&rand_d, &mut md, &mut scr);
            modulus.to_mont(&rand_e, &mut me, &mut scr);
            modulus.to_mont(&nm1, &mut mnm1, &mut scr);

            // mont_one, mont_is_zero, mont_is_one, mont_eq
            assert!(modulus.mont_is_zero(&zero));
            assert!(!modulus.mont_is_zero(modulus.mont_one()));
            assert!(modulus.mont_is_one(modulus.mont_one()));
            assert!(modulus.mont_eq(&ma, &ma));
            assert_eq!(modulus.mont_eq(&ma, &mb), ma == mb);

            // to_mont_u64 & mont_mul_u64 for edge c values
            for &c in &quad_cs {
                modulus.to_mont_u64(c, &mut got, &mut scr);
                let mut cv = vec![0u64; k];
                cv[0] = c;
                mpz.to_mont_ref(&cv, k, &mut want);
                assert_eq!(got, want, "to_mont_u64 c={:#x} k={} {}", c, k, mname);
                assert_canonical(&got, n, "to_mont_u64");

                for src in [&zero, &mnm1, &ma] {
                    modulus.mont_mul_u64(src, c, &mut got, &mut scr);
                    mpz.mul_u64_mod_ref(src, c, &mut want);
                    assert_eq!(got, want, "mont_mul_u64 c={:#x} k={} {}", c, k, mname);
                    assert_canonical(&got, n, "mont_mul_u64");
                }
            }

            // add, sub, neg, double, halve, mul, sqr on edge inputs (0, N-1, rand)
            for &(x, y) in &[
                (&zero, &zero),
                (&zero, &nm1),
                (&nm1, &zero),
                (&nm1, &nm1),
                (&ma, &mb),
                (&ma, &nm1),
                (&nm1, &ma),
            ] {
                modulus.mont_add(x, y, &mut got);
                mpz.add_mod_ref(x, y, &mut want);
                assert_eq!(got, want, "mont_add k={} {}", k, mname);
                assert_canonical(&got, n, "mont_add");

                modulus.mont_sub(x, y, &mut got);
                mpz.sub_mod_ref(x, y, &mut want);
                assert_eq!(got, want, "mont_sub k={} {}", k, mname);
                assert_canonical(&got, n, "mont_sub");

                modulus.mont_neg(x, &mut got);
                mpz.neg_mod_ref(x, &mut want);
                assert_eq!(got, want, "mont_neg k={} {}", k, mname);
                assert_canonical(&got, n, "mont_neg");

                modulus.mont_double(x, &mut got);
                mpz.add_mod_ref(x, x, &mut want);
                assert_eq!(got, want, "mont_double k={} {}", k, mname);
                assert_canonical(&got, n, "mont_double");

                modulus.mont_halve(x, &mut got);
                mpz.halve_mod_ref(x, &mut want);
                assert_eq!(got, want, "mont_halve k={} {}", k, mname);
                assert_canonical(&got, n, "mont_halve");

                modulus.mont_mul(x, y, &mut got, &mut scr);
                mpz.mont_mul_ref(x, y, &mut want);
                assert_eq!(got, want, "mont_mul k={} {}", k, mname);
                assert_canonical(&got, n, "mont_mul");

                modulus.mont_sqr(x, &mut got, &mut scr);
                mpz.mont_mul_ref(x, x, &mut want);
                assert_eq!(got, want, "mont_sqr k={} {}", k, mname);
                assert_canonical(&got, n, "mont_sqr");
            }

            // ---- 3. Lazy-reduction layer at MAXIMAL documented headroom (B * N * B^k - 1) ----
            let dlen = modulus.double_limbs();
            let d_max = build_max_headroom_double(n);
            let d_zero = vec![0u64; dlen];

            // 3a. reduce_double(D_max)
            let mut acc = d_max.clone();
            modulus.reduce_double(&mut acc, &mut got, &mut scr);
            mpz.reduce_double_ref(&d_max, &mut want);
            assert_eq!(got, want, "reduce_double(D_max) k={} {}", k, mname);
            assert_canonical(&got, n, "reduce_double(D_max)");

            // 3b. double_sub(0, D_max) -> maximal borrow recovery!
            let mut d_sub = vec![0u64; dlen];
            modulus.double_sub(&d_zero, &d_max, &mut d_sub);
            modulus.reduce_double(&mut d_sub, &mut got, &mut scr);
            mpz.reduce_double_ref(&d_max, &mut want2);
            mpz.neg_mod_ref(&want2, &mut want);
            assert_eq!(got, want, "double_sub(0, D_max) k={} {}", k, mname);
            assert_canonical(&got, n, "double_sub(0, D_max)");

            // 3c. (N-1)^2 + u64::MAX * (N-1)^2 and 0 - u64::MAX * (N-1)^2
            let mut d1 = vec![0u64; dlen];
            let mut d2 = vec![0u64; dlen];
            modulus.sqr_unreduced(&nm1, &mut d1);
            modulus.sqr_unreduced(&nm1, &mut d2);
            let mut d_acc = d1.clone();
            modulus.double_add_mul_u64(&mut d_acc, &d2, u64::MAX);
            mpz.reduce_double_ref(&d_acc, &mut want);
            modulus.reduce_double(&mut d_acc, &mut got, &mut scr);
            assert_eq!(got, want, "double_add_mul_u64 max k={} {}", k, mname);

            let mut d_acc2 = d_zero.clone();
            modulus.double_sub_mul_u64(&mut d_acc2, &d2, u64::MAX);
            modulus.reduce_double(&mut d_acc2, &mut got, &mut scr);
            // Expected: (-u64::MAX * (N-1)^2) * R^-1 = (-u64::MAX * 1) * R^-1 mod N
            let mut d_scaled = vec![0u64; dlen];
            modulus.double_mul_u64(&d2, u64::MAX, &mut d_scaled);
            mpz.reduce_double_ref(&d_scaled, &mut want2);
            mpz.neg_mod_ref(&want2, &mut want);
            assert_eq!(got, want, "double_sub_mul_u64 max k={} {}", k, mname);

            // ---- 4. Quadratic helpers edge cases across all c_abs & signs ----
            for &c_abs in &quad_cs {
                for c_neg in [false, true] {
                    // Test on (N-1, N-1), (0, N-1), (rand_a, rand_b)
                    for &(xa, xb) in &[(&nm1, &nm1), (&zero, &nm1), (&ma, &mb)] {
                        modulus.sqr_quadratic_small_c(
                            xa, xb, c_abs, c_neg, &mut got, &mut got2, &mut scr,
                        );
                        mpz.sqr_quad_ref(xa, xb, c_abs, c_neg, &mut want, &mut want2);
                        assert_eq!(
                            (&got, &got2),
                            (&want, &want2),
                            "sqr_quad edge k={} {} c={} neg={}",
                            k, mname, c_abs, c_neg
                        );
                        assert_canonical(&got, n, "sqr_quad oa");
                        assert_canonical(&got2, n, "sqr_quad ob");
                    }
                    for &(xa, xb, xd, xe) in &[
                        (&nm1, &nm1, &nm1, &nm1),
                        (&zero, &nm1, &nm1, &zero),
                        (&ma, &mb, &md, &me),
                    ] {
                        modulus.mul_quadratic_small_c(
                            xa, xb, xd, xe, c_abs, c_neg, &mut got, &mut got2, &mut scr,
                        );
                        mpz.mul_quad_ref(xa, xb, xd, xe, c_abs, c_neg, &mut want, &mut want2);
                        assert_eq!(
                            (&got, &got2),
                            (&want, &want2),
                            "mul_quad edge k={} {} c={} neg={}",
                            k, mname, c_abs, c_neg
                        );
                        assert_canonical(&got, n, "mul_quad oa");
                        assert_canonical(&got2, n, "mul_quad ob");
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
                let mut mpz = MpzRef::new();
                mpz.set_modulus(nref);
                let mut scr = mref.new_scratch();
                let mut trng = Rng(0x1000u64.wrapping_add(tid.wrapping_mul(99991)));
                let mut oa = vec![0u64; k];
                let mut ob = vec![0u64; k];
                let mut wa = vec![0u64; k];
                let mut wb = vec![0u64; k];
                for _ in 0..100 {
                    let b = trng.next_u64();
                    let wb_vec = gen_canonical_residue(&mut trng, nref);
                    let mut e = vec![0u64; k];
                    for l in &mut e {
                        *l = trng.next_u64();
                    }
                    e[0] |= 1;
                    check_pow_limb(&mut mpz, mref, nref, b, &e, "concurrent_limb");
                    check_pow_wide(&mut mpz, mref, nref, &wb_vec, &e, "concurrent_wide");
                    let a = gen_canonical_residue(&mut trng, nref);
                    let b2 = gen_canonical_residue(&mut trng, nref);
                    let c = trng.next_u64();
                    let neg = (trng.next_u64() & 1) != 0;
                    mref.sqr_quadratic_small_c(&a, &b2, c, neg, &mut oa, &mut ob, &mut scr);
                    mpz.sqr_quad_ref(&a, &b2, c, neg, &mut wa, &mut wb);
                    assert_eq!((&oa, &ob), (&wa, &wb));
                }
            });
        }
    });
}

fn gen_random_modulus(rng: &mut Rng, k: usize) -> Vec<u64> {
    let mut n = vec![0u64; k];
    for l in &mut n {
        *l = rng.next_u64();
    }
    n[0] |= 1;
    match rng.next_u64() & 7 {
        0..=3 => n[k - 1] |= 1u64 << 63,
        4 => n[k - 1] = 1,
        5 => {
            n[k - 1] = 0x5555_5555_5555_5555 + (rng.next_u64() % 0x2AAA_AAAA_AAAA_AAAB);
        }
        6 => n[k - 1] = u64::MAX,
        _ => {
            if n[k - 1] == 0 {
                n[k - 1] = 1;
            }
        }
    }
    n
}

#[test]
fn random_one_million_pow_limb_vs_mpz_powm() {
    let total_checked = AtomicUsize::new(0);
    let nthreads = 4usize;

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
                let mut mpz = MpzRef::new();
                let mut rng = Rng(
                    0x2026_1127_0000_0001u64
                        .wrapping_add((tid as u64).wrapping_mul(0x9e3779b97f4a7c15)),
                );
                let mut local_count = 0usize;

                for &(kmin, kmax, total_n, ecap) in buckets {
                    let per_thread = (total_n + nthreads - 1) / nthreads;
                    let span = kmax - kmin + 1;
                    let mut done = 0usize;
                    while done < per_thread {
                        let k = kmin + ((rng.next_u64() as usize) % span);
                        let n = gen_random_modulus(&mut rng, k);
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
                            mpz.powm_limb(b, &e, &n, &mut want);
                            assert_eq!(got, want, "pow_limb RANDOM MISMATCH k={}", k);
                            local_count += 1;
                        }
                        done += batch;
                    }
                }

                if tid == 0 {
                    for k in 129..=512 {
                        let n = gen_random_modulus(&mut rng, k);
                        let modulus = Modulus::new(&n);
                        let elen = if k == 256 || k == 512 { k } else { 2 };
                        let mut e = vec![0u64; elen];
                        for l in &mut e {
                            *l = rng.next_u64();
                        }
                        e[0] |= 1;
                        let b = rng.next_u64() | (1u64 << 63) | 1;
                        check_pow_limb(&mut mpz, &modulus, &n, b, &e, "pow_limb_exhaustive_k");
                        local_count += 1;
                    }
                }
                counter.fetch_add(local_count, Ordering::Relaxed);
            });
        }
    });

    let total = total_checked.load(Ordering::Relaxed);
    assert!(total >= 1_000_000, "Expected >= 1,000,000 pow_limb comparisons, got {}", total);
    eprintln!("Verified {} random pow_limb comparisons against mpz_powm (2..=512 limbs): ALL MATCH", total);
}

#[test]
fn random_one_million_pow_wide_vs_mpz_powm() {
    let total_checked = AtomicUsize::new(0);
    let nthreads = 4usize;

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
                let mut mpz = MpzRef::new();
                let mut rng = Rng(
                    0x2026_1127_AAAA_0001u64
                        .wrapping_add((tid as u64).wrapping_mul(0x9e3779b97f4a7c15)),
                );
                let mut local_count = 0usize;

                for &(kmin, kmax, total_n, ecap) in buckets {
                    let per_thread = (total_n + nthreads - 1) / nthreads;
                    let span = kmax - kmin + 1;
                    let mut done = 0usize;
                    while done < per_thread {
                        let k = kmin + ((rng.next_u64() as usize) % span);
                        let n = gen_random_modulus(&mut rng, k);
                        let modulus = Modulus::new(&n);
                        let batch = 5.min(per_thread - done);
                        let mut got = vec![0u64; k];
                        let mut want = vec![0u64; k];

                        for _ in 0..batch {
                            let base = match rng.next_u64() & 15 {
                                0 => vec![0u64; k],
                                1 => {
                                    let mut v = vec![0u64; k];
                                    v[0] = 1;
                                    v
                                }
                                2 => n_minus_1(&n),
                                _ => gen_canonical_residue(&mut rng, &n),
                            };
                            let elen = 1 + ((rng.next_u64() as usize) % ecap);
                            let mut e = vec![0u64; elen];
                            for l in &mut e {
                                *l = rng.next_u64();
                            }
                            if e.iter().all(|&w| w == 0) {
                                e[0] = 1;
                            }
                            modulus.pow_wide(&base, &e, &mut got);
                            mpz.powm_wide(&base, &e, &n, &mut want);
                            assert_eq!(got, want, "pow_wide RANDOM MISMATCH k={}, n_top={:#x}", k, n[k - 1]);
                            local_count += 1;
                        }
                        done += batch;
                    }
                }

                // Guarantee every single limb count 129..=512 is tested, with full-width e at 256 and 512.
                if tid == 0 {
                    for k in 129..=512 {
                        let n = gen_random_modulus(&mut rng, k);
                        let modulus = Modulus::new(&n);
                        let elen = if k == 256 || k == 512 { k } else { 2 };
                        let mut e = vec![0u64; elen];
                        for l in &mut e {
                            *l = rng.next_u64();
                        }
                        e[0] |= 1;
                        let base = gen_canonical_residue(&mut rng, &n);
                        check_pow_wide(&mut mpz, &modulus, &n, &base, &e, "pow_wide_exhaustive_k");
                        local_count += 1;
                    }
                }
                counter.fetch_add(local_count, Ordering::Relaxed);
            });
        }
    });

    let total = total_checked.load(Ordering::Relaxed);
    assert!(total >= 1_000_000, "Expected >= 1,000,000 pow_wide comparisons, got {}", total);
    eprintln!("Verified {} random pow_wide comparisons against mpz_powm (2..=512 limbs): ALL MATCH", total);
}

#[test]
fn random_one_million_mont_lazy_quad_vs_mpz() {
    // Verify >= 1,000,000 individual Montgomery, lazy-reduction, and quadratic-extension operations
    // against an independent mpz reference across all limb counts 2..=512.
    let total_ops = AtomicUsize::new(0);
    let nthreads = 4usize;

    // Each iteration executes 20 distinct verified operations (counted accurately).
    // Total iterations = 55,000 -> 1,100,000 verified operations!
    let buckets: &[(usize, usize, usize)] = &[
        (2, 4, 18_000),
        (5, 8, 14_000),
        (9, 16, 12_000),
        (17, 28, 5_000),
        (29, 59, 4_000),
        (60, 128, 1_500),
        (129, 512, 500),
    ];

    std::thread::scope(|s| {
        for tid in 0..nthreads {
            let counter = &total_ops;
            s.spawn(move || {
                let mut mpz = MpzRef::new();
                let mut rng = Rng(
                    0x2026_1127_BEEF_0001u64
                        .wrapping_add((tid as u64).wrapping_mul(0x9e3779b97f4a7c15)),
                );
                let mut local_ops = 0usize;

                for &(kmin, kmax, total_iters) in buckets {
                    let per_thread = (total_iters + nthreads - 1) / nthreads;
                    let span = kmax - kmin + 1;
                    let mut done = 0usize;
                    while done < per_thread {
                        let k = kmin + ((rng.next_u64() as usize) % span);
                        let n = gen_random_modulus(&mut rng, k);
                        let m = Modulus::new(&n);
                        mpz.set_modulus(&n);
                        let mut scr = m.new_scratch();
                        let dlen = m.double_limbs();

                        let mut got = vec![0u64; k];
                        let mut got2 = vec![0u64; k];
                        let mut want = vec![0u64; k];
                        let mut want2 = vec![0u64; k];
                        let mut ma = vec![0u64; k];
                        let mut mb = vec![0u64; k];
                        let mut md = vec![0u64; k];
                        let mut me = vec![0u64; k];
                        let mut d0 = vec![0u64; dlen];
                        let mut d1 = vec![0u64; dlen];
                        let mut d2 = vec![0u64; dlen];
                        let mut d3 = vec![0u64; dlen];

                        let batch = 10.min(per_thread - done);
                        for _ in 0..batch {
                            let a = gen_canonical_residue(&mut rng, &n);
                            let b = gen_canonical_residue(&mut rng, &n);
                            let d = gen_canonical_residue(&mut rng, &n);
                            let e = gen_canonical_residue(&mut rng, &n);
                            let c_abs = match rng.next_u64() & 15 {
                                0 => 0,
                                1 => 1,
                                2 => 2,
                                3 => 3,
                                4 => 4,
                                5 => 5,
                                6 => 7,
                                7 => u64::MAX,
                                _ => rng.next_u64(),
                            };
                            let c_neg = (rng.next_u64() & 1) != 0;

                            // 1. to_mont
                            m.to_mont(&a, &mut ma, &mut scr);
                            mpz.to_mont_ref(&a, k, &mut want);
                            assert_eq!(ma, want, "to_mont k={}", k);

                            // 2. from_mont
                            m.from_mont(&ma, &mut got, &mut scr);
                            assert_eq!(got, a, "from_mont k={}", k);

                            // 3. to_mont_u64
                            m.to_mont_u64(c_abs, &mut got, &mut scr);
                            let mut cv = vec![0u64; k];
                            cv[0] = c_abs;
                            mpz.to_mont_ref(&cv, k, &mut want);
                            assert_eq!(got, want, "to_mont_u64 k={}", k);

                            // Convert b, d, e into Mont form
                            m.to_mont(&b, &mut mb, &mut scr);
                            m.to_mont(&d, &mut md, &mut scr);
                            m.to_mont(&e, &mut me, &mut scr);

                            // 4. mont_mul
                            m.mont_mul(&ma, &mb, &mut got, &mut scr);
                            mpz.mont_mul_ref(&ma, &mb, &mut want);
                            assert_eq!(got, want, "mont_mul k={}", k);

                            // 5. mont_mul_assign
                            got2.copy_from_slice(&ma);
                            m.mont_mul_assign(&mut got2, &mb, &mut scr);
                            assert_eq!(got2, want, "mont_mul_assign k={}", k);

                            // 6. mont_sqr
                            m.mont_sqr(&ma, &mut got, &mut scr);
                            mpz.mont_mul_ref(&ma, &ma, &mut want);
                            assert_eq!(got, want, "mont_sqr k={}", k);

                            // 7. mont_sqr_in_place
                            got2.copy_from_slice(&ma);
                            m.mont_sqr_in_place(&mut got2, &mut scr);
                            assert_eq!(got2, want, "mont_sqr_in_place k={}", k);

                            // 8. mont_add & mont_add_assign
                            m.mont_add(&ma, &mb, &mut got);
                            mpz.add_mod_ref(&ma, &mb, &mut want);
                            assert_eq!(got, want, "mont_add k={}", k);
                            got2.copy_from_slice(&ma);
                            m.mont_add_assign(&mut got2, &mb);
                            assert_eq!(got2, want);

                            // 9. mont_sub & mont_sub_assign
                            m.mont_sub(&ma, &mb, &mut got);
                            mpz.sub_mod_ref(&ma, &mb, &mut want);
                            assert_eq!(got, want, "mont_sub k={}", k);
                            got2.copy_from_slice(&ma);
                            m.mont_sub_assign(&mut got2, &mb);
                            assert_eq!(got2, want);

                            // 10. mont_neg & mont_neg_in_place
                            m.mont_neg(&ma, &mut got);
                            mpz.neg_mod_ref(&ma, &mut want);
                            assert_eq!(got, want, "mont_neg k={}", k);
                            got2.copy_from_slice(&ma);
                            m.mont_neg_in_place(&mut got2);
                            assert_eq!(got2, want);

                            // 11. mont_double
                            m.mont_double(&ma, &mut got);
                            mpz.add_mod_ref(&ma, &ma, &mut want);
                            assert_eq!(got, want, "mont_double k={}", k);

                            // 12. mont_halve
                            m.mont_halve(&ma, &mut got);
                            mpz.halve_mod_ref(&ma, &mut want);
                            assert_eq!(got, want, "mont_halve k={}", k);

                            // 13. mont_mul_u64 & mont_mul_u64_assign
                            m.mont_mul_u64(&ma, c_abs, &mut got, &mut scr);
                            mpz.mul_u64_mod_ref(&ma, c_abs, &mut want);
                            assert_eq!(got, want, "mont_mul_u64 k={}", k);
                            got2.copy_from_slice(&ma);
                            m.mont_mul_u64_assign(&mut got2, c_abs, &mut scr);
                            assert_eq!(got2, want);

                            // 14. mont_eq / mont_is_zero / mont_is_one
                            assert_eq!(m.mont_eq(&ma, &mb), ma == mb);
                            assert_eq!(m.mont_is_zero(&ma), ma.iter().all(|&w| w == 0));
                            assert_eq!(m.mont_is_one(&ma), ma == m.mont_one());

                            // 15. mul_unreduced + double_add + reduce_double
                            m.mul_unreduced(&ma, &md, &mut d0);
                            m.sqr_unreduced(&mb, &mut d1);
                            m.double_add(&d0, &d1, &mut d2);
                            mpz.reduce_double_ref(&d2, &mut want);
                            m.reduce_double(&mut d2, &mut got, &mut scr);
                            assert_eq!(got, want, "lazy add+reduce k={}", k);

                            // 16. double_sub (general multi-term headroom) + reduce_double
                            m.double_mul_u64(&d1, c_abs, &mut d2);
                            m.double_sub(&d0, &d2, &mut d3);
                            m.reduce_double(&mut d3, &mut got, &mut scr);
                            // Reference: (ma*md - c_abs * mb^2) * R^-1 mod N
                            mpz.reduce_double_ref(&d0, &mut want);
                            mpz.reduce_double_ref(&d2, &mut want2);
                            mpz.sub_mod_ref(&want, &want2, &mut got2);
                            assert_eq!(got, got2, "lazy mul_u64+sub+reduce k={}", k);

                            // 17. double_add_mul_u64 + reduce_double
                            d2.copy_from_slice(&d0);
                            m.double_add_mul_u64(&mut d2, &d1, c_abs);
                            mpz.reduce_double_ref(&d2, &mut want);
                            m.reduce_double(&mut d2, &mut got, &mut scr);
                            assert_eq!(got, want, "double_add_mul_u64 k={}", k);

                            // 18. double_sub_mul_u64 + reduce_double
                            d2.copy_from_slice(&d0);
                            m.double_sub_mul_u64(&mut d2, &d1, c_abs);
                            m.reduce_double(&mut d2, &mut got, &mut scr);
                            assert_eq!(got, got2, "double_sub_mul_u64 k={}", k);

                            // 19. sqr_quadratic_small_c vs schoolbook mpz
                            m.sqr_quadratic_small_c(&ma, &mb, c_abs, c_neg, &mut got, &mut got2, &mut scr);
                            mpz.sqr_quad_ref(&ma, &mb, c_abs, c_neg, &mut want, &mut want2);
                            assert_eq!((&got, &got2), (&want, &want2), "sqr_quad k={} c={} neg={}", k, c_abs, c_neg);

                            // 20. mul_quadratic_small_c vs schoolbook mpz
                            m.mul_quadratic_small_c(&ma, &mb, &md, &me, c_abs, c_neg, &mut got, &mut got2, &mut scr);
                            mpz.mul_quad_ref(&ma, &mb, &md, &me, c_abs, c_neg, &mut want, &mut want2);
                            assert_eq!((&got, &got2), (&want, &want2), "mul_quad k={} c={} neg={}", k, c_abs, c_neg);

                            local_ops += 20;
                        }
                        done += batch;
                    }
                }
                counter.fetch_add(local_ops, Ordering::Relaxed);
            });
        }
    });

    let total = total_ops.load(Ordering::Relaxed);
    assert!(total >= 1_000_000, "Expected >= 1,000,000 Mont/lazy/quad ops, got {}", total);
    eprintln!("Verified {} random Montgomery/lazy/quadratic operations against mpz (2..=512 limbs): ALL MATCH", total);
}
