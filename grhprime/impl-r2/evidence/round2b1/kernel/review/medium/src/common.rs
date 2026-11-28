//! Shared test-input generators and GMP mpz helpers for the review harnesses.
//! Nothing here calls the kernel; the kernel is reached only through `Modulus`.
#![allow(dead_code)]

use neon_kernel::gmp::*;
use std::ffi::{c_int, c_ulong, c_void};

unsafe extern "C" {
    pub fn __gmpz_set_ui(rop: *mut __mpz_struct, op: c_ulong);
    pub fn __gmpz_cmp(a: *const __mpz_struct, b: *const __mpz_struct) -> c_int;
    pub fn __gmpz_mul_ui(rop: *mut __mpz_struct, a: *const __mpz_struct, b: c_ulong);
    pub fn __gmpz_sub(rop: *mut __mpz_struct, a: *const __mpz_struct, b: *const __mpz_struct);
    pub fn __gmpz_divisible_p(a: *const __mpz_struct, d: *const __mpz_struct) -> c_int;
    pub fn __gmpz_tdiv_r(r: *mut __mpz_struct, n: *const __mpz_struct, d: *const __mpz_struct);
    pub fn __gmpz_sizeinbase(a: *const __mpz_struct, base: c_int) -> usize;
    pub fn __gmpz_mul(rop: *mut __mpz_struct, a: *const __mpz_struct, b: *const __mpz_struct);
    pub fn __gmpz_mul_2exp(rop: *mut __mpz_struct, a: *const __mpz_struct, b: c_ulong);
    pub fn __gmpz_invert(rop: *mut __mpz_struct, a: *const __mpz_struct, m: *const __mpz_struct) -> c_int;
    pub fn __gmpz_set(rop: *mut __mpz_struct, a: *const __mpz_struct);
    pub fn __gmpz_add(rop: *mut __mpz_struct, a: *const __mpz_struct, b: *const __mpz_struct);
    pub fn __gmpz_tdiv_q(q: *mut __mpz_struct, n: *const __mpz_struct, d: *const __mpz_struct);
    pub fn __gmpz_get_ui(a: *const __mpz_struct) -> c_ulong;
    pub fn __gmpz_sub_ui(rop: *mut __mpz_struct, a: *const __mpz_struct, b: c_ulong);
    pub fn __gmpz_add_ui(rop: *mut __mpz_struct, a: *const __mpz_struct, b: c_ulong);
}

pub struct Mpz(pub Box<__mpz_struct>);
impl Mpz {
    pub fn new() -> Mpz {
        let mut b = Box::new(__mpz_struct { _mp_alloc: 0, _mp_size: 0, _mp_d: std::ptr::null_mut() });
        unsafe { __gmpz_init(&mut *b) };
        Mpz(b)
    }
    pub fn p(&mut self) -> *mut __mpz_struct {
        &mut *self.0
    }
    pub fn c(&self) -> *const __mpz_struct {
        &*self.0
    }
    pub fn set_limbs(&mut self, l: &[u64]) {
        unsafe { __gmpz_import(self.p(), l.len(), -1, 8, 0, 0, l.as_ptr() as *const c_void) }
    }
    pub fn set_u64(&mut self, v: u64) {
        unsafe { __gmpz_set_ui(self.p(), v as c_ulong) }
    }
    /// Export into exactly k limbs; panics if the value needs more.
    pub fn to_limbs(&self, k: usize) -> Vec<u64> {
        let mut out = vec![0u64; k + 2];
        let mut cnt: usize = 0;
        unsafe {
            let need = (__gmpz_sizeinbase(self.c(), 2) + 63) / 64;
            assert!(need <= k + 1, "mpz too large to export");
            __gmpz_export(out.as_mut_ptr() as *mut c_void, &mut cnt, -1, 8, 0, 0, self.c());
        }
        assert!(cnt <= k, "exported value has {} limbs > {}", cnt, k);
        out.truncate(k);
        out
    }
}
impl Drop for Mpz {
    fn drop(&mut self) {
        unsafe { __gmpz_clear(self.p()) }
    }
}

/// Reference b^e mod n via mpz_powm.
pub struct Ref {
    b: Mpz,
    e: Mpz,
    n: Mpz,
    r: Mpz,
}
impl Ref {
    pub fn new() -> Ref {
        Ref { b: Mpz::new(), e: Mpz::new(), n: Mpz::new(), r: Mpz::new() }
    }
    pub fn powm(&mut self, b: u64, e: &[u64], n: &[u64]) -> Vec<u64> {
        self.b.set_u64(b);
        self.e.set_limbs(e);
        self.n.set_limbs(n);
        unsafe { __gmpz_powm(self.r.p(), self.b.c(), self.e.c(), self.n.c()) };
        self.r.to_limbs(n.len())
    }
}

// ------------------------------------------------------------------------------------------
// RNG: xoshiro256** seeded by splitmix64.
pub struct Rng {
    s: [u64; 4],
}
impl Rng {
    pub fn new(seed: u64) -> Rng {
        let mut z = seed;
        let mut s = [0u64; 4];
        for x in s.iter_mut() {
            z = z.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut v = z;
            v = (v ^ (v >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            v = (v ^ (v >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            *x = v ^ (v >> 31);
        }
        Rng { s }
    }
    pub fn next(&mut self) -> u64 {
        let r = self.s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        r
    }
    /// Uniform in [0, n), n >= 1.
    pub fn below(&mut self, n: u64) -> u64 {
        ((self.next() as u128 * n as u128) >> 64) as u64
    }
    pub fn idx(&mut self, n: usize) -> usize {
        self.below(n as u64) as usize
    }
    /// Uniform in [lo, hi] inclusive.
    pub fn range(&mut self, lo: u64, hi: u64) -> u64 {
        if lo == 0 && hi == u64::MAX {
            return self.next();
        }
        lo + self.below(hi - lo + 1)
    }
    pub fn chance(&mut self, p: f64) -> bool {
        ((self.next() >> 11) as f64) / ((1u64 << 53) as f64) < p
    }
    /// Random limb biased toward edge values.
    pub fn limb_edge(&mut self) -> u64 {
        match self.below(12) {
            0 => 0,
            1 => u64::MAX,
            2 => 1,
            3 => 1 << 63,
            4 => u64::MAX - 1,
            5 => (1 << 63) - 1,
            6 => (1 << 63) + 1,
            7 => 1u64 << self.below(64),
            8 => !(1u64 << self.below(64)),
            _ => self.next(),
        }
    }
    /// Random value with a log-uniform bit length in [1, 64].
    pub fn loguni(&mut self) -> u64 {
        let bits = 1 + self.below(64);
        let v = if bits == 64 { self.next() } else { self.next() & ((1u64 << bits) - 1) };
        v | (1u64 << (bits - 1))
    }
}

pub fn rand_limbs(r: &mut Rng, k: usize) -> Vec<u64> {
    match r.below(6) {
        0 => (0..k).map(|_| r.limb_edge()).collect(),
        1 => {
            // sparse
            let mut v = vec![0u64; k];
            for _ in 0..(1 + r.below(4)) {
                let bit = r.idx(64 * k);
                v[bit / 64] |= 1u64 << (bit % 64);
            }
            v
        }
        2 => {
            // runs of zero / all-ones limbs
            (0..k).map(|_| [0u64, u64::MAX, u64::MAX, r.next()][r.idx(4)]).collect()
        }
        _ => (0..k).map(|_| r.next()).collect(),
    }
}

// ------------------------------------------------------------------------------------------
// Small big-integer helpers on little-endian limb vectors.
pub fn mul_small(a: &[u64], s: u64) -> Vec<u64> {
    let mut out = Vec::with_capacity(a.len() + 1);
    let mut c: u128 = 0;
    for &x in a {
        let t = x as u128 * s as u128 + c;
        out.push(t as u64);
        c = t >> 64;
    }
    out.push(c as u64);
    out
}
pub fn div_small(a: &[u64], s: u64) -> (Vec<u64>, u64) {
    let mut q = vec![0u64; a.len()];
    let mut rem: u128 = 0;
    for i in (0..a.len()).rev() {
        let cur = (rem << 64) | a[i] as u128;
        q[i] = (cur / s as u128) as u64;
        rem = cur % s as u128;
    }
    (q, rem as u64)
}
pub fn trim(mut v: Vec<u64>) -> Vec<u64> {
    while v.len() > 1 && *v.last().unwrap() == 0 {
        v.pop();
    }
    v
}
pub fn cmp_limbs(a: &[u64], b: &[u64]) -> std::cmp::Ordering {
    assert_eq!(a.len(), b.len());
    for i in (0..a.len()).rev() {
        if a[i] != b[i] {
            return a[i].cmp(&b[i]);
        }
    }
    std::cmp::Ordering::Equal
}
pub fn hex(v: &[u64]) -> String {
    let mut s = String::from("0x");
    let mut started = false;
    for &x in v.iter().rev() {
        if started {
            s.push_str(&format!("{:016x}", x));
        } else if x != 0 {
            s.push_str(&format!("{:x}", x));
            started = true;
        }
    }
    if !started {
        s.push('0');
    }
    s
}

// ------------------------------------------------------------------------------------------
// Modulus shapes (point 1 of the task) and classification.
pub const NSHAPES: u32 = 20;
pub const SHAPE_NAMES: [&str; NSHAPES as usize] = [
    "rand_norm",
    "top_ones",
    "all_ones",
    "min_norm",
    "top1_rand",
    "B^(k-1)+1",
    "2B^(k-1)-1",
    "rand_unnorm",
    "scale3_edge",
    "shift1_low_edge",
    "shift1_band",
    "shift1_top_d1zero",
    "shift1_d1zero_rand",
    "(B^k-1-t)/s",
    "c_est_boundary",
    "small_factors",
    "prime_power",
    "sparse",
    "threshold_exact",
    "top_2^62",
];

const SMALL_PRIMES_PROD: u64 = 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29 * 31 * 37 * 41 * 43 * 47;

fn set_top2(n: &mut [u64], d2: u128) {
    let k = n.len();
    n[k - 1] = (d2 >> 64) as u64;
    n[k - 2] = d2 as u64;
}

pub fn gen_modulus(r: &mut Rng, k: usize, shape: u32) -> Vec<u64> {
    assert!(k >= 2);
    let mut n = rand_limbs(r, k);
    let lower_extreme = |r: &mut Rng, n: &mut [u64]| {
        let k = n.len();
        match r.below(4) {
            0 => n[..k - 2].iter_mut().for_each(|x| *x = 0),
            1 => n[..k - 2].iter_mut().for_each(|x| *x = u64::MAX),
            _ => {}
        }
    };
    match shape {
        0 => n[k - 1] |= 1 << 63,
        1 => n[k - 1] = u64::MAX,
        2 => n.iter_mut().for_each(|x| *x = u64::MAX),
        3 => {
            n.iter_mut().for_each(|x| *x = 0);
            n[k - 1] = 1 << 63;
        }
        4 => n[k - 1] = 1,
        5 => {
            n.iter_mut().for_each(|x| *x = 0);
            n[k - 1] = 1;
        }
        6 => {
            n.iter_mut().for_each(|x| *x = u64::MAX);
            n[k - 1] = 1;
        }
        7 => {
            // random unnormalized top limb in [1, 2^63), log-uniform bit length
            let t = r.loguni() >> 1;
            n[k - 1] = if t == 0 { 1 } else { t };
        }
        8 => {
            // d2 = 0x5555..5554 - j: c_est = 3, scale = 3
            let base: u128 = u128::MAX / 3 - 1;
            set_top2(&mut n, base - r.below(4) as u128);
            lower_extreme(r, &mut n);
        }
        9 => {
            // d2 = 0x5555..5555 + j: lowest shift1 values
            let base: u128 = u128::MAX / 3;
            set_top2(&mut n, base + r.below(4) as u128);
            lower_extreme(r, &mut n);
        }
        10 => n[k - 1] = r.range(0x5555_5555_5555_5556, (1 << 63) - 1),
        11 => {
            n.iter_mut().for_each(|x| *x = u64::MAX);
            n[k - 1] = (1 << 63) - 1;
        }
        12 => {
            n[k - 1] = (1 << 63) - 1;
            n[k - 2] |= 1 << 63;
        }
        13 => {
            // floor((B^k - 1 - t) / s) for odd s: scaled M close to B^k
            let s_choices: [u64; 14] = [3, 5, 7, 9, 15, 17, 255, 257, 65535, 65537, (1 << 63) - 1, (1 << 63) + 1, u64::MAX, 0];
            let mut s = s_choices[r.idx(14)];
            if s == 0 {
                s = r.loguni() | 1;
                if s < 3 {
                    s = 3;
                }
            }
            let mut a = vec![u64::MAX; k];
            a[0] = a[0].wrapping_sub(r.below(1 << 32));
            let (q, _) = div_small(&a, s);
            n = q;
        }
        14 => {
            // d2 near the boundary where c_est changes, c odd or even, any size
            let c: u64 = match r.below(3) {
                0 => r.range(3, 64),
                1 => r.range(3, 1 << 20),
                _ => r.loguni().max(3),
            };
            let d2 = (u128::MAX / c as u128).wrapping_sub(1).wrapping_add(r.below(5) as u128).wrapping_sub(2);
            let d2 = d2.clamp(1u128 << 64, (1u128 << 127) - 1);
            set_top2(&mut n, d2);
            lower_extreme(r, &mut n);
        }
        15 => {
            // N = R * P, P = product of the odd primes up to 47; R odd with top limb >= 2^63
            // (or P = 2^64-1 = 3*5*17*257*641*65537*6700417, or (2^64-1)/65537)
            let mut rr = rand_limbs(r, k - 1);
            rr[k - 2] |= 1 << 63;
            rr[0] |= 1;
            let p = [SMALL_PRIMES_PROD, u64::MAX, u64::MAX / 65537][r.idx(3)];
            n = mul_small(&rr, p);
        }
        16 => {
            // prime power p^j with exactly k limbs
            let p: u64 = [3u64, 5, 7, 11, 13, 17, 257, 65537, 641, 6700417][r.idx(10)];
            let mut v = vec![1u64];
            while trim(v.clone()).len() < k {
                v = trim(mul_small(&v, p));
            }
            // v has k limbs now; multiply a few more times while staying at k limbs
            let extra = r.below(8);
            for _ in 0..extra {
                let w = trim(mul_small(&v, p));
                if w.len() == k {
                    v = w;
                }
            }
            n = v;
        }
        17 => {
            n.iter_mut().for_each(|x| *x = 0);
            n[k - 1] = [1u64, 2, 3, 1 << 62, 1 << 63, u64::MAX, r.loguni()][r.idx(7)];
            for _ in 0..r.below(4) {
                let bit = r.idx(64 * (k - 1));
                n[bit / 64] |= 1u64 << (bit % 64);
            }
        }
        18 => {
            let d2: u128 = if r.chance(0.5) { u128::MAX / 3 - 1 } else { u128::MAX / 3 };
            set_top2(&mut n, d2);
            lower_extreme(r, &mut n);
        }
        19 => {
            n[k - 1] = (1 << 62) | (r.next() >> 2 & r.below(2).wrapping_neg());
        }
        _ => unreachable!(),
    }
    let k2 = n.len();
    assert_eq!(k2, k, "shape {} produced {} limbs", shape, k2);
    n[0] |= 1;
    if n[k - 1] == 0 {
        n[k - 1] = 1;
    }
    n
}

/// Independent restatement of the kernel's regime choice (for statistics only).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum Regime {
    Normal,
    Scaled,
    Shift1,
}
pub fn classify(n: &[u64]) -> (Regime, bool) {
    let k = n.len();
    if n[k - 1] >> 63 == 1 {
        return (Regime::Normal, n[k - 1] == u64::MAX);
    }
    let d2 = ((n[k - 1] as u128) << 64) | n[k - 2] as u128;
    let c = u128::MAX / (d2 + 1);
    if c >= 3 {
        let s = if c & 1 == 1 { c } else { c - 1 } as u64;
        let m = mul_small(n, s);
        (Regime::Scaled, m[k - 1] == u64::MAX)
    } else {
        let top = (n[k - 1] << 1) | (n[k - 2] >> 63);
        (Regime::Shift1, top == u64::MAX)
    }
}

pub const WIN_MAX: u64 = 2_642_245;

pub fn path_name(k: usize, b: u64, e: &[u64]) -> &'static str {
    let mut el = e.len();
    while el > 0 && e[el - 1] == 0 {
        el -= 1;
    }
    if b <= 1 || (el == 1 && e[0] == 1) {
        return "trivial";
    }
    if k <= 16 {
        return "small";
    }
    if b <= WIN_MAX {
        return if k < 60 { "win_redc2" } else { "win_redcn" };
    }
    if k % 2 == 0 && (18..=28).contains(&k) {
        return "kara_redc2";
    }
    if k < 60 { "sqr_redc2" } else { "sqr_redcn" }
}

pub const BASE_NAMES: [&str; 8] = ["1", "2", "3", "2^32", "2^63", "2^64-1", "random64", "other"];

pub fn gen_base(r: &mut Rng) -> (u64, usize) {
    match r.below(22) {
        0 => (1, 0),
        1 | 2 => (2, 1),
        3 | 4 => (3, 2),
        5 => (1 << 32, 3),
        6 => (1 << 63, 4),
        7 | 8 => (u64::MAX, 5),
        9..=12 => (r.next(), 6),
        13 => {
            let v = [0u64, 4, 5, 7, 15, 17, 18, 255, 565, 566, WIN_MAX, WIN_MAX + 1, (1 << 32) - 1, (1 << 32) + 1, (1 << 63) - 1, (1 << 63) + 1, u64::MAX - 1, SMALL_PRIMES_PROD, 641, 6700417];
            (v[r.idx(v.len())], 7)
        }
        14 => (r.range(2, WIN_MAX), 7),
        15 => (r.range(WIN_MAX + 1, u64::MAX), 7),
        16 => (r.range(2, 17), 7),
        17 => (r.range(18, 565), 7),
        18 => (r.range(566, WIN_MAX), 7),
        19 => (1u64 << r.below(64), 7),
        20 => (u64::MAX - r.below(1000), 7),
        _ => (r.next() | (1 << 63), 6),
    }
}

pub const EXP_NAMES: [&str; 11] = [
    "rand_1to4", "small", "limb_edges", "all_ones", "sparse", "alternating", "N-1", "(N-1)/2", "rand_full", "lead_zero", "one",
];

pub fn p_full(k: usize) -> f64 {
    if k <= 32 {
        0.05
    } else if k <= 64 {
        0.02
    } else if k <= 130 {
        0.006
    } else if k <= 600 {
        0.003
    } else {
        0.0
    }
}

pub fn gen_exp(r: &mut Rng, n: &[u64], pfull: f64) -> (Vec<u64>, usize) {
    let k = n.len();
    let mut cls = if r.chance(pfull) { 6 + r.idx(3) } else { [0usize, 0, 0, 0, 1, 2, 3, 4, 5, 9, 10][r.idx(11)] };
    if cls == 10 && !r.chance(0.2) {
        cls = 0;
    }
    let rand_len = |r: &mut Rng| 1 + r.idx(4);
    let e: Vec<u64> = match cls {
        0 => {
            let l = rand_len(r);
            let mut e = rand_limbs(r, l);
            if e[l - 1] == 0 {
                e[l - 1] = r.next() | 1;
            }
            e
        }
        1 => {
            let v = [2u64, 3, 4, 5, 6, 7, 63, 64, 65, 127, 128, 255, 1 << 63, (1 << 63) + 1, u64::MAX, u64::MAX - 1, r.next()];
            vec![v[r.idx(v.len())].max(2)]
        }
        2 => {
            let v: [&[u64]; 8] = [&[0, 1], &[1, 1], &[0, 0, 1], &[u64::MAX, 1], &[1, 0, 1], &[u64::MAX, u64::MAX], &[0, 1 << 63], &[1 << 63, 0, 0, 1]];
            v[r.idx(8)].to_vec()
        }
        3 => vec![u64::MAX; rand_len(r)],
        4 => {
            let l = rand_len(r);
            let mut e = vec![0u64; l];
            e[l - 1] = 1u64 << r.below(64);
            for _ in 0..r.below(5) {
                let bit = r.idx(64 * l);
                e[bit / 64] |= 1u64 << (bit % 64);
            }
            e
        }
        5 => {
            let pat = if r.chance(0.5) { 0xAAAA_AAAA_AAAA_AAAA } else { 0x5555_5555_5555_5555 };
            vec![pat; rand_len(r)]
        }
        6 => {
            let mut e = n.to_vec();
            e[0] &= !1;
            if e.iter().all(|&x| x == 0) {
                e[0] = 2;
            }
            e
        }
        7 => {
            let mut e = n.to_vec();
            e[0] &= !1;
            for i in 0..k {
                e[i] = (e[i] >> 1) | if i + 1 < k { e[i + 1] << 63 } else { 0 };
            }
            if e.iter().all(|&x| x == 0) {
                e[0] = 2;
            }
            e
        }
        8 => {
            let mut e: Vec<u64> = (0..k).map(|_| r.next()).collect();
            e[k - 1] |= 1;
            e
        }
        9 => {
            let l = rand_len(r);
            let mut e: Vec<u64> = (0..l).map(|_| r.next()).collect();
            e[l - 1] |= 1;
            for _ in 0..(1 + r.below(3)) {
                e.push(0);
            }
            e
        }
        10 => {
            if r.chance(0.5) { vec![1] } else { vec![1, 0, 0] }
        }
        _ => unreachable!(),
    };
    (e, cls)
}
