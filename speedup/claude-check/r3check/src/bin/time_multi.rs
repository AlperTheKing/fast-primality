//! Lead's independent timing of the multi-stream powers against GMP's mpz_powm (wall-clock minima of a few runs).
//! Usage: time_multi [bits ...]      (kernel = the crate behind the "kernel" link)
use neon_kernel::Modulus;
use std::os::raw::{c_int, c_void};
use std::time::Instant;

#[repr(C)]
struct Mpz {
    alloc: c_int,
    size: c_int,
    d: *mut u64,
}
unsafe extern "C" {
    fn __gmpz_init(x: *mut Mpz);
    fn __gmpz_clear(x: *mut Mpz);
    fn __gmpz_import(r: *mut Mpz, count: usize, order: c_int, size: usize, endian: c_int, nails: usize, op: *const c_void);
    fn __gmpz_powm(r: *mut Mpz, b: *const Mpz, e: *const Mpz, m: *const Mpz);
}

fn rng(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

fn mpz(v: &[u64]) -> Mpz {
    let mut x = Mpz { alloc: 0, size: 0, d: std::ptr::null_mut() };
    unsafe {
        __gmpz_init(&mut x);
        __gmpz_import(&mut x, v.len(), -1, 8, 0, 0, v.as_ptr() as *const c_void);
    }
    x
}

fn min_ns(reps: usize, mut f: impl FnMut()) -> f64 {
    let mut best = f64::INFINITY;
    for _ in 0..reps {
        let t = Instant::now();
        f();
        best = best.min(t.elapsed().as_nanos() as f64);
    }
    best
}

fn run<const S: usize>(m: &Modulus, e: &[u64], reps: usize, st: &mut u64) -> f64 {
    let k = m.limbs();
    let bases: [u64; S] = std::array::from_fn(|_| rng(st) | 1);
    let mut outs = vec![vec![0u64; k]; S];
    min_ns(reps, || {
        let mut r: [&mut [u64]; S] = outs.iter_mut().map(|v| v.as_mut_slice()).collect::<Vec<_>>().try_into().ok().unwrap();
        m.pow_limb_multi::<S>(&bases, e, &mut r);
    }) / S as f64
}

fn main() {
    let mut bits: Vec<usize> = std::env::args().skip(1).map(|a| a.parse().unwrap()).collect();
    if bits.is_empty() {
        bits = vec![1024, 2048, 4096, 8192, 16384];
    }
    println!("ns per exponentiation (minimum), e = (N-1)/2; ratio = mpz_powm / ours");
    println!("{:>6} {:>12} {:>12} {:>12} {:>12} {:>12} | {:>6} {:>6} {:>6} {:>6}", "bits", "mpz_powm", "S=1", "S=3", "S=7", "S=8", "x1", "x3", "x7", "x8");
    let mut st = 20261127u64;
    for b in bits {
        let k = b / 64;
        let mut n: Vec<u64> = (0..k).map(|_| rng(&mut st)).collect();
        n[0] |= 1;
        n[k - 1] |= 1 << 63;
        let mut e = n.clone();
        e[0] &= !1;
        for i in 0..k {
            e[i] = (e[i] >> 1) | if i + 1 < k { e[i + 1] << 63 } else { 0 };
        }
        let m = Modulus::new(&n);
        let reps = if b <= 2048 { 9 } else if b <= 8192 { 5 } else { 3 };
        let base: Vec<u64> = (0..k).map(|i| if i + 1 == k { rng(&mut st) >> 1 } else { rng(&mut st) }).collect();
        let (zn, ze, zb) = (mpz(&n), mpz(&e), mpz(&base));
        let mut zr = mpz(&[0]);
        let g = min_ns(reps, || unsafe { __gmpz_powm(&mut zr, &zb, &ze, &zn) });
        let (t1, t3, t7, t8) = (run::<1>(&m, &e, reps, &mut st), run::<3>(&m, &e, reps, &mut st), run::<7>(&m, &e, reps, &mut st), run::<8>(&m, &e, reps, &mut st));
        println!("{:>6} {:>12.0} {:>12.0} {:>12.0} {:>12.0} {:>12.0} | {:>6.2} {:>6.2} {:>6.2} {:>6.2}", b, g, t1, t3, t7, t8, g / t1, g / t3, g / t7, g / t8);
        unsafe {
            let (mut a, mut b2, mut c, mut d) = (zn, ze, zb, zr);
            __gmpz_clear(&mut a);
            __gmpz_clear(&mut b2);
            __gmpz_clear(&mut c);
            __gmpz_clear(&mut d);
        }
    }
}
