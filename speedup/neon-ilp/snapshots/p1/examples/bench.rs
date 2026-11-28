//! Interleaved thread-CPU benchmark: `mpz_powm` vs reference C-style ladder (`ladder_bench2.c`)
//! vs `neon_kernel::Modulus::pow_limb` across 256..=32768 bits, plus unnormalized moduli and small bases.

use neon_kernel::gmp::*;
use neon_kernel::Modulus;
use std::ffi::c_void;
use std::io::Write;

#[repr(C)]
struct Timespec {
    tv_sec: i64,
    tv_nsec: i64,
}

#[cfg(target_os = "macos")]
const CLOCK_THREAD_CPUTIME_ID: i32 = 16;
#[cfg(target_os = "linux")]
const CLOCK_THREAD_CPUTIME_ID: i32 = 3;

unsafe extern "C" {
    fn clock_gettime(clk_id: i32, tp: *mut Timespec) -> i32;
    fn getloadavg(loadavg: *mut f64, nelem: std::ffi::c_int) -> std::ffi::c_int;
}

#[inline]
fn thread_cpu_ns() -> u64 {
    let mut ts = Timespec {
        tv_sec: 0,
        tv_nsec: 0,
    };
    unsafe {
        clock_gettime(CLOCK_THREAD_CPUTIME_ID, &mut ts);
    }
    (ts.tv_sec as u64) * 1_000_000_000 + (ts.tv_nsec as u64)
}

fn load_avg_str() -> String {
    let mut avg = [0.0f64; 3];
    let n = unsafe { getloadavg(avg.as_mut_ptr(), 3) };
    if n == 3 {
        format!("{:.2} {:.2} {:.2}", avg[0], avg[1], avg[2])
    } else {
        "unavailable".to_string()
    }
}

struct Rng(u64);
impl Rng {
    fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
        z ^ (z >> 31)
    }
}

/// Exact Rust mirror of `../notes/ladder_bench2.c` (using its exact `mul1_mod` 128-bit division,
/// canonicalizing `redc_1` below 64 limbs / `redc_n` at >= 64 limbs, per-bit `e[i/64] >> (i%64)`).
struct RefLadderCtx {
    n: Vec<u64>,
    k: usize,
    ninv: u64,
    ip: Vec<u64>,
    use_n: bool,
    b_r: Vec<u64>,
}

impl RefLadderCtx {
    fn new(n: &[u64], b: u64) -> Self {
        let k = n.len();
        let mut inv = n[0];
        for _ in 0..6 {
            inv = inv.wrapping_mul(2u64.wrapping_sub(n[0].wrapping_mul(inv)));
        }
        let ninv = inv.wrapping_neg();
        let use_n = k >= 64;
        let mut ip = vec![0u64; k];
        if use_n {
            unsafe {
                let itch = __gmpn_binvert_itch(k as mp_size_t) as usize;
                let mut scr = vec![0u64; itch + 2 * k + 16];
                __gmpn_binvert(ip.as_mut_ptr(), n.as_ptr(), k as mp_size_t, scr.as_mut_ptr());
            }
        }
        // Compute b * B^k mod N
        let mut num = vec![0u64; k + 1];
        num[k] = b;
        let mut q = vec![0u64; 2];
        let mut b_r = vec![0u64; k];
        unsafe {
            __gmpn_tdiv_qr(
                q.as_mut_ptr(),
                b_r.as_mut_ptr(),
                0,
                num.as_ptr(),
                (k + 1) as mp_size_t,
                n.as_ptr(),
                k as mp_size_t,
            );
        }
        Self {
            n: n.to_vec(),
            k,
            ninv,
            ip,
            use_n,
            b_r,
        }
    }

    #[inline(never)]
    fn run(&self, b: u64, e: &[u64], ebits: usize, x: &mut [u64], t: &mut [u64]) {
        let k = self.k;
        let ks = k as mp_size_t;
        let np = self.n.as_ptr();
        let xp = x.as_mut_ptr();
        let tp = t.as_mut_ptr();
        let d = self.n[k - 1].wrapping_add(1);

        unsafe {
            __gmpn_copyi(xp, self.b_r.as_ptr(), ks);
            let mut i = (ebits as isize) - 2;
            while i >= 0 {
                __gmpn_sqr(tp, xp, ks);
                if self.use_n {
                    __gmpn_redc_n(xp, tp, np, ks, self.ip.as_ptr());
                } else {
                    let cy = __gmpn_redc_1(xp, tp, np, ks, self.ninv);
                    if cy != 0 || __gmpn_cmp(xp, np, ks) >= 0 {
                        __gmpn_sub_n(xp, xp, np, ks);
                    }
                }
                let ui = i as usize;
                if ((e[ui / 64] >> (ui % 64)) & 1) != 0 {
                    *tp.add(k) = __gmpn_mul_1(tp, xp, ks, b);
                    let q = if d == 0 {
                        *tp.add(k)
                    } else {
                        ((((*tp.add(k) as u128) << 64) | (*tp.add(k - 1) as u128)) / (d as u128))
                            as u64
                    };
                    *tp.add(k) -= __gmpn_submul_1(tp, np, ks, q);
                    while *tp.add(k) != 0 || __gmpn_cmp(tp, np, ks) >= 0 {
                        *tp.add(k) -= __gmpn_sub_n(tp, tp, np, ks);
                    }
                    __gmpn_copyi(xp, tp, ks);
                }
                i -= 1;
            }
            // Convert out of Montgomery form to produce canonical residue (matching pow_limb contract)
            __gmpn_zero(tp.add(k), ks);
            __gmpn_copyi(tp, xp, ks);
            if self.use_n {
                __gmpn_redc_n(xp, tp, np, ks, self.ip.as_ptr());
            } else {
                let cy = __gmpn_redc_1(xp, tp, np, ks, self.ninv);
                if cy != 0 || __gmpn_cmp(xp, np, ks) >= 0 {
                    __gmpn_sub_n(xp, xp, np, ks);
                }
            }
        }
    }
}

fn stats_ms(samples: &mut [u64]) -> (f64, f64) {
    samples.sort_unstable();
    let min = samples[0] as f64 / 1e6;
    let med = samples[samples.len() / 2] as f64 / 1e6;
    (min, med)
}

fn main() {
    println!("Load average at start: {}", load_avg_str());
    println!(
        "{:>6} {:>4} | {:>10} {:>10} | {:>10} {:>10} | {:>10} {:>10} | {:>8} {:>8} {:>8} {:>8}",
        "bits",
        "reps",
        "powm_min",
        "powm_med",
        "ref_min",
        "ref_med",
        "ours_min",
        "ours_med",
        "p/o_min",
        "p/o_med",
        "r/o_min",
        "r/o_med"
    );
    let _ = std::io::stdout().flush();

    let args: Vec<usize> = std::env::args()
        .skip(1)
        .filter_map(|s| s.parse::<usize>().ok())
        .collect();
    let default_sizes = [
        256usize, 384, 512, 768, 1024, 1536, 2048, 3072, 4096, 6144, 8192, 16384, 32768,
    ];
    let sizes: &[usize] = if args.is_empty() {
        &default_sizes
    } else {
        &args
    };
    let mut rng = Rng(20261127);

    for &bits in sizes {
        let k = bits / 64;
        let n_inputs = 3usize;
        let reps_per_in = if bits <= 512 {
            35
        } else if bits <= 1536 {
            15
        } else if bits <= 4096 {
            7
        } else if bits <= 8192 {
            5
        } else {
            3
        };
        let total_reps = n_inputs * reps_per_in;
        let mut t_powm = Vec::with_capacity(total_reps);
        let mut t_ref = Vec::with_capacity(total_reps);
        let mut t_ours = Vec::with_capacity(total_reps);

        for _in_idx in 0..n_inputs {
            let mut n = vec![0u64; k];
            for l in &mut n {
                *l = rng.next_u64();
            }
            n[0] |= 1;
            n[k - 1] |= 1u64 << 63;

            // e = (N - 1) / 2
            let mut e = vec![0u64; k];
            for i in 0..k {
                let hi = if i + 1 < k { n[i + 1] << 63 } else { 0 };
                e[i] = (n[i] >> 1) | hi;
            }
            let b = rng.next_u64() | (1u64 << 63) | 1;
            let ebits = (k - 1) * 64 + (64 - e[k - 1].leading_zeros() as usize);

            let modulus = Modulus::new(&n);
            let ref_ctx = RefLadderCtx::new(&n, b);

            let mut mz: mpz_t = unsafe { std::mem::zeroed() };
            let mut ez: mpz_t = unsafe { std::mem::zeroed() };
            let mut bz: mpz_t = unsafe { std::mem::zeroed() };
            let mut rz: mpz_t = unsafe { std::mem::zeroed() };
            unsafe {
                __gmpz_init(mz.as_mut_ptr());
                __gmpz_init(ez.as_mut_ptr());
                __gmpz_init(bz.as_mut_ptr());
                __gmpz_init(rz.as_mut_ptr());
                __gmpz_import(mz.as_mut_ptr(), k, -1, 8, 0, 0, n.as_ptr() as *const c_void);
                __gmpz_import(ez.as_mut_ptr(), k, -1, 8, 0, 0, e.as_ptr() as *const c_void);
                __gmpz_import(bz.as_mut_ptr(), 1, -1, 8, 0, 0, (&b as *const u64) as *const c_void);
            }

            let mut out_ours = vec![0u64; k];
            let mut out_ref = vec![0u64; k];
            let mut out_powm = vec![0u64; k];
            let mut ref_t = vec![0u64; 2 * k + 2];

            unsafe {
                __gmpz_powm(rz.as_mut_ptr(), bz.as_ptr(), ez.as_ptr(), mz.as_ptr());
                let mut cnt = 0usize;
                __gmpz_export(out_powm.as_mut_ptr() as *mut c_void, &mut cnt, -1, 8, 0, 0, rz.as_ptr());
            }
            ref_ctx.run(b, &e, ebits, &mut out_ref, &mut ref_t);
            modulus.pow_limb(b, &e, &mut out_ours);
            assert_eq!(out_ours, out_powm, "ours != mpz_powm at {} bits", bits);
            assert_eq!(out_ref, out_powm, "ref != mpz_powm at {} bits", bits);

            for rep in 0..reps_per_in {
                match rep % 3 {
                    0 => {
                        let s = thread_cpu_ns();
                        unsafe { __gmpz_powm(rz.as_mut_ptr(), bz.as_ptr(), ez.as_ptr(), mz.as_ptr()); }
                        t_powm.push(thread_cpu_ns().saturating_sub(s));

                        let s = thread_cpu_ns();
                        ref_ctx.run(b, &e, ebits, &mut out_ref, &mut ref_t);
                        t_ref.push(thread_cpu_ns().saturating_sub(s));

                        let s = thread_cpu_ns();
                        modulus.pow_limb(b, &e, &mut out_ours);
                        t_ours.push(thread_cpu_ns().saturating_sub(s));
                    }
                    1 => {
                        let s = thread_cpu_ns();
                        ref_ctx.run(b, &e, ebits, &mut out_ref, &mut ref_t);
                        t_ref.push(thread_cpu_ns().saturating_sub(s));

                        let s = thread_cpu_ns();
                        modulus.pow_limb(b, &e, &mut out_ours);
                        t_ours.push(thread_cpu_ns().saturating_sub(s));

                        let s = thread_cpu_ns();
                        unsafe { __gmpz_powm(rz.as_mut_ptr(), bz.as_ptr(), ez.as_ptr(), mz.as_ptr()); }
                        t_powm.push(thread_cpu_ns().saturating_sub(s));
                    }
                    _ => {
                        let s = thread_cpu_ns();
                        modulus.pow_limb(b, &e, &mut out_ours);
                        t_ours.push(thread_cpu_ns().saturating_sub(s));

                        let s = thread_cpu_ns();
                        unsafe { __gmpz_powm(rz.as_mut_ptr(), bz.as_ptr(), ez.as_ptr(), mz.as_ptr()); }
                        t_powm.push(thread_cpu_ns().saturating_sub(s));

                        let s = thread_cpu_ns();
                        ref_ctx.run(b, &e, ebits, &mut out_ref, &mut ref_t);
                        t_ref.push(thread_cpu_ns().saturating_sub(s));
                    }
                }
                std::hint::black_box(&out_ours);
                std::hint::black_box(&out_ref);
            }

            unsafe {
                __gmpz_clear(mz.as_mut_ptr());
                __gmpz_clear(ez.as_mut_ptr());
                __gmpz_clear(bz.as_mut_ptr());
                __gmpz_clear(rz.as_mut_ptr());
            }
        }

        let (pm, pd) = stats_ms(&mut t_powm);
        let (rm, rd) = stats_ms(&mut t_ref);
        let (om, od) = stats_ms(&mut t_ours);

        println!(
            "{:>6} {:>4} | {:>10.4} {:>10.4} | {:>10.4} {:>10.4} | {:>10.4} {:>10.4} | {:>7.3}x {:>7.3}x {:>7.3}x {:>7.3}x",
            bits,
            total_reps,
            pm,
            pd,
            rm,
            rd,
            om,
            od,
            pm / om,
            pd / od,
            rm / om,
            rd / od
        );
        let _ = std::io::stdout().flush();
    }

    if !args.is_empty() {
        println!("Load average at end: {}", load_avg_str());
        return;
    }

    // Secondary table: Unnormalized moduli (top limb = 1 and shift1 band) and small bases (b = 2, 3)
    println!("\n=== Unnormalized Moduli & Small Bases (interleaved thread CPU ms) ===");
    println!(
        "{:<22} {:>6} | {:>10} {:>10} | {:>10} {:>10} | {:>8} {:>8}",
        "scenario", "bits", "powm_min", "powm_med", "ours_min", "ours_med", "p/o_min", "p/o_med"
    );
    for &bits in &[256usize, 512, 1024, 2048, 4096] {
        let k = bits / 64;
        let reps = if bits <= 512 { 101 } else if bits <= 1024 { 41 } else { 19 };
        let scenarios: [(&str, u64, u64); 4] = [
            ("unnorm_top1_big64", 1, rng.next_u64() | (1u64 << 63) | 1),
            ("unnorm_shift1_big64", 0x6000_0000_0000_0001, rng.next_u64() | (1u64 << 63) | 1),
            ("norm_base2", 1u64 << 63, 2),
            ("norm_base3", 1u64 << 63, 3),
        ];
        for (label, top_limb, b) in scenarios {
            let mut n = vec![0u64; k];
            for l in &mut n {
                *l = rng.next_u64();
            }
            n[0] |= 1;
            n[k - 1] = top_limb;
            let mut e = vec![0u64; k];
            for i in 0..k {
                let hi = if i + 1 < k { n[i + 1] << 63 } else { 0 };
                e[i] = (n[i] >> 1) | hi;
            }
            let modulus = Modulus::new(&n);
            let mut mz: mpz_t = unsafe { std::mem::zeroed() };
            let mut ez: mpz_t = unsafe { std::mem::zeroed() };
            let mut bz: mpz_t = unsafe { std::mem::zeroed() };
            let mut rz: mpz_t = unsafe { std::mem::zeroed() };
            unsafe {
                __gmpz_init(mz.as_mut_ptr());
                __gmpz_init(ez.as_mut_ptr());
                __gmpz_init(bz.as_mut_ptr());
                __gmpz_init(rz.as_mut_ptr());
                __gmpz_import(mz.as_mut_ptr(), k, -1, 8, 0, 0, n.as_ptr() as *const c_void);
                __gmpz_import(ez.as_mut_ptr(), k, -1, 8, 0, 0, e.as_ptr() as *const c_void);
                __gmpz_import(bz.as_mut_ptr(), 1, -1, 8, 0, 0, (&b as *const u64) as *const c_void);
            }
            let mut out_ours = vec![0u64; k];
            let mut out_powm = vec![0u64; k];
            unsafe {
                __gmpz_powm(rz.as_mut_ptr(), bz.as_ptr(), ez.as_ptr(), mz.as_ptr());
                let mut cnt = 0usize;
                __gmpz_export(out_powm.as_mut_ptr() as *mut c_void, &mut cnt, -1, 8, 0, 0, rz.as_ptr());
            }
            modulus.pow_limb(b, &e, &mut out_ours);
            assert_eq!(out_ours, out_powm, "MISMATCH on {} at {} bits", label, bits);

            let mut tp = Vec::with_capacity(reps);
            let mut to = Vec::with_capacity(reps);
            for rep in 0..reps {
                if rep % 2 == 0 {
                    let s = thread_cpu_ns();
                    unsafe { __gmpz_powm(rz.as_mut_ptr(), bz.as_ptr(), ez.as_ptr(), mz.as_ptr()); }
                    tp.push(thread_cpu_ns().saturating_sub(s));
                    let s = thread_cpu_ns();
                    modulus.pow_limb(b, &e, &mut out_ours);
                    to.push(thread_cpu_ns().saturating_sub(s));
                } else {
                    let s = thread_cpu_ns();
                    modulus.pow_limb(b, &e, &mut out_ours);
                    to.push(thread_cpu_ns().saturating_sub(s));
                    let s = thread_cpu_ns();
                    unsafe { __gmpz_powm(rz.as_mut_ptr(), bz.as_ptr(), ez.as_ptr(), mz.as_ptr()); }
                    tp.push(thread_cpu_ns().saturating_sub(s));
                }
            }
            let (pm, pd) = stats_ms(&mut tp);
            let (om, od) = stats_ms(&mut to);
            println!(
                "{:<22} {:>6} | {:>10.4} {:>10.4} | {:>10.4} {:>10.4} | {:>7.3}x {:>7.3}x",
                label, bits, pm, pd, om, od, pm / om, pd / od
            );
            let _ = std::io::stdout().flush();
            unsafe {
                __gmpz_clear(mz.as_mut_ptr());
                __gmpz_clear(ez.as_mut_ptr());
                __gmpz_clear(bz.as_mut_ptr());
                __gmpz_clear(rz.as_mut_ptr());
            }
        }
    }
    println!("Load average at end: {}", load_avg_str());
}
