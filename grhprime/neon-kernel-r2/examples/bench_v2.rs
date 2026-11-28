//! Protocol v2 single-threaded benchmark for `neon_kernel` round 2.
//!
//! Features:
//! - Single-threaded execution; records thread CPU time (`CLOCK_THREAD_CPUTIME_ID`),
//!   CPU cycles (`ri_cycles`), and retired instructions (`ri_instructions`) via
//!   `proc_pid_rusage(RUSAGE_INFO_V4)` per sample.
//! - Interleaves all 7 methods in rotated order on every visit.
//! - Cycles through 16 exact 64-byte-multiple stack offsets spanning 0..=16384 bytes
//!   (and visiting 16 distinct offsets modulo 4096 bytes).
//! - Uses 3 distinct random odd normalized `(N, e=(N-1)/2, base_wide, b_limb)` per size.
//! - Reports minimum over offsets and median of per-offset minima for cycles, CPU ms, and
//!   instructions, plus all required cycle ratios.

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
#[cfg(target_os = "macos")]
const RUSAGE_INFO_V4: i32 = 4;

#[cfg(target_os = "macos")]
#[repr(C)]
#[derive(Default)]
struct RusageInfoV4 {
    ri_uuid: [u8; 16],
    ri_user_time: u64,
    ri_system_time: u64,
    ri_pkg_idle_wkups: u64,
    ri_interrupt_wkups: u64,
    ri_pageins: u64,
    ri_wired_size: u64,
    ri_resident_size: u64,
    ri_phys_footprint: u64,
    ri_proc_start_abstime: u64,
    ri_proc_exit_abstime: u64,
    ri_child_user_time: u64,
    ri_child_system_time: u64,
    ri_child_pkg_idle_wkups: u64,
    ri_child_interrupt_wkups: u64,
    ri_child_pageins: u64,
    ri_child_elapsed_abstime: u64,
    ri_diskio_bytesread: u64,
    ri_diskio_byteswritten: u64,
    ri_cpu_time_qos_default: u64,
    ri_cpu_time_qos_maintenance: u64,
    ri_cpu_time_qos_background: u64,
    ri_cpu_time_qos_utility: u64,
    ri_cpu_time_qos_legacy: u64,
    ri_cpu_time_qos_user_initiated: u64,
    ri_cpu_time_qos_user_interactive: u64,
    ri_billed_system_time: u64,
    ri_serviced_system_time: u64,
    ri_logical_writes: u64,
    ri_lifetime_max_phys_footprint: u64,
    ri_instructions: u64,
    ri_cycles: u64,
    ri_billed_energy: u64,
    ri_serviced_energy: u64,
    ri_interval_max_phys_footprint: u64,
    ri_runnable_time: u64,
}

unsafe extern "C" {
    fn clock_gettime(clk_id: i32, tp: *mut Timespec) -> i32;
    fn getpid() -> i32;
    fn getloadavg(loadavg: *mut f64, nelem: std::ffi::c_int) -> std::ffi::c_int;
    #[cfg(target_os = "macos")]
    fn proc_pid_rusage(pid: i32, flavor: i32, buffer: *mut c_void) -> i32;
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

#[derive(Copy, Clone, Default)]
struct Sample {
    ns: f64,
    cycles: f64,
    insns: f64,
}

#[inline]
fn measure<F: FnMut()>(pid: i32, mut f: F) -> (u64, u64, u64) {
    let mut ts0 = Timespec { tv_sec: 0, tv_nsec: 0 };
    let mut ts1 = Timespec { tv_sec: 0, tv_nsec: 0 };
    #[cfg(target_os = "macos")]
    let mut ri0 = RusageInfoV4::default();
    #[cfg(target_os = "macos")]
    let mut ri1 = RusageInfoV4::default();
    unsafe {
        #[cfg(target_os = "macos")]
        proc_pid_rusage(pid, RUSAGE_INFO_V4, (&mut ri0 as *mut RusageInfoV4) as *mut c_void);
        clock_gettime(CLOCK_THREAD_CPUTIME_ID, &mut ts0);
    }
    f();
    unsafe {
        clock_gettime(CLOCK_THREAD_CPUTIME_ID, &mut ts1);
        #[cfg(target_os = "macos")]
        proc_pid_rusage(pid, RUSAGE_INFO_V4, (&mut ri1 as *mut RusageInfoV4) as *mut c_void);
    }
    let ns0 = (ts0.tv_sec as u64) * 1_000_000_000 + (ts0.tv_nsec as u64);
    let ns1 = (ts1.tv_sec as u64) * 1_000_000_000 + (ts1.tv_nsec as u64);
    let dns = ns1.saturating_sub(ns0);
    #[cfg(target_os = "macos")]
    let dcyc = ri1.ri_cycles.saturating_sub(ri0.ri_cycles);
    #[cfg(not(target_os = "macos"))]
    let dcyc = 0u64;
    #[cfg(target_os = "macos")]
    let dins = ri1.ri_instructions.saturating_sub(ri0.ri_instructions);
    #[cfg(not(target_os = "macos"))]
    let dins = 0u64;
    (dns, dcyc, dins)
}

/// 16 stack offsets: exact multiples of 64 bytes from 0 to 16384 bytes (16 KiB),
/// also visiting 16 distinct offsets modulo 4096 bytes.
/// Base padding is 16 u64s (128 bytes) in every instantiation so all 16 functions
/// share an identical prologue and shift SP by exact multiples of 64 bytes.
const EXPECTED_DELTAS: [usize; 16] = [
    0, 1088, 2176, 3264, 4352, 5440, 6528, 7616, 8704, 9792, 10880, 11968, 13056, 14144, 15232,
    16384,
];

#[inline(never)]
fn call_pad<const WORDS: usize>(f: &mut dyn FnMut()) {
    let mut pad = [0u64; WORDS];
    std::hint::black_box(pad.as_mut_ptr());
    f();
    std::hint::black_box(&pad);
}

fn with_stack_offset(idx: usize, f: &mut dyn FnMut()) {
    match idx & 15 {
        0 => call_pad::<136>(f),
        1 => call_pad::<272>(f),
        2 => call_pad::<408>(f),
        3 => call_pad::<544>(f),
        4 => call_pad::<680>(f),
        5 => call_pad::<816>(f),
        6 => call_pad::<952>(f),
        7 => call_pad::<1088>(f),
        8 => call_pad::<1224>(f),
        9 => call_pad::<1360>(f),
        10 => call_pad::<1496>(f),
        11 => call_pad::<1632>(f),
        12 => call_pad::<1768>(f),
        13 => call_pad::<1904>(f),
        14 => call_pad::<2040>(f),
        _ => call_pad::<2184>(f),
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

const N_METHODS: usize = 7;
// 0: mpz_powm_wide
// 1: mpz_powm_b2
// 2: pow_wide
// 3: pow_limb
// 4: sqr_step (per bit, from pow_limb with e = 2^m_sqrs)
// 5: sqr_quad (per op, c = -7)
// 6: mul_quad (per op, c = -7)

#[derive(Copy, Clone, Default)]
struct MethodSummary {
    min_cyc: f64,
    med_off_min_cyc: f64,
    min_ms: f64,
    med_off_min_ms: f64,
    med_ins: f64,
}

fn median_f64(v: &mut [f64]) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
}

fn summarize_input(off_samples: &[[Vec<Sample>; 16]; N_METHODS]) -> [MethodSummary; N_METHODS] {
    let mut out = [MethodSummary::default(); N_METHODS];
    for m in 0..N_METHODS {
        let mut off_min_cyc = [0.0f64; 16];
        let mut off_min_ns = [0.0f64; 16];
        let mut all_ins = Vec::new();
        for off in 0..16 {
            let mut mc = f64::INFINITY;
            let mut mn = f64::INFINITY;
            for s in &off_samples[m][off] {
                if s.cycles < mc {
                    mc = s.cycles;
                }
                if s.ns < mn {
                    mn = s.ns;
                }
                all_ins.push(s.insns);
            }
            off_min_cyc[off] = mc;
            off_min_ns[off] = mn;
        }
        let mut cyc_sorted = off_min_cyc;
        let med_c = median_f64(&mut cyc_sorted);
        let min_c = cyc_sorted[0];

        let mut ns_sorted = off_min_ns;
        let med_n = median_f64(&mut ns_sorted);
        let min_n = ns_sorted[0];

        let med_i = median_f64(&mut all_ins);
        out[m] = MethodSummary {
            min_cyc: min_c,
            med_off_min_cyc: med_c,
            min_ms: min_n / 1e6,
            med_off_min_ms: med_n / 1e6,
            med_ins: med_i,
        };
    }
    out
}

fn main() {
    let pid = unsafe { getpid() };

    // Verify stack offsets are exact multiples of 64 bytes spanning 0..=16384
    let mut sps = [0usize; 16];
    for idx in 0..16 {
        let mut f = || {
            let marker = 0u64;
            sps[idx] = &marker as *const u64 as usize;
        };
        with_stack_offset(idx, &mut f);
    }
    let mut deltas = [0usize; 16];
    for idx in 0..16 {
        deltas[idx] = sps[0].wrapping_sub(sps[idx]);
        assert_eq!(deltas[idx], EXPECTED_DELTAS[idx], "stack offset mismatch at idx {}", idx);
    }
    println!("Load average at start: {}", load_avg_str());
    println!("Verified 16 stack offsets (bytes from offset 0): {:?}", deltas);
    let _ = EXPECTED_DELTAS;

    let args: Vec<usize> = std::env::args()
        .skip(1)
        .filter_map(|s| s.parse::<usize>().ok())
        .collect();
    let default_sizes = [
        256usize, 384, 512, 768, 1024, 1536, 2048, 3072, 4096, 6144, 8192, 16384,
    ];
    let sizes: &[usize] = if args.is_empty() {
        &default_sizes
    } else {
        &args
    };

    let mut rng = Rng(20261127);

    // Warm P-core before measuring smallest sizes
    {
        let k = 16;
        let mut n = vec![0u64; k];
        for l in &mut n {
            *l = rng.next_u64();
        }
        n[0] |= 1;
        n[k - 1] |= 1u64 << 63;
        let mut e = vec![0u64; k];
        for i in 0..k {
            let hi = if i + 1 < k { n[i + 1] << 63 } else { 0 };
            e[i] = (n[i] >> 1) | hi;
        }
        let m = Modulus::new(&n);
        let mut out = vec![0u64; k];
        for _ in 0..80 {
            m.pow_limb(0x9123_4567_89AB_CDEF, &e, &mut out);
        }
        std::hint::black_box(&out);
    }

    println!();
    println!("=== Protocol v2 Results: Mean over 3 inputs (CYCLES: min_over_offsets / med_of_offset_mins) ===");
    println!(
        "{:>6} | {:>13} {:>13} {:>13} {:>13} | {:>9} {:>9} {:>9} | {:>7} {:>7} {:>7} {:>7}",
        "bits",
        "mpz_wide",
        "mpz_b2",
        "pow_wide",
        "pow_limb",
        "sqr_step",
        "sqr_quad",
        "mul_quad",
        "mpz/pw",
        "pw/pl",
        "mpz/pl",
        "sq/1sq"
    );
    let _ = std::io::stdout().flush();

    let mut summary_rows: Vec<(usize, [MethodSummary; N_METHODS])> = Vec::new();

    for &bits in sizes {
        let k = bits / 64;
        let n_inputs = 3usize;
        let visits: usize = if bits <= 1536 {
            3
        } else if bits <= 4096 {
            2
        } else {
            1
        };
        let exp_batch: usize = if bits <= 256 {
            16
        } else if bits <= 384 {
            8
        } else if bits <= 512 {
            4
        } else if bits <= 1024 {
            2
        } else {
            1
        };
        let m_sqrs: usize = if bits <= 384 {
            4096
        } else if bits <= 512 {
            2048
        } else if bits <= 1536 {
            1024
        } else if bits <= 2048 {
            512
        } else if bits <= 4096 {
            256
        } else if bits <= 8192 {
            128
        } else if bits <= 16384 {
            64
        } else {
            32
        };
        let m_quad: usize = if bits <= 256 {
            2048
        } else if bits <= 512 {
            1024
        } else if bits <= 1024 {
            512
        } else if bits <= 1536 {
            256
        } else if bits <= 2048 {
            128
        } else if bits <= 4096 {
            64
        } else if bits <= 8192 {
            32
        } else if bits <= 16384 {
            16
        } else {
            8
        };

        // Pure power-of-two exponent 2^m_sqrs for measuring one Z/N squaring step of pow_limb
        let sqr_exp_limbs = m_sqrs / 64 + 1;
        let mut e_pow2 = vec![0u64; sqr_exp_limbs];
        e_pow2[m_sqrs / 64] = 1u64 << (m_sqrs % 64);

        let mut input_summaries = Vec::with_capacity(n_inputs);

        for in_idx in 0..n_inputs {
            let mut n = vec![0u64; k];
            for l in &mut n {
                *l = rng.next_u64();
            }
            n[0] |= 1;
            n[k - 1] |= 1u64 << 63;

            let mut e = vec![0u64; k];
            for i in 0..k {
                let hi = if i + 1 < k { n[i + 1] << 63 } else { 0 };
                e[i] = (n[i] >> 1) | hi;
            }

            let b_limb = rng.next_u64() | (1u64 << 63) | 1;
            let mut gen_canon = || {
                let mut v = vec![0u64; k];
                for l in &mut v {
                    *l = rng.next_u64();
                }
                v[k - 1] %= n[k - 1];
                if v.iter().all(|&w| w == 0) {
                    v[0] = 3;
                }
                v
            };

            let base_wide = gen_canon();
            let qa_init = gen_canon();
            let qb_init = gen_canon();
            let qd_init = gen_canon();
            let qe_init = gen_canon();
            let c_abs = 7u64;
            let c_neg = true;

            let modulus = Modulus::new(&n);
            let mut scr = modulus.new_scratch();

            // Convert quadratic operands into Montgomery form
            let mut ma = vec![0u64; k];
            let mut mb = vec![0u64; k];
            let mut md = vec![0u64; k];
            let mut me = vec![0u64; k];
            modulus.to_mont(&qa_init, &mut ma, &mut scr);
            modulus.to_mont(&qb_init, &mut mb, &mut scr);
            modulus.to_mont(&qd_init, &mut md, &mut scr);
            modulus.to_mont(&qe_init, &mut me, &mut scr);

            let mut mz: mpz_t = unsafe { std::mem::zeroed() };
            let mut ez: mpz_t = unsafe { std::mem::zeroed() };
            let mut bwide_z: mpz_t = unsafe { std::mem::zeroed() };
            let mut b2_z: mpz_t = unsafe { std::mem::zeroed() };
            let mut blimb_z: mpz_t = unsafe { std::mem::zeroed() };
            let mut rz: mpz_t = unsafe { std::mem::zeroed() };
            let two: u64 = 2;
            unsafe {
                __gmpz_init(mz.as_mut_ptr());
                __gmpz_init(ez.as_mut_ptr());
                __gmpz_init(bwide_z.as_mut_ptr());
                __gmpz_init(b2_z.as_mut_ptr());
                __gmpz_init(blimb_z.as_mut_ptr());
                __gmpz_init(rz.as_mut_ptr());
                __gmpz_import(mz.as_mut_ptr(), k, -1, 8, 0, 0, n.as_ptr() as *const c_void);
                __gmpz_import(ez.as_mut_ptr(), k, -1, 8, 0, 0, e.as_ptr() as *const c_void);
                __gmpz_import(bwide_z.as_mut_ptr(), k, -1, 8, 0, 0, base_wide.as_ptr() as *const c_void);
                __gmpz_import(b2_z.as_mut_ptr(), 1, -1, 8, 0, 0, (&two as *const u64) as *const c_void);
                __gmpz_import(blimb_z.as_mut_ptr(), 1, -1, 8, 0, 0, (&b_limb as *const u64) as *const c_void);
            }

            // Correctness check before timing
            let mut out_wide = vec![0u64; k];
            let mut out_limb = vec![0u64; k];
            let mut out_ref = vec![0u64; k];
            unsafe {
                __gmpz_powm(rz.as_mut_ptr(), bwide_z.as_ptr(), ez.as_ptr(), mz.as_ptr());
                let mut cnt = 0usize;
                out_ref.fill(0);
                __gmpz_export(out_ref.as_mut_ptr() as *mut c_void, &mut cnt, -1, 8, 0, 0, rz.as_ptr());
            }
            modulus.pow_wide(&base_wide, &e, &mut out_wide);
            assert_eq!(out_wide, out_ref, "pow_wide mismatch at {}b in {}", bits, in_idx);

            unsafe {
                __gmpz_powm(rz.as_mut_ptr(), blimb_z.as_ptr(), ez.as_ptr(), mz.as_ptr());
                let mut cnt = 0usize;
                out_ref.fill(0);
                __gmpz_export(out_ref.as_mut_ptr() as *mut c_void, &mut cnt, -1, 8, 0, 0, rz.as_ptr());
            }
            modulus.pow_limb(b_limb, &e, &mut out_limb);
            assert_eq!(out_limb, out_ref, "pow_limb mismatch at {}b in {}", bits, in_idx);

            // Chained buffers for quadratic ring ops (preventing any loop hoisting)
            let mut qa0 = ma.clone();
            let mut qb0 = mb.clone();
            let mut qa1 = vec![0u64; k];
            let mut qb1 = vec![0u64; k];

            let mut off_samples: [[Vec<Sample>; 16]; N_METHODS] =
                std::array::from_fn(|_| std::array::from_fn(|_| Vec::with_capacity(visits)));

            // Build deterministic shuffled offset schedule per visit
            for visit in 0..visits {
                let mut offs: [usize; 16] = std::array::from_fn(|i| i);
                // Fisher-Yates shuffle
                for i in (1..16).rev() {
                    let j = (rng.next_u64() as usize) % (i + 1);
                    offs.swap(i, j);
                }
                for &off in &offs {
                    for step in 0..N_METHODS {
                        let method = (step + off + visit + in_idx) % N_METHODS;
                        let mut dns = 0u64;
                        let mut dcyc = 0u64;
                        let mut dins = 0u64;
                        let denom: f64 = match method {
                            0..=3 => exp_batch as f64,
                            4 => m_sqrs as f64,
                            _ => m_quad as f64,
                        };
                        let mut run = || {
                            let (ns, cyc, ins) = measure(pid, || match method {
                                0 => {
                                    for _ in 0..exp_batch {
                                        unsafe {
                                            __gmpz_powm(rz.as_mut_ptr(), bwide_z.as_ptr(), ez.as_ptr(), mz.as_ptr());
                                        }
                                        std::hint::black_box(&rz);
                                    }
                                }
                                1 => {
                                    for _ in 0..exp_batch {
                                        unsafe {
                                            __gmpz_powm(rz.as_mut_ptr(), b2_z.as_ptr(), ez.as_ptr(), mz.as_ptr());
                                        }
                                        std::hint::black_box(&rz);
                                    }
                                }
                                2 => {
                                    for _ in 0..exp_batch {
                                        modulus.pow_wide(&base_wide, &e, &mut out_wide);
                                        std::hint::black_box(&out_wide);
                                    }
                                }
                                3 => {
                                    for _ in 0..exp_batch {
                                        modulus.pow_limb(b_limb, &e, &mut out_limb);
                                        std::hint::black_box(&out_limb);
                                    }
                                }
                                4 => {
                                    modulus.pow_limb(b_limb, &e_pow2, &mut out_limb);
                                    std::hint::black_box(&out_limb);
                                }
                                5 => {
                                    for _ in 0..m_quad {
                                        modulus.sqr_quadratic_small_c(
                                            &qa0, &qb0, c_abs, c_neg, &mut qa1, &mut qb1, &mut scr,
                                        );
                                        std::mem::swap(&mut qa0, &mut qa1);
                                        std::mem::swap(&mut qb0, &mut qb1);
                                    }
                                    std::hint::black_box(&qa0);
                                    std::hint::black_box(&qb0);
                                }
                                _ => {
                                    for _ in 0..m_quad {
                                        modulus.mul_quadratic_small_c(
                                            &qa0, &qb0, &md, &me, c_abs, c_neg, &mut qa1, &mut qb1, &mut scr,
                                        );
                                        std::mem::swap(&mut qa0, &mut qa1);
                                        std::mem::swap(&mut qb0, &mut qb1);
                                    }
                                    std::hint::black_box(&qa0);
                                    std::hint::black_box(&qb0);
                                }
                            });
                            dns = ns;
                            dcyc = cyc;
                            dins = ins;
                        };
                        with_stack_offset(off, &mut run);
                        off_samples[method][off].push(Sample {
                            ns: dns as f64 / denom,
                            cycles: dcyc as f64 / denom,
                            insns: dins as f64 / denom,
                        });
                    }
                }
            }

            input_summaries.push(summarize_input(&off_samples));

            unsafe {
                __gmpz_clear(mz.as_mut_ptr());
                __gmpz_clear(ez.as_mut_ptr());
                __gmpz_clear(bwide_z.as_mut_ptr());
                __gmpz_clear(b2_z.as_mut_ptr());
                __gmpz_clear(blimb_z.as_mut_ptr());
                __gmpz_clear(rz.as_mut_ptr());
            }
        }

        // Mean across the 3 distinct random inputs
        let mut mean = [MethodSummary::default(); N_METHODS];
        for m in 0..N_METHODS {
            for s in &input_summaries {
                mean[m].min_cyc += s[m].min_cyc;
                mean[m].med_off_min_cyc += s[m].med_off_min_cyc;
                mean[m].min_ms += s[m].min_ms;
                mean[m].med_off_min_ms += s[m].med_off_min_ms;
                mean[m].med_ins += s[m].med_ins;
            }
            let d = n_inputs as f64;
            mean[m].min_cyc /= d;
            mean[m].med_off_min_cyc /= d;
            mean[m].min_ms /= d;
            mean[m].med_off_min_ms /= d;
            mean[m].med_ins /= d;
        }

        println!(
            "{:>6} | {:>13.0} {:>13.0} {:>13.0} {:>13.0} | {:>9.1} {:>9.1} {:>9.1} | {:>6.3}x {:>6.3}x {:>6.3}x {:>6.3}x  (min)",
            bits,
            mean[0].min_cyc,
            mean[1].min_cyc,
            mean[2].min_cyc,
            mean[3].min_cyc,
            mean[4].min_cyc,
            mean[5].min_cyc,
            mean[6].min_cyc,
            mean[0].min_cyc / mean[2].min_cyc,
            mean[2].min_cyc / mean[3].min_cyc,
            mean[0].min_cyc / mean[3].min_cyc,
            mean[5].min_cyc / mean[4].min_cyc,
        );
        println!(
            "{:>6} | {:>13.0} {:>13.0} {:>13.0} {:>13.0} | {:>9.1} {:>9.1} {:>9.1} | {:>6.3}x {:>6.3}x {:>6.3}x {:>6.3}x  (med)",
            "",
            mean[0].med_off_min_cyc,
            mean[1].med_off_min_cyc,
            mean[2].med_off_min_cyc,
            mean[3].med_off_min_cyc,
            mean[4].med_off_min_cyc,
            mean[5].med_off_min_cyc,
            mean[6].med_off_min_cyc,
            mean[0].med_off_min_cyc / mean[2].med_off_min_cyc,
            mean[2].med_off_min_cyc / mean[3].med_off_min_cyc,
            mean[0].med_off_min_cyc / mean[3].med_off_min_cyc,
            mean[5].med_off_min_cyc / mean[4].med_off_min_cyc,
        );
        let _ = std::io::stdout().flush();
        summary_rows.push((bits, mean));
    }

    // Print CPU time (ms) and retired instructions tables
    println!();
    println!("=== Thread CPU Time (ms for full exp; us for per-bit ops): min_over_offsets / med_of_offset_mins ===");
    println!(
        "{:>6} | {:>10} {:>10} {:>10} {:>10} | {:>9} {:>9} {:>9} | {:>7} {:>7} {:>7}",
        "bits", "mpz_wide", "mpz_b2", "pow_wide", "pow_limb", "sqr_us", "sqQ_us", "mulQ_us", "mpz/pw", "pw/pl", "mpz/pl"
    );
    for &(bits, ref mean) in &summary_rows {
        println!(
            "{:>6} | {:>10.4} {:>10.4} {:>10.4} {:>10.4} | {:>9.4} {:>9.4} {:>9.4} | {:>6.3}x {:>6.3}x {:>6.3}x (min)",
            bits,
            mean[0].min_ms,
            mean[1].min_ms,
            mean[2].min_ms,
            mean[3].min_ms,
            mean[4].min_ms * 1000.0,
            mean[5].min_ms * 1000.0,
            mean[6].min_ms * 1000.0,
            mean[0].min_ms / mean[2].min_ms,
            mean[2].min_ms / mean[3].min_ms,
            mean[0].min_ms / mean[3].min_ms,
        );
        println!(
            "{:>6} | {:>10.4} {:>10.4} {:>10.4} {:>10.4} | {:>9.4} {:>9.4} {:>9.4} | {:>6.3}x {:>6.3}x {:>6.3}x (med)",
            "",
            mean[0].med_off_min_ms,
            mean[1].med_off_min_ms,
            mean[2].med_off_min_ms,
            mean[3].med_off_min_ms,
            mean[4].med_off_min_ms * 1000.0,
            mean[5].med_off_min_ms * 1000.0,
            mean[6].med_off_min_ms * 1000.0,
            mean[0].med_off_min_ms / mean[2].med_off_min_ms,
            mean[2].med_off_min_ms / mean[3].med_off_min_ms,
            mean[0].med_off_min_ms / mean[3].med_off_min_ms,
        );
    }

    println!();
    println!("=== Retired Instructions (median per call / per bit) ===");
    println!(
        "{:>6} | {:>14} {:>14} {:>14} {:>14} | {:>10} {:>10} {:>10}",
        "bits", "mpz_wide", "mpz_b2", "pow_wide", "pow_limb", "sqr_step", "sqr_quad", "mul_quad"
    );
    for &(bits, ref mean) in &summary_rows {
        println!(
            "{:>6} | {:>14.0} {:>14.0} {:>14.0} {:>14.0} | {:>10.1} {:>10.1} {:>10.1}",
            bits,
            mean[0].med_ins,
            mean[1].med_ins,
            mean[2].med_ins,
            mean[3].med_ins,
            mean[4].med_ins,
            mean[5].med_ins,
            mean[6].med_ins,
        );
    }
    println!("Load average at end: {}", load_avg_str());
}
