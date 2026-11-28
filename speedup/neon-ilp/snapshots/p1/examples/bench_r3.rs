//! End-to-end Protocol v2 benchmark for `neon-kernel-r3` (P1 + P2 + r2 baseline + GMP `mpz_powm`).
//!
//! - Single-threaded, records `ri_cycles`, `ri_instructions`, and `CLOCK_THREAD_CPUTIME_ID`.
//! - Cycles through 16 verified 64-byte-multiple stack offsets (0..=16384 bytes) for Protocol v2.
//! - Supports `--quick` (fast tuning mode: 1 modulus, 4 stack offsets) and full mode (3 moduli, 16 offsets).
//! - Supports `--sizes 512,768,...` and `--mode pow|mont|alias`.

use neon_kernel::gmp::*;
use neon_kernel::Modulus;
use std::ffi::c_void;

#[repr(C)]
struct Timespec {
    tv_sec: i64,
    tv_nsec: i64,
}

#[cfg(target_os = "macos")]
const CLOCK_THREAD_CPUTIME_ID: i32 = 16;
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
        "n/a".to_string()
    }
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
    (
        ns1.saturating_sub(ns0),
        ri1.ri_cycles.saturating_sub(ri0.ri_cycles),
        ri1.ri_instructions.saturating_sub(ri0.ri_instructions),
    )
}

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
        _ => call_pad::<2176>(f),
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
}
impl Drop for Mpz {
    fn drop(&mut self) {
        unsafe {
            __gmpz_clear(self.mut_ptr());
        }
    }
}

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(|a, b| a.partial_cmp(b).unwrap());
    let n = v.len();
    if n % 2 == 1 {
        v[n / 2]
    } else {
        0.5 * (v[n / 2 - 1] + v[n / 2])
    }
}

fn make_case(k: usize, rng: &mut Rng) -> (Vec<u64>, Vec<u64>, Vec<Vec<u64>>) {
    let mut n = vec![0u64; k];
    for x in n.iter_mut() {
        *x = rng.next_u64();
    }
    n[0] |= 1;
    n[k - 1] |= 1u64 << 63;

    let mut e = vec![0u64; k];
    for i in 0..k {
        let hi = if i + 1 < k { n[i + 1] << 63 } else { 0 };
        e[i] = (n[i] >> 1) | hi;
    }

    let mut wide_bases = Vec::with_capacity(8);
    for _ in 0..8 {
        let mut b = vec![0u64; k];
        for x in b.iter_mut() {
            *x = rng.next_u64();
        }
        b[k - 1] &= !(1u64 << 63);
        wide_bases.push(b);
    }
    (n, e, wide_bases)
}

fn run_pow_bench(sizes: &[usize], quick: bool) {
    let pid = unsafe { getpid() };
    let n_moduli = if quick { 1 } else { 3 };
    let offsets: Vec<usize> = if quick {
        vec![0, 4, 8, 12]
    } else {
        (0..16).collect()
    };
    let bases8: [u64; 8] = [2, 3, 5, 7, 11, 13, 17, 19];

    println!("=== neon-kernel-r3 P1+P2 End-to-End Exponentiation Benchmark ===");
    println!("SME2 available: {}", neon_kernel::sme::sme2_available());
    println!("Load avg start: {}", load_avg_str());
    println!(
        "{:>5} {:>4} | {:>10} {:>10} | {:>10} {:>10} {:>10} {:>10} {:>10} {:>10} | {:>6} {:>6} {:>6} | {:>7}",
        "bits",
        "k",
        "mpz_powm",
        "r2_powL",
        "pL_S1/s",
        "pL_S2/s",
        "pL_S3/s",
        "pL_S4/s",
        "pL_S7/s",
        "pL_S8/s",
        "S1x",
        "S3x",
        "S8x",
        "S8_ms/s"
    );
    println!("{}", "-".repeat(132));

    let mut wide_rows = Vec::new();

    for &bits in sizes {
        let k = bits / 64;
        let reps: usize = match bits {
            512 => 32,
            768 => 16,
            1024 => 12,
            1536 => 6,
            2048 => 4,
            3072 => 2,
            4096 => 1,
            _ => 1,
        };
        let mut rng = Rng(0x2026_1127 ^ (bits as u64).wrapping_mul(0x9e37_79b9));

        // Per-method median cycles (per stream!) and ns
        let mut m_mpz = Vec::new();
        let mut m_r2_pl = Vec::new();
        let mut m_r2_pw = Vec::new();
        let mut m_pl = [
            Vec::new(),
            Vec::new(),
            Vec::new(),
            Vec::new(),
            Vec::new(),
            Vec::new(),
        ]; // S = 1, 2, 3, 4, 7, 8
        let mut m_pl8_ns = Vec::new();
        let mut m_pw = [
            Vec::new(),
            Vec::new(),
            Vec::new(),
            Vec::new(),
            Vec::new(),
            Vec::new(),
        ]; // S = 1, 2, 3, 4, 7, 8

        for _mi in 0..n_moduli {
            let (n, e, wb) = make_case(k, &mut rng);
            let modulus = Modulus::new(&n);

            // Warm up lazy SME table once (realistic: Modulus is reused across bases/rounds)
            {
                let mut w_out = vec![0u64; k];
                modulus.pow_limb_multi::<1>(&[2], &e, &mut [w_out.as_mut_slice()]);
            }

            let mut mn = Mpz::new();
            let mut me = Mpz::new();
            let mut mb_limb = Mpz::new();
            let mut mb_wide = Mpz::new();
            let mut mr = Mpz::new();
            mn.set_limbs(&n);
            me.set_limbs(&e);
            mb_limb.set_u64(2);
            mb_wide.set_limbs(&wb[0]);

            let mut outs: Vec<Vec<u64>> = (0..8).map(|_| vec![0u64; k]).collect();

            let mut off_mpz = Vec::new();
            let mut off_r2_pl = Vec::new();
            let mut off_r2_pw = Vec::new();
            let mut off_pl: [Vec<f64>; 6] = Default::default();
            let mut off_pl8_ns = Vec::new();
            let mut off_pw: [Vec<f64>; 6] = Default::default();

            for &off in &offsets {
                let mut c_mpz = f64::INFINITY;
                let mut c_r2_pl = f64::INFINITY;
                let mut c_r2_pw = f64::INFINITY;
                let mut c_pl = [f64::INFINITY; 6];
                let mut ns_pl8 = f64::INFINITY;
                let mut c_pw = [f64::INFINITY; 6];

                let trials = if quick { 2 } else { 3 };
                for _t in 0..trials {
                    with_stack_offset(off, &mut || {
                        // mpz_powm (wide base, standard reference)
                        let (_, cyc, _) = measure(pid, || {
                            for _ in 0..reps {
                                unsafe {
                                    __gmpz_powm(mr.mut_ptr(), mb_wide.ptr(), me.ptr(), mn.ptr());
                                }
                            }
                        });
                        c_mpz = c_mpz.min(cyc as f64 / reps as f64);

                        // r2 pow_limb (single stream)
                        let (_, cyc, _) = measure(pid, || {
                            for _ in 0..reps {
                                modulus.pow_limb(2, &e, &mut outs[0]);
                            }
                        });
                        c_r2_pl = c_r2_pl.min(cyc as f64 / reps as f64);

                        // r2 pow_wide (single stream)
                        let (_, cyc, _) = measure(pid, || {
                            for _ in 0..reps {
                                modulus.pow_wide(&wb[0], &e, &mut outs[0]);
                            }
                        });
                        c_r2_pw = c_r2_pw.min(cyc as f64 / reps as f64);

                        // pow_limb_multi S = 1, 2, 3, 4, 7, 8
                        macro_rules! bench_pl {
                            ($idx:expr, $s:expr, $bs:expr) => {{
                                let (dns, cyc, _) = measure(pid, || {
                                    for _ in 0..reps {
                                        let mut refs: [&mut [u64]; $s] = outs[..$s]
                                            .iter_mut()
                                            .map(|v| v.as_mut_slice())
                                            .collect::<Vec<_>>()
                                            .try_into()
                                            .unwrap();
                                        modulus.pow_limb_multi::<$s>(&$bs, &e, &mut refs);
                                    }
                                });
                                let per_s = cyc as f64 / (reps as f64 * $s as f64);
                                c_pl[$idx] = c_pl[$idx].min(per_s);
                                if $s == 8 {
                                    ns_pl8 = ns_pl8.min(dns as f64 / (reps as f64 * 8.0));
                                }
                            }};
                        }
                        bench_pl!(0, 1, [2]);
                        bench_pl!(1, 2, [2, 3]);
                        bench_pl!(2, 3, [2, 3, 5]);
                        bench_pl!(3, 4, [2, 3, 5, 7]);
                        bench_pl!(4, 7, [2, 3, 5, 7, 11, 13, 17]);
                        bench_pl!(5, 8, bases8);

                        // pow_wide_multi S = 1, 2, 3, 4, 7, 8
                        macro_rules! bench_pw {
                            ($idx:expr, $s:expr) => {{
                                let b_refs: [&[u64]; $s] = (0..$s)
                                    .map(|i| wb[i].as_slice())
                                    .collect::<Vec<_>>()
                                    .try_into()
                                    .unwrap();
                                let (_, cyc, _) = measure(pid, || {
                                    for _ in 0..reps {
                                        let mut refs: [&mut [u64]; $s] = outs[..$s]
                                            .iter_mut()
                                            .map(|v| v.as_mut_slice())
                                            .collect::<Vec<_>>()
                                            .try_into()
                                            .unwrap();
                                        modulus.pow_wide_multi::<$s>(&b_refs, &e, &mut refs);
                                    }
                                });
                                c_pw[$idx] = c_pw[$idx].min(cyc as f64 / (reps as f64 * $s as f64));
                            }};
                        }
                        bench_pw!(0, 1);
                        bench_pw!(1, 2);
                        bench_pw!(2, 3);
                        bench_pw!(3, 4);
                        bench_pw!(4, 7);
                        bench_pw!(5, 8);
                    });
                }

                off_mpz.push(c_mpz);
                off_r2_pl.push(c_r2_pl);
                off_r2_pw.push(c_r2_pw);
                for i in 0..6 {
                    off_pl[i].push(c_pl[i]);
                    off_pw[i].push(c_pw[i]);
                }
                off_pl8_ns.push(ns_pl8);
            }

            m_mpz.push(median(off_mpz));
            m_r2_pl.push(median(off_r2_pl));
            m_r2_pw.push(median(off_r2_pw));
            for i in 0..6 {
                m_pl[i].push(median(off_pl[i].clone()));
                m_pw[i].push(median(off_pw[i].clone()));
            }
            m_pl8_ns.push(median(off_pl8_ns));
        }

        let mpz = median(m_mpz);
        let r2_pl = median(m_r2_pl);
        let r2_pw = median(m_r2_pw);
        let pl: [f64; 6] = std::array::from_fn(|i| median(m_pl[i].clone()));
        let pw: [f64; 6] = std::array::from_fn(|i| median(m_pw[i].clone()));
        let pl8_ms = median(m_pl8_ns) / 1e6;

        println!(
            "{:>5} {:>4} | {:>10.0} {:>10.0} | {:>10.0} {:>10.0} {:>10.0} {:>10.0} {:>10.0} {:>10.0} | {:>5.2}x {:>5.2}x {:>5.2}x | {:>7.3}",
            bits,
            k,
            mpz,
            r2_pl,
            pl[0],
            pl[1],
            pl[2],
            pl[3],
            pl[4],
            pl[5],
            mpz / pl[0],
            mpz / pl[2],
            mpz / pl[5],
            pl8_ms
        );
        wide_rows.push((bits, k, mpz, r2_pw, pw));
    }

    println!();
    println!("=== pow_wide_multi (cycles per stream, median across stack offsets) ===");
    println!(
        "{:>5} {:>4} | {:>10} {:>10} | {:>10} {:>10} {:>10} {:>10} {:>10} {:>10} | {:>6} {:>6} {:>6}",
        "bits",
        "k",
        "mpz_powm",
        "r2_powW",
        "pW_S1/s",
        "pW_S2/s",
        "pW_S3/s",
        "pW_S4/s",
        "pW_S7/s",
        "pW_S8/s",
        "S1x",
        "S3x",
        "S8x"
    );
    println!("{}", "-".repeat(123));
    for (bits, k, mpz, r2_pw, pw) in wide_rows {
        println!(
            "{:>5} {:>4} | {:>10.0} {:>10.0} | {:>10.0} {:>10.0} {:>10.0} {:>10.0} {:>10.0} {:>10.0} | {:>5.2}x {:>5.2}x {:>5.2}x",
            bits,
            k,
            mpz,
            r2_pw,
            pw[0],
            pw[1],
            pw[2],
            pw[3],
            pw[4],
            pw[5],
            mpz / pw[0],
            mpz / pw[2],
            mpz / pw[5]
        );
    }
    println!("Load avg end: {}", load_avg_str());
}

fn run_mont_bench(sizes: &[usize]) {
    let pid = unsafe { getpid() };
    println!("=== mont_sqr_multi & mont_mul_multi (cycles per stream per call) ===");
    println!("Load avg start: {}", load_avg_str());
    println!(
        "{:>5} {:>4} | {:>9} {:>9} {:>9} {:>9} {:>9} | {:>9} {:>9} {:>9} {:>9} {:>9}",
        "bits",
        "k",
        "sqr_r2",
        "sqr_S2/s",
        "sqr_S3/s",
        "sqr_S4/s",
        "sqr_S8/s",
        "mul_r2",
        "mul_S2/s",
        "mul_S3/s",
        "mul_S4/s",
        "mul_S8/s"
    );
    println!("{}", "-".repeat(114));

    let mut rng = Rng(0x55aa_1234_9876_fedc);
    for &bits in sizes {
        let k = bits / 64;
        let reps: usize = match bits {
            512..=1024 => 4000,
            1536..=2048 => 1500,
            3072..=4096 => 600,
            6144..=8192 => 200,
            _ => 80,
        };
        let (n, _, wb) = make_case(k, &mut rng);
        let modulus = Modulus::new(&n);
        let mut scr = modulus.new_scratch();
        let mut xs: Vec<Vec<u64>> = wb.clone();
        let ys: Vec<Vec<u64>> = (0..8)
            .map(|i| wb[(i + 3) & 7].clone())
            .collect();

        // Warmup
        {
            let mut refs: [&mut [u64]; 8] = xs
                .iter_mut()
                .map(|v| v.as_mut_slice())
                .collect::<Vec<_>>()
                .try_into()
                .unwrap();
            modulus.mont_sqr_multi::<8>(&mut refs, &mut scr);
        }

        let mut sqr_r2 = f64::INFINITY;
        let mut mul_r2 = f64::INFINITY;
        let mut sqr_s = [f64::INFINITY; 4]; // S = 2, 3, 4, 8
        let mut mul_s = [f64::INFINITY; 4];

        for _t in 0..5 {
            let (_, c, _) = measure(pid, || {
                for _ in 0..reps {
                    modulus.mont_sqr_in_place(&mut xs[0], &mut scr);
                }
            });
            sqr_r2 = sqr_r2.min(c as f64 / reps as f64);

            let (_, c, _) = measure(pid, || {
                for _ in 0..reps {
                    modulus.mont_mul_assign(&mut xs[0], &ys[0], &mut scr);
                }
            });
            mul_r2 = mul_r2.min(c as f64 / reps as f64);

            macro_rules! b_mont {
                ($idx:expr, $s:expr) => {{
                    let (_, c, _) = measure(pid, || {
                        for _ in 0..reps {
                            let mut refs: [&mut [u64]; $s] = xs[..$s]
                                .iter_mut()
                                .map(|v| v.as_mut_slice())
                                .collect::<Vec<_>>()
                                .try_into()
                                .unwrap();
                            modulus.mont_sqr_multi::<$s>(&mut refs, &mut scr);
                        }
                    });
                    sqr_s[$idx] = sqr_s[$idx].min(c as f64 / (reps as f64 * $s as f64));

                    let yrefs: [&[u64]; $s] = (0..$s)
                        .map(|i| ys[i].as_slice())
                        .collect::<Vec<_>>()
                        .try_into()
                        .unwrap();
                    let (_, c, _) = measure(pid, || {
                        for _ in 0..reps {
                            let mut refs: [&mut [u64]; $s] = xs[..$s]
                                .iter_mut()
                                .map(|v| v.as_mut_slice())
                                .collect::<Vec<_>>()
                                .try_into()
                                .unwrap();
                            modulus.mont_mul_multi::<$s>(&mut refs, &yrefs, &mut scr);
                        }
                    });
                    mul_s[$idx] = mul_s[$idx].min(c as f64 / (reps as f64 * $s as f64));
                }};
            }
            b_mont!(0, 2);
            b_mont!(1, 3);
            b_mont!(2, 4);
            b_mont!(3, 8);
        }

        println!(
            "{:>5} {:>4} | {:>9.1} {:>9.1} {:>9.1} {:>9.1} {:>9.1} | {:>9.1} {:>9.1} {:>9.1} {:>9.1} {:>9.1}",
            bits,
            k,
            sqr_r2,
            sqr_s[0],
            sqr_s[1],
            sqr_s[2],
            sqr_s[3],
            mul_r2,
            mul_s[0],
            mul_s[1],
            mul_s[2],
            mul_s[3]
        );
    }
    println!("Load avg end: {}", load_avg_str());
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let quick = args.iter().any(|a| a == "--quick");
    let mut mode = "pow".to_string();
    let mut sizes = vec![512, 768, 1024, 1536, 2048, 3072, 4096, 6144, 8192, 16384];
    let mut i = 1;
    while i < args.len() {
        if args[i] == "--mode" && i + 1 < args.len() {
            mode = args[i + 1].clone();
            i += 2;
        } else if args[i] == "--sizes" && i + 1 < args.len() {
            sizes = args[i + 1]
                .split(',')
                .map(|s| s.parse::<usize>().unwrap())
                .collect();
            i += 2;
        } else {
            i += 1;
        }
    }
    if mode == "pow" || mode == "all" {
        run_pow_bench(&sizes, quick);
    }
    if mode == "mont" || mode == "all" {
        run_mont_bench(&sizes);
    }
}
