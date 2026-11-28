//! kfuzz: black-box review driver for neon_kernel::Modulus::pow_limb.
//!
//! subcommands: edge, diff, meta, corpus, conc, bench, repro
use kfuzz::gmpref::{self, Mpz};
use kfuzz::*;
use grhprime::Modulus;
use std::collections::BTreeMap;
use std::io::Write;
use std::panic::{catch_unwind, AssertUnwindSafe};
use std::sync::atomic::{AtomicU64, Ordering as AO};
use std::sync::Arc;
use std::time::Instant;

const POISON: u64 = 0xDEAD_BEEF_DEAD_BEEF;

fn arg<T: std::str::FromStr>(args: &[String], name: &str, default: T) -> T {
    let key = format!("--{name}");
    for i in 0..args.len() {
        if args[i] == key && i + 1 < args.len() {
            return args[i + 1].parse().ok().unwrap_or_else(|| panic!("bad value for {key}"));
        }
    }
    default
}
fn argstr(args: &[String], name: &str, default: &str) -> String {
    arg::<String>(args, name, default.to_string())
}

fn now_str() -> String {
    let t = std::time::SystemTime::now().duration_since(std::time::UNIX_EPOCH).unwrap().as_secs();
    format!("unix {t}")
}

/// kernel call with poisoned output, panic capture
fn kernel_pow(m: &Modulus, b: u64, e: &[u64], k: usize) -> Result<Vec<u64>, String> {
    let mut out = vec![POISON; k];
    let r = catch_unwind(AssertUnwindSafe(|| m.pow_limb(b, e, &mut out)));
    match r {
        Ok(()) => Ok(out),
        Err(p) => {
            let msg = if let Some(s) = p.downcast_ref::<&str>() {
                s.to_string()
            } else if let Some(s) = p.downcast_ref::<String>() {
                s.clone()
            } else {
                "panic (non-string payload)".to_string()
            };
            Err(msg)
        }
    }
}

fn new_modulus(n: &[u64]) -> Result<Modulus, String> {
    catch_unwind(AssertUnwindSafe(|| Modulus::new(n))).map_err(|p| {
        if let Some(s) = p.downcast_ref::<&str>() {
            s.to_string()
        } else if let Some(s) = p.downcast_ref::<String>() {
            s.clone()
        } else {
            "panic".into()
        }
    })
}

struct RefCtx {
    b: Mpz,
    e: Mpz,
    r: Mpz,
}
impl RefCtx {
    fn new() -> RefCtx {
        RefCtx { b: Mpz::new(), e: Mpz::new(), r: Mpz::new() }
    }
    fn powm(&mut self, nz: &Mpz, b: u64, e: &[u64], k: usize) -> Vec<u64> {
        self.b.set_u64(b);
        self.e.set_limbs(e);
        gmpref::powm(&mut self.r, &self.b, &self.e, nz);
        self.r.to_limbs(k)
    }
}

/// Shortest top-bit prefix e >> t of the exponent that still fails: binary search on the
/// prefix length (assumes that once the ladder state is wrong it stays wrong), then a linear
/// check of the 64 next-shorter prefixes.
fn minimize(m: &Modulus, nz: &Mpz, b: u64, e: &[u64], k: usize) -> (Vec<u64>, usize) {
    let mut rc = RefCtx::new();
    let bits = bitlen(e);
    let mut fails_at = |t: usize, rc: &mut RefCtx| -> bool {
        let mut ee = e.to_vec();
        shr_vec(&mut ee, t);
        if bitlen(&ee) == 0 {
            return false;
        }
        let got = kernel_pow(m, b, &ee, k);
        let want = rc.powm(nz, b, &ee, k);
        match got {
            Ok(g) => g != want,
            Err(_) => true,
        }
    };
    // largest t with failure, searching t in [0, bits-1]; t = 0 fails by assumption
    let (mut lo, mut hi) = (0usize, bits); // fails at lo; hi = first not-failing candidate bound
    while hi - lo > 1 {
        let mid = (lo + hi) / 2;
        if fails_at(mid, &mut rc) { lo = mid } else { hi = mid }
    }
    let mut best_t = lo;
    for t in (lo + 1)..(lo + 65).min(bits) {
        if fails_at(t, &mut rc) {
            best_t = t;
        }
    }
    let mut v = e.to_vec();
    shr_vec(&mut v, best_t);
    while v.len() > 1 && *v.last().unwrap() == 0 {
        v.pop();
    }
    (v, best_t)
}

fn report_failure(log: &mut std::fs::File, kind: &str, n: &[u64], b: u64, e: &[u64], got: &Result<Vec<u64>, String>, want: &[u64], extra: &str) {
    let gs = match got {
        Ok(g) => hex(g),
        Err(s) => format!("PANIC: {s}"),
    };
    let msg = format!(
        "=== {kind} ({})\nk = {}\nregime = {}\nN = {}\nb = 0x{:x}\ne = {}\nkernel = {}\nmpz_powm = {}\n{extra}\n",
        now_str(),
        n.len(),
        regime(n),
        hex(n),
        b,
        hex_exp(e),
        gs,
        hex(want)
    );
    print!("{msg}");
    let _ = log.write_all(msg.as_bytes());
    let _ = log.flush();
}

// ---------------------------------------------------------------- diff
struct Watch {
    progress: AtomicU64,
    cur_mod: AtomicU64,
    cur_case: AtomicU64,
}

fn spawn_watchdog(w: Arc<Watch>, seed: u64, kmin: usize, kmax: usize, stall_secs: u64) {
    std::thread::spawn(move || {
        let mut last = w.progress.load(AO::Relaxed);
        let mut last_change = Instant::now();
        loop {
            std::thread::sleep(std::time::Duration::from_secs(10));
            let p = w.progress.load(AO::Relaxed);
            if p != last {
                last = p;
                last_change = Instant::now();
            } else if last_change.elapsed().as_secs() > stall_secs {
                let mi = w.cur_mod.load(AO::Relaxed);
                let ci = w.cur_case.load(AO::Relaxed);
                println!(
                    "WATCHDOG: no progress for {}s at seed {seed} kmin {kmin} kmax {kmax} mod_index {mi} case {ci} (wall time; machine load may explain it)",
                    stall_secs
                );
                let _ = std::io::stdout().flush();
                last_change = Instant::now(); // report again later if still stuck
            }
        }
    });
}

#[derive(Default)]
struct Stats {
    per_k: BTreeMap<usize, u64>,
    per_regime: BTreeMap<&'static str, u64>,
    per_mshape: BTreeMap<&'static str, u64>,
    per_eshape: BTreeMap<&'static str, u64>,
    per_path: BTreeMap<&'static str, u64>,
    lead_zero: u64,
    exp_bits: u128,
    zero_results: u64,
    cases: u64,
    moduli: u64,
    mismatches: u64,
    panics: u64,
    noncanon: u64,
}

fn base_path(b: u64, e: &[u64]) -> &'static str {
    let bl = bitlen(e);
    if b <= 1 || bl == 0 || (bl == 1) {
        "trivial"
    } else if b <= 2_642_245 {
        "window"
    } else {
        "binary"
    }
}

fn gen_case(seed: u64, mi: u64, kmin: usize, kmax: usize, primes: &[u64]) -> (ModCase, u64) {
    let mut rm = Rng::new(mix(seed, mi, 0));
    let k = kmin + rm.below((kmax - kmin + 1) as u64) as usize;
    let mc = gen_modulus(&mut rm, k, primes);
    let ncases = 1 + rm.below(16);
    (mc, ncases)
}

fn cmd_diff(args: &[String]) {
    let seed: u64 = arg(args, "seed", 1);
    let kmin: usize = arg(args, "kmin", 2);
    let kmax: usize = arg(args, "kmax", 16);
    let cases: u64 = arg(args, "cases", 100000);
    let lenprof: u32 = arg(args, "lenprof", 0);
    let full: u64 = arg(args, "full", 150);
    let start_mod: u64 = arg(args, "start-mod", 0);
    let report_secs: u64 = arg(args, "report", 120);
    let faillog = argstr(args, "faillog", "fail.txt");
    let stall: u64 = arg(args, "stall", 1800);
    let mut flog = std::fs::OpenOptions::new().create(true).append(true).open(&faillog).unwrap();
    let primes = small_primes(1 << 20);
    println!(
        "diff start {} seed {seed} kmin {kmin} kmax {kmax} cases {cases} lenprof {lenprof} full_permille {full} start_mod {start_mod} debug_assertions {}",
        now_str(),
        cfg!(debug_assertions)
    );
    let w = Arc::new(Watch { progress: AtomicU64::new(0), cur_mod: AtomicU64::new(0), cur_case: AtomicU64::new(0) });
    spawn_watchdog(w.clone(), seed, kmin, kmax, stall);
    let mut st = Stats::default();
    let mut rc = RefCtx::new();
    let t0 = Instant::now();
    let c0 = thread_cpu();
    let mut last_report = Instant::now();
    let mut mi = start_mod;
    while st.cases < cases {
        let (mc, ncases) = gen_case(seed, mi, kmin, kmax, &primes);
        let k = mc.n.len();
        w.cur_mod.store(mi, AO::Relaxed);
        let m = match new_modulus(&mc.n) {
            Ok(m) => m,
            Err(s) => {
                st.panics += 1;
                let msg = format!("=== PANIC in Modulus::new: {s}\nN = {}\nseed {seed} mod_index {mi}\n", hex(&mc.n));
                print!("{msg}");
                let _ = flog.write_all(msg.as_bytes());
                mi += 1;
                continue;
            }
        };
        if m.limbs() != k {
            println!("limbs() mismatch: {} vs {k}", m.limbs());
        }
        let nz = Mpz::from_limbs(&mc.n);
        st.moduli += 1;
        *st.per_k.entry(k).or_default() += 0;
        *st.per_regime.entry(regime(&mc.n)).or_default() += 1;
        *st.per_mshape.entry(mc.shape).or_default() += 1;
        for j in 0..ncases {
            if st.cases >= cases {
                break;
            }
            w.cur_case.store(j, AO::Relaxed);
            let mut r = Rng::new(mix(seed, mi, j + 1));
            let b = gen_base(&mut r, &mc);
            let ec = gen_exp(&mut r, &mc.n, lenprof, full);
            let got = kernel_pow(&m, b, &ec.e, k);
            let want = rc.powm(&nz, b, &ec.e, k);
            st.cases += 1;
            *st.per_k.entry(k).or_default() += 1;
            *st.per_eshape.entry(ec.shape).or_default() += 1;
            *st.per_path.entry(base_path(b, &ec.e)).or_default() += 1;
            if *ec.e.last().unwrap() == 0 {
                st.lead_zero += 1;
            }
            st.exp_bits += bitlen(&ec.e) as u128;
            if want.iter().all(|&x| x == 0) {
                st.zero_results += 1;
            }
            match &got {
                Ok(g) => {
                    if g != &want {
                        st.mismatches += 1;
                        if cmp_limbs(g, &mc.n) != std::cmp::Ordering::Less {
                            st.noncanon += 1;
                        }
                        let (emin, t) = minimize(&m, &nz, b, &ec.e, k);
                        let extra = format!(
                            "seed {seed} mod_index {mi} case {j} mshape {} eshape {}\nminimized exponent (e >> {t}) = {}",
                            mc.shape,
                            ec.shape,
                            hex(&emin)
                        );
                        report_failure(&mut flog, "MISMATCH", &mc.n, b, &ec.e, &got, &want, &extra);
                    }
                }
                Err(_) => {
                    st.panics += 1;
                    let extra = format!("seed {seed} mod_index {mi} case {j} mshape {} eshape {}", mc.shape, ec.shape);
                    report_failure(&mut flog, "PANIC", &mc.n, b, &ec.e, &got, &want, &extra);
                }
            }
            w.progress.fetch_add(1, AO::Relaxed);
        }
        mi += 1;
        if last_report.elapsed().as_secs() >= report_secs {
            last_report = Instant::now();
            println!(
                "progress cases {} moduli {} next_mod {} mismatches {} panics {} wall {:.0}s cpu {:.0}s",
                st.cases,
                st.moduli,
                mi,
                st.mismatches,
                st.panics,
                t0.elapsed().as_secs_f64(),
                thread_cpu() - c0
            );
            let _ = std::io::stdout().flush();
        }
    }
    println!(
        "diff done {} seed {seed} kmin {kmin} kmax {kmax}: cases {} moduli {} (mod_index {start_mod}..{mi}) mismatches {} noncanonical {} panics {} wall {:.0}s cpu {:.0}s",
        now_str(),
        st.cases,
        st.moduli,
        st.mismatches,
        st.noncanon,
        st.panics,
        t0.elapsed().as_secs_f64(),
        thread_cpu() - c0
    );
    println!("  exponent bits total {} (mean {:.1}); cases with leading zero limbs {}; zero results {}", st.exp_bits, st.exp_bits as f64 / st.cases.max(1) as f64, st.lead_zero, st.zero_results);
    println!("  per k: {:?}", st.per_k);
    println!("  per regime (moduli): {:?}", st.per_regime);
    println!("  per modulus shape (moduli): {:?}", st.per_mshape);
    println!("  per exponent shape: {:?}", st.per_eshape);
    println!("  per base path: {:?}", st.per_path);
    if st.mismatches == 0 && st.panics == 0 {
        println!("RESULT diff OK");
    } else {
        println!("RESULT diff FAIL");
    }
}

// ---------------------------------------------------------------- edge matrix
fn edge_moduli(k: usize, rng: &mut Rng) -> Vec<(Vec<u64>, String)> {
    let mut v: Vec<(Vec<u64>, String)> = Vec::new();
    for &top in SPECIAL_TOPS.iter() {
        for lower in 0..4 {
            let mut n = vec![0u64; k];
            for i in 0..k - 1 {
                n[i] = match lower {
                    0 => u64::MAX,
                    1 => 0,
                    2 => rng.next(),
                    _ => 0x5555_5555_5555_5555,
                };
            }
            n[k - 1] = top;
            n[0] |= 1;
            v.push((n, format!("top={top:#x} lower={lower}")));
        }
    }
    for c in [1u64, 3, 5, 0x7fff_ffff, u64::MAX] {
        let mut n = vec![u64::MAX; k];
        n[0] = 0u64.wrapping_sub(c);
        v.push((n, format!("B^k-{c:#x}")));
        let mut n2 = vec![0u64; k];
        n2[0] = c;
        n2[k - 1] = 1;
        v.push((n2, format!("B^(k-1)+{c:#x}")));
    }
    for d in [-4i64, -2, 0, 2, 4] {
        let mut n = vec![0x5555_5555_5555_5555u64; k];
        if d >= 0 {
            let (s, _) = n[0].overflowing_add(d as u64);
            n[0] = s;
        } else {
            n[0] -= d.unsigned_abs();
        }
        v.push((n, format!("(B^k-1)/3{d:+}")));
    }
    // half: B^k/2 - 1 (shift1 with d1 == 0), B^k/2 + 1
    let mut h = vec![u64::MAX; k];
    h[k - 1] = (1 << 63) - 1;
    v.push((h, "B^k/2-1".into()));
    let mut h2 = vec![0u64; k];
    h2[k - 1] = 1 << 63;
    h2[0] = 1;
    v.push((h2, "B^k/2+1".into()));
    v
}

fn cmd_edge(args: &[String]) {
    let seed: u64 = arg(args, "seed", 7);
    let klist: String = argstr(args, "ks", "2-66,72,96,100,127,128,129,200,256,300");
    let maxfull: usize = arg(args, "maxfull", 16);
    let faillog = argstr(args, "faillog", "fail_edge.txt");
    let mut flog = std::fs::OpenOptions::new().create(true).append(true).open(&faillog).unwrap();
    let mut ks = Vec::new();
    for part in klist.split(',') {
        if let Some((a, b)) = part.split_once('-') {
            for k in a.parse::<usize>().unwrap()..=b.parse::<usize>().unwrap() {
                ks.push(k);
            }
        } else {
            ks.push(part.parse().unwrap());
        }
    }
    let mut rng = Rng::new(seed);
    let mut bases: Vec<u64> = SPECIAL_BASES.to_vec();
    bases.extend_from_slice(&[4, 7, 16, 19, 564, 567, 2_642_244, 2_642_247, u64::MAX - 1, (1 << 62) + 1]);
    let t0 = Instant::now();
    let mut total = 0u64;
    let mut bad = 0u64;
    let mut rc = RefCtx::new();
    for &k in &ks {
        let mods = edge_moduli(k, &mut rng);
        let mut kcount = 0u64;
        for (mi, (n, desc)) in mods.iter().enumerate() {
            let m = match new_modulus(n) {
                Ok(m) => m,
                Err(s) => {
                    println!("PANIC new k={k} {desc}: {s}");
                    bad += 1;
                    continue;
                }
            };
            let nz = Mpz::from_limbs(n);
            let short: Vec<Vec<u64>> = vec![
                vec![1],
                vec![1, 0, 0],
                vec![2],
                vec![3],
                vec![4],
                vec![63],
                vec![64],
                vec![65],
                vec![u64::MAX],
                vec![0, 1],
                vec![1, 1],
                vec![u64::MAX, 0],
                vec![0, 0, 1],
                vec![1 << 63],
                vec![rng.next(), rng.next(), rng.next(), rng.next()],
            ];
            // N-1, (N-1)/2, all-ones, random and 2^(64k-1) of full length
            let mut long: Vec<Vec<u64>> = Vec::new();
            let mut nm1 = n.clone();
            nm1[0] -= 1;
            let mut h = nm1.clone();
            shr_vec(&mut h, 1);
            long.push(h);
            long.push(nm1);
            long.push(vec![u64::MAX; k]);
            long.push((0..k).map(|_| rng.next()).collect());
            let mut z = vec![0u64; k];
            z[k - 1] = 1 << 63;
            long.push(z);
            // cost control: all long exponents with all bases up to `maxfull` limbs; above that
            // two long exponents with 8 bases (k <= 64) or one with 3 bases on every third modulus
            let (nlong, nbase_long) = if k <= maxfull {
                (long.len(), bases.len())
            } else if k <= 64 {
                (1, 4)
            } else if mi % 3 == 0 {
                (1, 2)
            } else {
                (0, 0)
            };
            let long_bases = [3u64, u64::MAX, 2_642_246, 1 << 63, 2, 17, (1 << 32) - 1, 565];
            for (bi, &b) in bases.iter().enumerate() {
                let mut exps: Vec<&Vec<u64>> = short.iter().collect();
                let use_long = if k <= maxfull { true } else { long_bases[..nbase_long].contains(&b) };
                let _ = bi;
                if use_long {
                    for e in long.iter().take(nlong) {
                        exps.push(e);
                    }
                }
                for e in exps {
                    let got = kernel_pow(&m, b, e, k);
                    let want = rc.powm(&nz, b, e, k);
                    total += 1;
                    kcount += 1;
                    let ok = matches!(&got, Ok(g) if *g == want);
                    if !ok {
                        bad += 1;
                        report_failure(&mut flog, "EDGE MISMATCH", n, b, e, &got, &want, desc);
                    }
                }
            }
        }
        println!("edge k={k}: {} moduli, {kcount} cases, cumulative failures {bad}, wall {:.0}s", mods.len(), t0.elapsed().as_secs_f64());
        let _ = std::io::stdout().flush();
    }
    println!("edge done: {total} cases, {bad} failures");
    println!("{}", if bad == 0 { "RESULT edge OK" } else { "RESULT edge FAIL" });
}

// ---------------------------------------------------------------- metamorphic
fn limbs_mod(z: &Mpz, k: usize) -> Vec<u64> {
    z.to_limbs(k)
}

fn add_limbs(a: &[u64], b: &[u64]) -> Vec<u64> {
    let n = a.len().max(b.len()) + 1;
    let mut r = vec![0u64; n];
    let mut c = 0u128;
    for i in 0..n {
        let x = if i < a.len() { a[i] } else { 0 } as u128;
        let y = if i < b.len() { b[i] } else { 0 } as u128;
        let s = x + y + c;
        r[i] = s as u64;
        c = s >> 64;
    }
    while r.len() > 1 && *r.last().unwrap() == 0 {
        r.pop();
    }
    r
}

fn gen_prime_bits(rng: &mut Rng, bits: usize) -> Mpz {
    // structured or random start of exactly `bits` bits, then nextprime; retry if it grows
    loop {
        let nl = (bits + 63) / 64;
        let mut v = if rng.chance(1, 2) { limb_runs(rng, nl) } else { (0..nl).map(|_| rng.next()).collect::<Vec<u64>>() };
        let top = (bits - 1) % 64;
        v[nl - 1] &= if top == 63 { u64::MAX } else { (1u64 << (top + 1)) - 1 };
        v[nl - 1] |= 1u64 << top;
        if rng.chance(1, 4) && bits > 2 {
            // just above a power of two, or just below
            v = vec![0u64; nl];
            v[nl - 1] = 1u64 << top;
            if rng.chance(1, 2) {
                // 2^bits - small: fill ones
                for x in v.iter_mut() {
                    *x = u64::MAX;
                }
                v[nl - 1] = if top == 63 { u64::MAX } else { (1u64 << (top + 1)) - 1 };
                v[0] = v[0].wrapping_sub(rng.range(1 << 10, 1 << 20));
            }
        }
        let z = Mpz::from_limbs(&v);
        let mut p = Mpz::new();
        gmpref::nextprime(&mut p, &z);
        if p.bits() == bits {
            return p;
        }
    }
}

fn pow_any(p: &Mpz, b: u64, e: &[u64]) -> Result<Vec<u64>, String> {
    // kernel when p has >= 2 limbs, independent u64 code otherwise
    let l = p.limbs();
    if l.len() >= 2 {
        let m = new_modulus(l)?;
        kernel_pow(&m, b, e, l.len())
    } else {
        Ok(vec![powmod64(b, e, l[0])])
    }
}

fn cmd_meta(args: &[String]) {
    let seed: u64 = arg(args, "seed", 11);
    let kmin: usize = arg(args, "kmin", 2);
    let kmax: usize = arg(args, "kmax", 16);
    let cases: u64 = arg(args, "cases", 10000);
    let lenprof: u32 = arg(args, "lenprof", 0);
    let full: u64 = arg(args, "full", 100);
    let report_secs: u64 = arg(args, "report", 120);
    let faillog = argstr(args, "faillog", "fail_meta.txt");
    let mut flog = std::fs::OpenOptions::new().create(true).append(true).open(&faillog).unwrap();
    let primes = small_primes(1 << 20);
    println!("meta start {} seed {seed} kmin {kmin} kmax {kmax} cases {cases} lenprof {lenprof} full {full} debug_assertions {}", now_str(), cfg!(debug_assertions));
    let t0 = Instant::now();
    let c0 = thread_cpu();
    let mut last = Instant::now();
    let mut n_add = 0u64;
    let mut n_sq = 0u64;
    let mut n_crt = 0u64;
    let mut n_fermat = 0u64;
    let mut n_below = 0u64;
    let mut fails = 0u64;
    let mut per_k: BTreeMap<usize, u64> = BTreeMap::new();
    let mut tmp = Mpz::new();
    let mut tmp2 = Mpz::new();
    let mut ci = 0u64;
    let mut fail = |flog: &mut std::fs::File, what: &str, n: &[u64], b: u64, detail: String| {
        let msg = format!("=== META FAIL {what}\nN = {}\nb = 0x{b:x}\n{detail}\n", hex(n));
        print!("{msg}");
        let _ = flog.write_all(msg.as_bytes());
        let _ = flog.flush();
    };
    while n_add + n_sq + n_crt < cases {
        let mut r = Rng::new(mix(seed, ci, 0));
        ci += 1;
        let k = kmin + r.below((kmax - kmin + 1) as u64) as usize;
        let kind = r.below(3);
        if kind < 2 {
            let mc = gen_modulus(&mut r, k, &primes);
            let n = &mc.n;
            let m = match new_modulus(n) {
                Ok(m) => m,
                Err(s) => {
                    fails += 1;
                    fail(&mut flog, "new panic", n, 0, s);
                    continue;
                }
            };
            let nz = Mpz::from_limbs(n);
            let b = gen_base(&mut r, &mc);
            let below = |v: &Vec<u64>| cmp_limbs(v, n) == std::cmp::Ordering::Less;
            if kind == 0 {
                // b^(e1+e2) = b^e1 * b^e2
                let e1 = gen_exp(&mut r, n, lenprof, full).e;
                let e2 = gen_exp(&mut r, n, lenprof, full).e;
                let es = add_limbs(&e1, &e2);
                let a1 = kernel_pow(&m, b, &e1, k);
                let a2 = kernel_pow(&m, b, &e2, k);
                let a3 = kernel_pow(&m, b, &es, k);
                n_add += 1;
                match (a1, a2, a3) {
                    (Ok(x1), Ok(x2), Ok(x3)) => {
                        n_below += 3;
                        if !below(&x1) || !below(&x2) || !below(&x3) {
                            fails += 1;
                            fail(&mut flog, "not below N", n, b, format!("e1 = {}\ne2 = {}", hex_exp(&e1), hex_exp(&e2)));
                        }
                        let z1 = Mpz::from_limbs(&x1);
                        let z2 = Mpz::from_limbs(&x2);
                        gmpref::mul(&mut tmp, &z1, &z2);
                        gmpref::modulo(&mut tmp2, &tmp, &nz);
                        if limbs_mod(&tmp2, k) != x3 {
                            fails += 1;
                            fail(&mut flog, "add law", n, b, format!("e1 = {}\ne2 = {}\nb^e1 = {}\nb^e2 = {}\nb^(e1+e2) = {}", hex_exp(&e1), hex_exp(&e2), hex(&x1), hex(&x2), hex(&x3)));
                        }
                    }
                    _ => {
                        fails += 1;
                        fail(&mut flog, "panic", n, b, format!("e1 = {}\ne2 = {}", hex_exp(&e1), hex_exp(&e2)));
                    }
                }
            } else {
                // (b^e)^2 = b^(2e)
                let e = gen_exp(&mut r, n, lenprof, full).e;
                let e2 = add_limbs(&e, &e);
                let a1 = kernel_pow(&m, b, &e, k);
                let a2 = kernel_pow(&m, b, &e2, k);
                n_sq += 1;
                match (a1, a2) {
                    (Ok(x1), Ok(x2)) => {
                        n_below += 2;
                        if !below(&x1) || !below(&x2) {
                            fails += 1;
                            fail(&mut flog, "not below N", n, b, format!("e = {}", hex_exp(&e)));
                        }
                        let z1 = Mpz::from_limbs(&x1);
                        gmpref::mul(&mut tmp, &z1, &z1);
                        gmpref::modulo(&mut tmp2, &tmp, &nz);
                        if limbs_mod(&tmp2, k) != x2 {
                            fails += 1;
                            fail(&mut flog, "square law", n, b, format!("e = {}\nb^e = {}\nb^2e = {}", hex_exp(&e), hex(&x1), hex(&x2)));
                        }
                    }
                    _ => {
                        fails += 1;
                        fail(&mut flog, "panic", n, b, format!("e = {}", hex_exp(&e)));
                    }
                }
            }
        } else {
            // CRT with N = p*q, p and q known primes
            let total_bits = r.range((64 * (k - 1) + 2) as u64, (64 * k) as u64) as usize;
            let bp = r.range(2.max(total_bits as u64 / 8), (total_bits - 2) as u64) as usize;
            let bp = if r.chance(1, 4) { r.range(2, 64.min(total_bits as u64 - 2)) as usize } else { bp };
            let bq = total_bits - bp;
            if bq < 2 {
                continue;
            }
            let p = gen_prime_bits(&mut r, bp);
            let q = gen_prime_bits(&mut r, bq);
            if p.cmp(&q) == std::cmp::Ordering::Equal {
                continue;
            }
            let mut nz = Mpz::new();
            gmpref::mul(&mut nz, &p, &q);
            if nz.nlimbs() != k {
                // product landed one limb short; skip
                continue;
            }
            let n = nz.limbs().to_vec();
            let m = match new_modulus(&n) {
                Ok(m) => m,
                Err(s) => {
                    fails += 1;
                    fail(&mut flog, "new panic", &n, 0, s);
                    continue;
                }
            };
            let mc = ModCase { n: n.clone(), shape: "pq", factors: vec![] };
            let b = gen_base(&mut r, &mc);
            let e = gen_exp(&mut r, &n, lenprof, full).e;
            n_crt += 1;
            let rn = kernel_pow(&m, b, &e, k);
            let rp = pow_any(&p, b, &e);
            let rq = pow_any(&q, b, &e);
            match (rn, rp, rq) {
                (Ok(xn), Ok(xp), Ok(xq)) => {
                    n_below += 1;
                    if cmp_limbs(&xn, &n) != std::cmp::Ordering::Less {
                        fails += 1;
                        fail(&mut flog, "not below N", &n, b, format!("e = {}", hex_exp(&e)));
                    }
                    let zp = Mpz::from_limbs(&xp);
                    let zq = Mpz::from_limbs(&xq);
                    if zp.cmp(&p) != std::cmp::Ordering::Less || zq.cmp(&q) != std::cmp::Ordering::Less {
                        fails += 1;
                        fail(&mut flog, "factor residue not below factor", &n, b, format!("p = {}\nq = {}\ne = {}", p.to_hex(), q.to_hex(), hex_exp(&e)));
                    }
                    // recombine: x = rp + p * ((rq - rp) * p^-1 mod q)
                    let mut pinv = Mpz::new();
                    assert!(gmpref::invert(&mut pinv, &p, &q));
                    gmpref::sub(&mut tmp, &zq, &zp);
                    gmpref::mul(&mut tmp2, &tmp, &pinv);
                    gmpref::modulo(&mut tmp, &tmp2, &q);
                    gmpref::mul(&mut tmp2, &tmp, &p);
                    gmpref::add(&mut tmp, &tmp2, &zp);
                    if tmp.to_limbs(k) != xn {
                        fails += 1;
                        fail(&mut flog, "CRT", &n, b, format!("p = {}\nq = {}\ne = {}\nkernel mod N = {}\nrecombined = {}", p.to_hex(), q.to_hex(), hex_exp(&e), hex(&xn), tmp.to_hex()));
                    }
                    // Fermat: b^e = b^(e mod (p-1)) mod p when p does not divide b
                    for (pz, xz) in [(&p, &zp), (&q, &zq)] {
                        if pz.nlimbs() >= 2 {
                            let bm = Mpz::from_u64(b);
                            let mut g = Mpz::new();
                            gmpref::modulo(&mut g, &bm, pz);
                            if g.cmp_u64(0) == std::cmp::Ordering::Equal {
                                continue;
                            }
                            let ez = Mpz::from_limbs(&e);
                            let mut pm1 = Mpz::new();
                            gmpref::sub_u64(&mut pm1, pz, 1);
                            let mut er = Mpz::new();
                            gmpref::modulo(&mut er, &ez, &pm1);
                            if er.cmp_u64(0) == std::cmp::Ordering::Equal {
                                er.set(&pm1);
                            }
                            let el = er.limbs().to_vec();
                            match pow_any(pz, b, &el) {
                                Ok(xf) => {
                                    n_fermat += 1;
                                    if Mpz::from_limbs(&xf).cmp(xz) != std::cmp::Ordering::Equal {
                                        fails += 1;
                                        fail(&mut flog, "Fermat reduction", &n, b, format!("prime = {}\ne = {}\ne mod (p-1) = {}", pz.to_hex(), hex_exp(&e), hex(&el)));
                                    }
                                }
                                Err(s) => {
                                    fails += 1;
                                    fail(&mut flog, "panic", &n, b, s);
                                }
                            }
                        }
                    }
                }
                _ => {
                    fails += 1;
                    fail(&mut flog, "panic", &n, b, format!("e = {}", hex_exp(&e)));
                }
            }
        }
        *per_k.entry(k).or_default() += 1;
        if last.elapsed().as_secs() >= report_secs {
            last = Instant::now();
            println!("progress add {n_add} sq {n_sq} crt {n_crt} fermat {n_fermat} fails {fails} wall {:.0}s cpu {:.0}s", t0.elapsed().as_secs_f64(), thread_cpu() - c0);
            let _ = std::io::stdout().flush();
        }
    }
    println!(
        "meta done {} seed {seed} kmin {kmin} kmax {kmax}: add-law {n_add}, square-law {n_sq}, crt {n_crt}, fermat-reductions {n_fermat}, below-N checks {n_below}, failures {fails}, wall {:.0}s cpu {:.0}s",
        now_str(),
        t0.elapsed().as_secs_f64(),
        thread_cpu() - c0
    );
    println!("  per k: {per_k:?}");
    println!("{}", if fails == 0 { "RESULT meta OK" } else { "RESULT meta FAIL" });
}

// ---------------------------------------------------------------- corpus
fn cmd_corpus(args: &[String]) {
    let dir = argstr(args, "dir", "bench/corpus");
    let seed: u64 = arg(args, "seed", 2026);
    let minbits: usize = arg(args, "minbits", 0);
    let maxbits: usize = arg(args, "maxbits", 4096);
    let nb_small: u64 = arg(args, "bases", 20000);
    let nb_8192: u64 = arg(args, "bases8192", 2000);
    let nb_16384: u64 = arg(args, "bases16384", 200);
    let only: String = argstr(args, "only", "");
    let fermat_n: u64 = arg(args, "fermat", u64::MAX);
    let part: usize = arg(args, "part", 0);
    let parts: usize = arg(args, "parts", 1);
    let faillog = argstr(args, "faillog", "fail_corpus.txt");
    let mut flog = std::fs::OpenOptions::new().create(true).append(true).open(&faillog).unwrap();
    let manifest = std::fs::read_to_string(format!("{dir}/manifest.csv")).unwrap();
    println!(
        "corpus start {} seed {seed} bits {minbits}..={maxbits} bases {nb_small}/{nb_8192}/{nb_16384} fermat_per_prime {} part {part}/{parts} debug_assertions {}",
        now_str(),
        if fermat_n == u64::MAX { "all".to_string() } else { fermat_n.to_string() },
        cfg!(debug_assertions)
    );
    let mut total_bases = 0u64;
    let mut total_fermat = 0u64;
    let mut total_fail = 0u64;
    let mut primes_done = 0u64;
    let t0 = Instant::now();
    let mut entries: Vec<(usize, usize, String)> = Vec::new();
    for (li, line) in manifest.lines().enumerate() {
        if li == 0 {
            continue;
        }
        let f: Vec<&str> = line.split(',').collect();
        if f.len() < 5 || f[4] != "prime" {
            continue;
        }
        let bits: usize = f[1].parse().unwrap();
        if bits < minbits || bits > maxbits {
            continue;
        }
        if !only.is_empty() && !f[0].contains(&only) {
            continue;
        }
        entries.push((bits, li, line.to_string()));
    }
    entries.sort_by_key(|x| (x.0, x.1));
    for (ei, (bits, li, line)) in entries.iter().enumerate() {
        if ei % parts != part {
            continue;
        }
        let (bits, li) = (*bits, *li);
        let f: Vec<&str> = line.split(',').collect();
        let nb = if bits <= 4096 { nb_small } else if bits <= 8192 { nb_8192 } else { nb_16384 };
        let text = std::fs::read_to_string(format!("{dir}/{}", f[0])).unwrap();
        let pz = Mpz::from_hex(text.trim());
        let p = pz.limbs().to_vec();
        let k = p.len();
        // sanity: the file's size class, odd, BPSW says prime (not relied upon)
        let bpsw = gmpref::probab_prime(&pz, 25);
        let m = Modulus::new(&p);
        let mut pm1 = p.clone();
        pm1[0] -= 1; // p odd
        let mut half = pm1.clone();
        shr_vec(&mut half, 1);
        let mut one = vec![0u64; k];
        one[0] = 1;
        let mut minus1 = pm1.clone();
        minus1.truncate(k);
        let mut rng = Rng::new(mix(seed, li as u64, 0));
        let mut fails = 0u64;
        let mut njac = [0u64; 3];
        let mut nferm = 0u64;
        let c0 = thread_cpu();
        for bi in 0..nb {
            let b = rng.range(2, u64::MAX);
            let j = jacobi_u64_big(b, &p);
            let jg = gmpref::jacobi(&Mpz::from_u64(b), &pz);
            if j != jg {
                println!("JACOBI DISAGREE b={b:#x} file {} mine {j} gmp {jg}", f[0]);
                fails += 1;
            }
            njac[(j + 1) as usize] += 1;
            let y = kernel_pow(&m, b, &half, k);
            let z = if bi < fermat_n {
                nferm += 1;
                kernel_pow(&m, b, &pm1, k)
            } else {
                Ok(one.clone())
            };
            let want_y = if j == 1 { one.clone() } else if j == -1 { minus1.clone() } else { vec![0u64; k] };
            let ok_y = matches!(&y, Ok(v) if *v == want_y);
            let ok_z = matches!(&z, Ok(v) if *v == one);
            if !ok_y || !ok_z {
                fails += 1;
                let msg = format!(
                    "=== CORPUS FAIL file {} bits {bits} base index {bi}\np = {}\nb = 0x{b:x}\njacobi = {j}\nb^((p-1)/2) = {}\nb^(p-1) = {}\n",
                    f[0],
                    hex(&p),
                    match &y { Ok(v) => hex(v), Err(s) => format!("PANIC {s}") },
                    match &z { Ok(v) => hex(v), Err(s) => format!("PANIC {s}") },
                );
                print!("{msg}");
                let _ = flog.write_all(msg.as_bytes());
                let _ = flog.flush();
            }
        }
        total_bases += nb;
        total_fermat += nferm;
        total_fail += fails;
        primes_done += 1;
        println!(
            "prime {} bits {bits} limbs {k} regime {} p mod 8 = {} bpsw {bpsw}: {nb} bases checked b^((p-1)/2) = (b/p), {nferm} of them also b^(p-1) = 1, jacobi -1/0/+1 = {}/{}/{}, failures {fails}, cpu {:.1}s, wall total {:.0}s",
            f[0],
            regime(&p),
            p[0] & 7,
            njac[0],
            njac[1],
            njac[2],
            thread_cpu() - c0,
            t0.elapsed().as_secs_f64()
        );
        let _ = std::io::stdout().flush();
    }
    println!("corpus done {}: {primes_done} primes, {total_bases} Euler checks, {total_fermat} Fermat checks, failures {total_fail}", now_str());
    println!("{}", if total_fail == 0 { "RESULT corpus OK" } else { "RESULT corpus FAIL" });
}

// ---------------------------------------------------------------- exhaustive short exponents
/// Every exponent 1..=emax for the bases at each sliding-window width boundary and a few
/// large bases, on structured moduli of several limb counts (all three regimes).
fn cmd_winexh(args: &[String]) {
    let emax: u64 = arg(args, "emax", 2048);
    let klist: String = argstr(args, "ks", "2-20,28,29,59,60,61,64,65,100");
    let seed: u64 = arg(args, "seed", 31);
    let faillog = argstr(args, "faillog", "fail_winexh.txt");
    let mut flog = std::fs::OpenOptions::new().create(true).append(true).open(&faillog).unwrap();
    let mut ks = Vec::new();
    for part in klist.split(',') {
        if let Some((a, b)) = part.split_once('-') {
            for k in a.parse::<usize>().unwrap()..=b.parse::<usize>().unwrap() {
                ks.push(k);
            }
        } else {
            ks.push(part.parse().unwrap());
        }
    }
    let bases = [2u64, 3, 4, 17, 18, 565, 566, 2_642_245, 2_642_246, u64::MAX];
    let mut rng = Rng::new(seed);
    let mut rc = RefCtx::new();
    let mut total = 0u64;
    let mut bad = 0u64;
    let t0 = Instant::now();
    for &k in &ks {
        // normalized random, scaled (top limb 1), shift1 band ((B^k-1)/3 - 2), B^k - 1 (d1 = 0)
        let mut mods: Vec<Vec<u64>> = Vec::new();
        let mut a: Vec<u64> = (0..k).map(|_| rng.next()).collect();
        a[k - 1] |= 1 << 63;
        a[0] |= 1;
        mods.push(a);
        let mut s = vec![0u64; k];
        s[k - 1] = 1;
        s[0] = 0x2B;
        mods.push(s);
        let mut t = vec![0x5555_5555_5555_5555u64; k];
        t[0] -= 2;
        mods.push(t);
        mods.push(vec![u64::MAX; k]);
        for n in &mods {
            let m = Modulus::new(n);
            let nz = Mpz::from_limbs(n);
            for &b in &bases {
                for ev in 1..=emax {
                    let e = [ev];
                    let got = kernel_pow(&m, b, &e, k);
                    let want = rc.powm(&nz, b, &e, k);
                    total += 1;
                    if !matches!(&got, Ok(g) if *g == want) {
                        bad += 1;
                        report_failure(&mut flog, "WINEXH MISMATCH", n, b, &e, &got, &want, "");
                    }
                }
            }
        }
        println!("winexh k={k}: cumulative {total} cases, {bad} failures, wall {:.0}s", t0.elapsed().as_secs_f64());
        let _ = std::io::stdout().flush();
    }
    println!("winexh done {}: {total} cases (every exponent 1..={emax}), {bad} failures", now_str());
    println!("{}", if bad == 0 { "RESULT winexh OK" } else { "RESULT winexh FAIL" });
}

// ---------------------------------------------------------------- synthetic primes, all regimes
/// Euler's criterion and Fermat on BPSW-probable primes built from the structured modulus
/// generator (covers the scaled and shift1 regimes, which the certified corpus does not).
/// A failure is checked against mpz_powm to tell a kernel bug from a composite "prime".
fn cmd_euler(args: &[String]) {
    let seed: u64 = arg(args, "seed", 5005);
    let kmin: usize = arg(args, "kmin", 2);
    let kmax: usize = arg(args, "kmax", 16);
    let nprimes: u64 = arg(args, "primes", 1000);
    let nbases: u64 = arg(args, "bases", 8);
    let report_secs: u64 = arg(args, "report", 120);
    let faillog = argstr(args, "faillog", "fail_euler.txt");
    let mut flog = std::fs::OpenOptions::new().create(true).append(true).open(&faillog).unwrap();
    let primes = small_primes(1 << 20);
    println!("euler start {} seed {seed} kmin {kmin} kmax {kmax} primes {nprimes} bases/prime {nbases} debug_assertions {}", now_str(), cfg!(debug_assertions));
    let t0 = Instant::now();
    let c0 = thread_cpu();
    let mut last = Instant::now();
    let mut done = 0u64;
    let mut checks = 0u64;
    let mut fails = 0u64;
    let mut per_regime: BTreeMap<&'static str, u64> = BTreeMap::new();
    let mut per_shape: BTreeMap<&'static str, u64> = BTreeMap::new();
    let mut per_k: BTreeMap<usize, u64> = BTreeMap::new();
    let mut ci = 0u64;
    let mut rc = RefCtx::new();
    while done < nprimes {
        let mut r = Rng::new(mix(seed, ci, 0));
        ci += 1;
        let k = kmin + r.below((kmax - kmin + 1) as u64) as usize;
        let mc = gen_modulus(&mut r, k, &primes);
        let start = Mpz::from_limbs(&mc.n);
        let mut pz = Mpz::new();
        gmpref::nextprime(&mut pz, &start);
        if pz.nlimbs() != k {
            continue;
        }
        let p = pz.limbs().to_vec();
        let m = match new_modulus(&p) {
            Ok(m) => m,
            Err(s) => {
                fails += 1;
                println!("PANIC new {s} p = {}", hex(&p));
                continue;
            }
        };
        done += 1;
        *per_regime.entry(regime(&p)).or_default() += 1;
        *per_shape.entry(mc.shape).or_default() += 1;
        *per_k.entry(k).or_default() += 1;
        let mut pm1 = p.clone();
        pm1[0] -= 1;
        let mut half = pm1.clone();
        shr_vec(&mut half, 1);
        let mut one = vec![0u64; k];
        one[0] = 1;
        let mc2 = ModCase { n: p.clone(), shape: mc.shape, factors: vec![] };
        for _ in 0..nbases {
            let b = gen_base(&mut r, &mc2);
            if b <= 1 {
                continue;
            }
            let j = jacobi_u64_big(b, &p);
            let jg = gmpref::jacobi(&Mpz::from_u64(b), &pz);
            let want_y = if j == 1 { one.clone() } else { pm1.clone() };
            let y = kernel_pow(&m, b, &half, k);
            let z = kernel_pow(&m, b, &pm1, k);
            checks += 1;
            let ok = j == jg && j != 0 && matches!(&y, Ok(v) if *v == want_y) && matches!(&z, Ok(v) if *v == one);
            if !ok {
                // decide with mpz_powm whether the kernel or the primality guess is at fault
                let ry = rc.powm(&pz, b, &half, k);
                let rz = rc.powm(&pz, b, &pm1, k);
                let kernel_wrong = !matches!(&y, Ok(v) if *v == ry) || !matches!(&z, Ok(v) if *v == rz);
                let msg = format!(
                    "=== EULER {} k {k} regime {} shape {}\np = {}\nb = 0x{b:x}\njacobi mine {j} gmp {jg}\nkernel b^((p-1)/2) = {}\nmpz    b^((p-1)/2) = {}\nkernel b^(p-1) = {}\nmpz    b^(p-1) = {}\n",
                    if kernel_wrong { "KERNEL MISMATCH" } else { "not prime / jacobi issue" },
                    regime(&p),
                    mc.shape,
                    hex(&p),
                    match &y { Ok(v) => hex(v), Err(s) => format!("PANIC {s}") },
                    hex(&ry),
                    match &z { Ok(v) => hex(v), Err(s) => format!("PANIC {s}") },
                    hex(&rz)
                );
                print!("{msg}");
                let _ = flog.write_all(msg.as_bytes());
                let _ = flog.flush();
                fails += 1;
            }
        }
        if last.elapsed().as_secs() >= report_secs {
            last = Instant::now();
            println!("progress primes {done} checks {checks} fails {fails} wall {:.0}s cpu {:.0}s", t0.elapsed().as_secs_f64(), thread_cpu() - c0);
            let _ = std::io::stdout().flush();
        }
    }
    println!(
        "euler done {} seed {seed} kmin {kmin} kmax {kmax}: {done} primes, {checks} bases (Euler and Fermat each), failures {fails}, wall {:.0}s cpu {:.0}s",
        now_str(),
        t0.elapsed().as_secs_f64(),
        thread_cpu() - c0
    );
    println!("  per regime: {per_regime:?}");
    println!("  per shape: {per_shape:?}");
    println!("  per k: {per_k:?}");
    println!("{}", if fails == 0 { "RESULT euler OK" } else { "RESULT euler FAIL" });
}

// ---------------------------------------------------------------- concurrency
fn cmd_conc(args: &[String]) {
    let threads: usize = arg(args, "threads", 4);
    let seed: u64 = arg(args, "seed", 99);
    let tasks: usize = arg(args, "tasks", 200);
    let sizes: String = argstr(args, "bits", "256,640,1024,1536,2048,3200,4096");
    let primes = small_primes(1 << 16);
    let mut rng = Rng::new(seed);
    let mut fails = 0u64;
    let mut total = 0u64;
    println!("conc start {} threads {threads} tasks/size {tasks}", now_str());
    for sb in sizes.split(',') {
        let bits: usize = sb.parse().unwrap();
        let k = bits / 64;
        // one structured or random modulus per regime
        for variant in 0..3 {
            let mut n: Vec<u64> = (0..k).map(|_| rng.next()).collect();
            match variant {
                0 => n[k - 1] |= 1 << 63,                // normalized
                1 => n[k - 1] = rng.range(1, 1 << 40),   // scaled
                _ => n[k - 1] = 0x6000_0000_0000_0000 | (rng.next() >> 3), // shift1 band
            }
            n[0] |= 1;
            let _ = &primes;
            let m = Modulus::new(&n);
            let nz = Mpz::from_limbs(&n);
            let mut work: Vec<(u64, Vec<u64>)> = Vec::new();
            for i in 0..tasks {
                let b = if i % 3 == 0 { rng.range(2, 2_642_245) } else { rng.next() };
                let el = rng.range(1, k as u64) as usize;
                let e: Vec<u64> = (0..el).map(|_| rng.next()).collect();
                work.push((b, e));
            }
            // single-threaded reference results from the kernel itself, checked against mpz_powm
            let mut rc = RefCtx::new();
            let single: Vec<Vec<u64>> = work
                .iter()
                .map(|(b, e)| {
                    let mut out = vec![0u64; k];
                    m.pow_limb(*b, e, &mut out);
                    let want = rc.powm(&nz, *b, e, k);
                    if out != want {
                        println!("single-thread mismatch vs mpz_powm b={b:#x}");
                    }
                    out
                })
                .collect();
            let mref = &m;
            let wref = &work;
            let sref = &single;
            let bad = std::sync::atomic::AtomicU64::new(0);
            let done = std::sync::atomic::AtomicU64::new(0);
            std::thread::scope(|s| {
                for t in 0..threads {
                    let bad = &bad;
                    let done = &done;
                    s.spawn(move || {
                        // each thread walks the task list in its own order, 3 passes
                        let n = wref.len();
                        let mut out = vec![0u64; k];
                        for pass in 0..3 {
                            for i in 0..n {
                                let idx = (i * (2 * t + 1) + pass * 7 + t * 13) % n;
                                let (b, e) = &wref[idx];
                                for x in out.iter_mut() {
                                    *x = POISON;
                                }
                                mref.pow_limb(*b, e, &mut out);
                                if out != sref[idx] {
                                    bad.fetch_add(1, AO::Relaxed);
                                }
                                done.fetch_add(1, AO::Relaxed);
                            }
                        }
                    });
                }
            });
            let b = bad.load(AO::Relaxed);
            let d = done.load(AO::Relaxed);
            fails += b;
            total += d;
            println!("conc bits {bits} variant {variant} regime {}: {d} concurrent calls on one Modulus, {b} differ from single-thread", regime(&n));
            let _ = std::io::stdout().flush();
        }
    }
    println!("conc done {}: {total} calls, {fails} differences", now_str());
    println!("{}", if fails == 0 { "RESULT conc OK" } else { "RESULT conc FAIL" });
}

// ---------------------------------------------------------------- bench
fn cmd_bench(args: &[String]) {
    let reps: usize = arg(args, "reps", 21);
    let seed: u64 = arg(args, "seed", 4242);
    let sizes: String = argstr(args, "bits", "256,512,1024,2048,4096");
    let inputs: usize = arg(args, "inputs", 3);
    let mut rng = Rng::new(seed);
    println!("bench start {} reps {reps} inputs/size {inputs} (thread CPU time, minimum over interleaved repetitions)", now_str());
    struct Case {
        bits: usize,
        m: Modulus,
        nz: Mpz,
        b: u64,
        e: Vec<u64>,
        ez: Mpz,
        bz: Mpz,
        inner: usize,
    }
    let mut cases: Vec<Case> = Vec::new();
    for sb in sizes.split(',') {
        let bits: usize = sb.parse().unwrap();
        let k = bits / 64;
        for _ in 0..inputs {
            let mut n: Vec<u64> = (0..k).map(|_| rng.next()).collect();
            n[k - 1] |= 1 << 63;
            n[0] |= 1;
            let mut e = n.clone();
            e[0] -= 1;
            shr_vec(&mut e, 1); // (N-1)/2
            let b = rng.next() | (1 << 63) | 1;
            let m = Modulus::new(&n);
            let nz = Mpz::from_limbs(&n);
            let ez = Mpz::from_limbs(&e);
            let bz = Mpz::from_u64(b);
            // verify before timing
            let mut out = vec![0u64; k];
            m.pow_limb(b, &e, &mut out);
            let mut r = Mpz::new();
            gmpref::powm(&mut r, &bz, &ez, &nz);
            assert_eq!(out, r.to_limbs(k), "bench input mismatch");
            let inner = match bits {
                0..=256 => 400,
                257..=512 => 100,
                513..=1024 => 20,
                1025..=2048 => 4,
                _ => 1,
            };
            cases.push(Case { bits, m, nz, b, e, ez, bz, inner });
        }
    }
    let nc = cases.len();
    let mut best_p = vec![f64::INFINITY; nc];
    let mut best_k = vec![f64::INFINITY; nc];
    let mut all_p: Vec<Vec<f64>> = vec![Vec::new(); nc];
    let mut all_k: Vec<Vec<f64>> = vec![Vec::new(); nc];
    let mut r = Mpz::new();
    for rep in 0..reps {
        for (ci, c) in cases.iter().enumerate() {
            let k = c.bits / 64;
            let mut out = vec![0u64; k];
            let order = (rep + ci) % 2;
            for phase in 0..2 {
                if phase == order {
                    let t = thread_cpu();
                    for _ in 0..c.inner {
                        gmpref::powm(&mut r, &c.bz, &c.ez, &c.nz);
                    }
                    let dt = (thread_cpu() - t) / c.inner as f64;
                    best_p[ci] = best_p[ci].min(dt);
                    all_p[ci].push(dt);
                } else {
                    let t = thread_cpu();
                    for _ in 0..c.inner {
                        c.m.pow_limb(c.b, &c.e, &mut out);
                    }
                    let dt = (thread_cpu() - t) / c.inner as f64;
                    best_k[ci] = best_k[ci].min(dt);
                    all_k[ci].push(dt);
                }
            }
            std::hint::black_box(&out);
        }
    }
    let med = |v: &Vec<f64>| {
        let mut w = v.clone();
        w.sort_by(|a, b| a.partial_cmp(b).unwrap());
        w[w.len() / 2]
    };
    println!("bits | input | powm min ms | powm med ms | kernel min ms | kernel med ms | ratio min/min | ratio med/med");
    let mut per_size: BTreeMap<usize, (f64, f64)> = BTreeMap::new();
    for (ci, c) in cases.iter().enumerate() {
        let pmin = best_p[ci] * 1e3;
        let kmin = best_k[ci] * 1e3;
        let pmed = med(&all_p[ci]) * 1e3;
        let kmed = med(&all_k[ci]) * 1e3;
        println!("{} | {} | {:.5} | {:.5} | {:.5} | {:.5} | {:.3} | {:.3}", c.bits, ci % inputs, pmin, pmed, kmin, kmed, pmin / kmin, pmed / kmed);
        let ent = per_size.entry(c.bits).or_insert((f64::INFINITY, f64::INFINITY));
        ent.0 = ent.0.min(pmin);
        ent.1 = ent.1.min(kmin);
    }
    println!("summary (min over inputs and repetitions):");
    for (bits, (p, k)) in per_size {
        println!("  {bits} bits: mpz_powm {p:.5} ms, pow_limb {k:.5} ms, ratio {:.3}", p / k);
    }
    println!("bench done {}", now_str());
}

// ---------------------------------------------------------------- repro
fn cmd_repro(args: &[String]) {
    let n = parse_hex_limbs(&argstr(args, "n", "0x0"));
    let b: u64 = u64::from_str_radix(argstr(args, "b", "0x0").trim_start_matches("0x"), 16).unwrap();
    let mut e = parse_hex_limbs(&argstr(args, "e", "0x1"));
    let lead: usize = arg(args, "lead", 0);
    e.extend(std::iter::repeat(0).take(lead));
    let k = n.len();
    let m = Modulus::new(&n);
    let nz = Mpz::from_limbs(&n);
    let got = kernel_pow(&m, b, &e, k);
    let mut rc = RefCtx::new();
    let want = rc.powm(&nz, b, &e, k);
    println!("k = {k}, regime {}", regime(&n));
    println!("kernel   = {}", match &got { Ok(g) => hex(g), Err(s) => format!("PANIC {s}") });
    println!("mpz_powm = {}", hex(&want));
    println!("{}", if matches!(&got, Ok(g) if *g == want) { "MATCH" } else { "MISMATCH" });
}

fn main() {
    // keep panic messages short in logs; failures are reported by the harness
    std::panic::set_hook(Box::new(|info| {
        eprintln!("panic: {info}");
    }));
    let args: Vec<String> = std::env::args().collect();
    if args.len() < 2 {
        eprintln!("usage: kfuzz <edge|diff|meta|corpus|conc|bench|repro> [--opts]");
        std::process::exit(2);
    }
    let rest = &args[2..];
    match args[1].as_str() {
        "edge" => cmd_edge(rest),
        "diff" => cmd_diff(rest),
        "meta" => cmd_meta(rest),
        "corpus" => cmd_corpus(rest),
        "euler" => cmd_euler(rest),
        "winexh" => cmd_winexh(rest),
        "conc" => cmd_conc(rest),
        "bench" => cmd_bench(rest),
        "repro" => cmd_repro(rest),
        _ => {
            eprintln!("unknown subcommand");
            std::process::exit(2);
        }
    }
}
