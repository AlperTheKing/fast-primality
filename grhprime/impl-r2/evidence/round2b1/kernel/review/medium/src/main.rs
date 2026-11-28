//! Differential tests of the UNMODIFIED kernel copy (`../crate`) against mpz_powm.
//!
//! usage: harness_diff MODE SEED COUNT THREADS [PYFILE PYRATE]
//!   MODE = main    : k uniform in 17..=130, 30% of moduli from the boundary list
//!          large   : k uniform in 131..=600, 20% from {131,255,256,257,300,384,511,512,513,600}
//!          bound   : deterministic grid (k list x 20 shapes x 9 bases x 4 exponent kinds), COUNT ignored
//!          huge    : k = 2048 and 1024, a fixed set of shapes/bases, exponent 256..1024 bits
//!          full512 : k = 512, exponents N-1 and (N-1)/2
//!          selftest: negative control (a corrupted result must be reported)
//!   PYFILE/PYRATE  : write a random fraction PYRATE of the cases as "N b e result" (hex) for
//!                    an independent check with Python's pow().
mod common;
use common::*;
use grhprime::Modulus;
use std::collections::BTreeMap;
use std::io::Write;
use std::sync::Mutex;
use std::time::Instant;

const BOUNDARY: [usize; 29] = [16, 17, 18, 19, 20, 21, 22, 23, 24, 25, 26, 27, 28, 29, 30, 31, 32, 58, 59, 60, 61, 62, 63, 64, 65, 127, 128, 129, 130];

#[derive(Default)]
struct Stats {
    cases: u64,
    fails: u64,
    noncanon: u64,
    count: BTreeMap<String, u64>,
    ebits: u64,
    t_ours: f64,
    t_ref: f64,
}
impl Stats {
    fn bump(&mut self, key: String) {
        *self.count.entry(key).or_insert(0) += 1;
    }
    fn merge(&mut self, o: Stats) {
        self.cases += o.cases;
        self.fails += o.fails;
        self.noncanon += o.noncanon;
        self.ebits += o.ebits;
        self.t_ours += o.t_ours;
        self.t_ref += o.t_ref;
        for (k, v) in o.count {
            *self.count.entry(k).or_insert(0) += v;
        }
    }
}

struct Ctx<'a> {
    py: Option<&'a Mutex<std::fs::File>>,
    py_rate: f64,
    corrupt: bool,
}

fn kbucket(k: usize) -> String {
    match k {
        ..=16 => format!("k={:03}", k),
        17..=32 => format!("k={:03}", k),
        33..=57 => "k=033..057".into(),
        58..=65 => format!("k={:03}", k),
        66..=126 => "k=066..126".into(),
        127..=130 => format!("k={:03}", k),
        131..=254 => "k=131..254".into(),
        255..=257 => format!("k={:03}", k),
        258..=510 => "k=258..510".into(),
        511..=513 => format!("k={:03}", k),
        514..=600 => "k=514..600".into(),
        _ => format!("k={}", k),
    }
}

fn one_case(st: &mut Stats, refm: &mut Ref, r: &mut Rng, md: &Modulus, n: &[u64], shape: u32, b: u64, bc: usize, e: &[u64], ec: usize, cx: &Ctx) {
    let k = n.len();
    let mut out = vec![0xDEAD_BEEF_DEAD_BEEFu64; k];
    let t0 = Instant::now();
    md.pow_limb(b, e, &mut out);
    let t1 = Instant::now();
    let want = refm.powm(b, e, n);
    let t2 = Instant::now();
    st.t_ours += (t1 - t0).as_secs_f64();
    st.t_ref += (t2 - t1).as_secs_f64();
    if cx.corrupt && r.chance(0.5) {
        let i = r.idx(k);
        out[i] ^= 1u64 << r.below(64);
    }
    let (reg, d1z) = classify(n);
    st.cases += 1;
    let mut el = e.len();
    while el > 0 && e[el - 1] == 0 {
        el -= 1;
    }
    st.ebits += if el == 0 { 0 } else { (el as u64 - 1) * 64 + 64 - e[el - 1].leading_zeros() as u64 };
    st.bump(format!("A {}", kbucket(k)));
    st.bump(format!("B shape {:>2} {}", shape, SHAPE_NAMES[shape as usize]));
    st.bump(format!("C regime {:?}{}", reg, if d1z { " d1==0" } else { "" }));
    st.bump(format!("D base {}", BASE_NAMES[bc]));
    st.bump(format!("E exp {}", EXP_NAMES[ec]));
    st.bump(format!("F path {}", path_name(k, b, e)));
    if out != want || cmp_limbs(&out, n) != std::cmp::Ordering::Less {
        if cmp_limbs(&out, n) != std::cmp::Ordering::Less {
            st.noncanon += 1;
        }
        st.fails += 1;
        if st.fails <= 20 {
            eprintln!(
                "FAIL k={} shape={} regime={:?} path={} N={} b={:#x} e={} got={} want={}",
                k,
                SHAPE_NAMES[shape as usize],
                reg,
                path_name(k, b, e),
                hex(n),
                b,
                hex(e),
                hex(&out),
                hex(&want)
            );
        }
    }
    if let Some(py) = cx.py {
        if r.chance(cx.py_rate) {
            let mut f = py.lock().unwrap();
            writeln!(f, "{} {:#x} {} {}", hex(n), b, hex(e), hex(&out)).unwrap();
        }
    }
}

fn run_random(seed: u64, count: usize, mode: &str, cx: &Ctx) -> Stats {
    let mut r = Rng::new(seed);
    let mut refm = Ref::new();
    let mut st = Stats::default();
    let per_mod = 3;
    let mut done = 0;
    while done < count {
        let k = match mode {
            "main" => {
                if r.chance(0.3) {
                    BOUNDARY[r.idx(BOUNDARY.len())]
                } else {
                    r.range(17, 130) as usize
                }
            }
            "large" => {
                if r.chance(0.2) {
                    [131usize, 255, 256, 257, 300, 384, 511, 512, 513, 600][r.idx(10)]
                } else {
                    r.range(131, 600) as usize
                }
            }
            _ => unreachable!(),
        };
        let shape = r.below(NSHAPES as u64) as u32;
        let n = gen_modulus(&mut r, k, shape);
        let md = Modulus::new(&n);
        for _ in 0..per_mod {
            let (b, bc) = gen_base(&mut r);
            let (e, ec) = gen_exp(&mut r, &n, p_full(k));
            one_case(&mut st, &mut refm, &mut r, &md, &n, shape, b, bc, &e, ec, cx);
            done += 1;
        }
    }
    st
}

fn run_bound(seed: u64, part: usize, nparts: usize, cx: &Ctx) -> Stats {
    let mut r = Rng::new(seed);
    let mut refm = Ref::new();
    let mut st = Stats::default();
    let ks: Vec<usize> = BOUNDARY.iter().cloned().chain([200usize, 255, 256, 257, 511, 512, 513].iter().cloned()).collect();
    let mut idx = 0usize;
    for &k in &ks {
        for shape in 0..NSHAPES {
            let mine = idx % nparts == part;
            idx += 1;
            // keep the RNG stream independent of the partition
            let n = gen_modulus(&mut r, k, shape);
            let rb = r.next();
            if !mine {
                continue;
            }
            let mut rr = Rng::new(rb);
            let md = Modulus::new(&n);
            let bases: [(u64, usize); 9] = [(1, 0), (2, 1), (3, 2), (1 << 32, 3), (1 << 63, 4), (u64::MAX, 5), (rr.next() | 1 << 63, 6), (WIN_MAX, 7), (WIN_MAX + 1, 7)];
            for (bi, &(b, bc)) in bases.iter().enumerate() {
                for ek in 0..4 {
                    let (e, ec): (Vec<u64>, usize) = match ek {
                        0 => {
                            // (N-1)/2 for k <= 130 and bases 2, 2^64-1, random; else 3 random limbs
                            if k <= 130 && (bi == 1 || bi == 5 || bi == 6) {
                                let mut e = n.clone();
                                e[0] &= !1;
                                for i in 0..k {
                                    e[i] = (e[i] >> 1) | if i + 1 < k { e[i + 1] << 63 } else { 0 };
                                }
                                (e, 7)
                            } else {
                                (vec![rr.next(), rr.next(), rr.next() | 1], 0)
                            }
                        }
                        1 => (vec![rr.next(), rr.next() | 1], 0),
                        2 => (vec![0, 1], 2),
                        _ => (vec![u64::MAX, u64::MAX], 3),
                    };
                    one_case(&mut st, &mut refm, &mut rr, &md, &n, shape, b, bc, &e, ec, cx);
                }
            }
        }
    }
    st
}

fn run_fixed(seed: u64, ks: &[usize], shapes: &[u32], bases: &[(u64, usize)], ebits: &[usize], full: bool, part: usize, nparts: usize, cx: &Ctx) -> Stats {
    let mut r = Rng::new(seed);
    let mut refm = Ref::new();
    let mut st = Stats::default();
    let mut idx = 0usize;
    for &k in ks {
        for &shape in shapes {
            let n = gen_modulus(&mut r, k, shape);
            let md = Modulus::new(&n);
            for &(b, bc) in bases {
                let bb = if bc == 6 { r.next() | (1 << 63) } else { b };
                let exps: Vec<(Vec<u64>, usize)> = if full {
                    let mut e1 = n.clone();
                    e1[0] &= !1;
                    let mut e2 = e1.clone();
                    for i in 0..k {
                        e2[i] = (e1[i] >> 1) | if i + 1 < k { e1[i + 1] << 63 } else { 0 };
                    }
                    if idx % 2 == 0 { vec![(e1, 6)] } else { vec![(e2, 7)] }
                } else {
                    ebits.iter().map(|&bits| {
                        let l = (bits + 63) / 64;
                        let mut e: Vec<u64> = (0..l).map(|_| r.next()).collect();
                        e[l - 1] |= 1u64 << ((bits - 1) % 64);
                        if bits % 64 != 0 {
                            e[l - 1] &= (1u64 << (bits % 64)) - 1;
                        }
                        (e, 0)
                    }).collect()
                };
                for (e, ec) in exps {
                    let mine = idx % nparts == part;
                    idx += 1;
                    if mine {
                        let t0 = Instant::now();
                        one_case(&mut st, &mut refm, &mut r, &md, &n, shape, bb, bc, &e, ec, cx);
                        eprintln!("  done k={} shape={} b={:#x} ebits={} in {:.1}s", k, SHAPE_NAMES[shape as usize], bb, e.len() * 64, t0.elapsed().as_secs_f64());
                    }
                }
            }
        }
    }
    st
}

/// Zero residues: N = p^j (exactly k limbs, smallest / random / largest such j), b = p^i, and
/// exponents around the threshold t = ceil(j/i) where b^e becomes 0 mod N, plus N-1, (N-1)/2.
/// In the unscaled regimes the ladder then carries x = 0 mod M in non-canonical form (M, 2M).
fn run_zero(seed: u64, part: usize, nparts: usize, cx: &Ctx) -> Stats {
    let mut r = Rng::new(seed);
    let mut refm = Ref::new();
    let mut st = Stats::default();
    let ks = [17usize, 18, 19, 20, 24, 28, 29, 30, 40, 58, 59, 60, 61, 64, 96, 128, 130];
    let primes: [u64; 6] = [3, 5, 7, u64::MAX, (1 << 32) + 1, 65537];
    let mut idx = 0usize;
    for &k in &ks {
        for &p in &primes {
            // all powers of p with exactly k limbs
            let mut v = vec![1u64];
            let mut j = 0usize;
            while v.len() < k || *v.last().unwrap() == 0 {
                v = trim(mul_small(&v, p));
                j += 1;
            }
            let mut pows: Vec<(Vec<u64>, usize)> = Vec::new();
            while v.len() == k {
                pows.push((v.clone(), j));
                v = trim(mul_small(&v, p));
                j += 1;
            }
            let picks = [0usize, r.idx(pows.len()), pows.len() - 1];
            for &pi in &picks {
                let (n, j) = pows[pi].clone();
                let md = Modulus::new(&n);
                // bases p^i: i = 1, 2 (if it fits), largest power fitting in 64 bits
                let mut bases: Vec<(u64, usize)> = vec![(p, 1)];
                if let Some(p2) = p.checked_mul(p) {
                    bases.push((p2, 2));
                    let (mut pb, mut ib) = (p2, 2usize);
                    while let Some(q) = pb.checked_mul(p) {
                        pb = q;
                        ib += 1;
                    }
                    if ib > 2 {
                        bases.push((pb, ib));
                    }
                }
                for &(b, i) in &bases {
                    let t = (j + i - 1) / i; // b^e == 0 mod N  <=>  e >= t
                    let mut exps: Vec<Vec<u64>> = vec![vec![(t - 1).max(2) as u64], vec![t as u64], vec![t as u64 + 1], vec![2 * t as u64 + r.below(64)]];
                    let mut e1 = n.clone();
                    e1[0] &= !1;
                    let mut e2 = e1.clone();
                    for q in 0..k {
                        e2[q] = (e1[q] >> 1) | if q + 1 < k { e1[q + 1] << 63 } else { 0 };
                    }
                    exps.push(e1);
                    exps.push(e2);
                    for e in exps {
                        let mine = idx % nparts == part;
                        idx += 1;
                        if !mine {
                            continue;
                        }
                        let zero_expected = {
                            let mut el = e.len();
                            while el > 1 && e[el - 1] == 0 {
                                el -= 1;
                            }
                            el > 1 || e[0] >= t as u64
                        };
                        st.bump(format!("Z zero_expected={} regime={:?}", zero_expected, classify(&n).0));
                        one_case(&mut st, &mut refm, &mut r, &md, &n, 16, b, 7, &e, 0, cx);
                    }
                }
            }
        }
    }
    st
}

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let mode = args.get(1).map(|s| s.as_str()).unwrap_or("selftest").to_string();
    let seed: u64 = args.get(2).map(|s| s.parse().unwrap()).unwrap_or(1);
    let count: usize = args.get(3).map(|s| s.parse().unwrap()).unwrap_or(1000);
    let threads: usize = args.get(4).map(|s| s.parse().unwrap()).unwrap_or(1).clamp(1, 2);
    let pyfile = args.get(5).map(|p| Mutex::new(std::fs::File::create(p).unwrap()));
    let py_rate: f64 = args.get(6).map(|s| s.parse().unwrap()).unwrap_or(0.0);
    let corrupt = mode == "selftest";
    let cx = Ctx { py: pyfile.as_ref(), py_rate, corrupt };
    let t0 = Instant::now();
    let mut total = Stats::default();
    std::thread::scope(|s| {
        let mut hs = Vec::new();
        for t in 0..threads {
            let cx = &cx;
            let mode = mode.clone();
            hs.push(s.spawn(move || {
                let sd = seed.wrapping_mul(0x1000_0000_0000_0001).wrapping_add(t as u64 * 7919);
                match mode.as_str() {
                    "main" | "large" => run_random(sd, count / threads, &mode, cx),
                    "selftest" => run_random(sd, count / threads, "main", cx),
                    "bound" => run_bound(seed, t, threads, cx),
                    "huge" => run_fixed(
                        seed,
                        &[1024, 2048],
                        &[0, 4, 10, 2],
                        &[(2, 1), (u64::MAX, 5), (0, 6)],
                        &[192, 640],
                        false,
                        t,
                        threads,
                        cx,
                    ),
                    "full512" => run_fixed(seed, &[512], &[0, 4, 11], &[(2, 1), (0, 6)], &[], true, t, threads, cx),
                    "zero" => run_zero(seed, t, threads, cx),
                    // exponents 2 to 3 times as long as the modulus, all shapes, around the boundaries
                    "longexp" => {
                        let mut st = Stats::default();
                        for &k in &[16usize, 17, 18, 28, 29, 59, 60, 64] {
                            let s = run_fixed(seed ^ (k as u64 * 1_000_003), &[k], &(0..NSHAPES).collect::<Vec<u32>>(), &[(2, 1), (3, 2), (u64::MAX, 5), (0, 6)], &[64 * 2 * k + 17, 64 * 3 * k - 5], false, t, threads, cx);
                            st.merge(s);
                        }
                        st
                    }
                    _ => panic!("unknown mode"),
                }
            }));
        }
        for h in hs {
            total.merge(h.join().unwrap());
        }
    });
    println!("mode={} seed={} threads={} cases={} fails={} noncanonical={} exponent_bits_total={} wall={:.1}s cpu_ours={:.1}s cpu_ref={:.1}s",
        mode, seed, threads, total.cases, total.fails, total.noncanon, total.ebits, t0.elapsed().as_secs_f64(), total.t_ours, total.t_ref);
    for (k, v) in &total.count {
        println!("  {:<40} {}", k, v);
    }
    if corrupt {
        println!("SELFTEST: corrupted results were {} (expected about half of {})", if total.fails > 0 { "DETECTED" } else { "NOT DETECTED" }, total.cases);
        std::process::exit(if total.fails > 0 { 0 } else { 1 });
    }
    std::process::exit(if total.fails == 0 { 0 } else { 1 });
}
