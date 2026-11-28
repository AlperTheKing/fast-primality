//! White-box tests of the kernel through the review hooks of `../crate_hooks`
//! (the hooks only forward to the private functions; the code under test is unchanged).
//!
//! usage: harness_wb MODE SEED COUNT [OUT]
//!   newdump : dump Modulus::new state for COUNT moduli (k = 2..=600, 1024, 2048) -> OUT (text, for py/check_newdump.py)
//!   kara    : COUNT inputs per size for each k in {18,..,28} -> binary stream on stdout (py/check_kara.py)
//!   karagmp : COUNT inputs per size, sqr_kara and sqr_fast (H = 9..14) against __gmpn_sqr
//!   mul1    : COUNT adversarial mul1_recip_noncanon / mul1_recip_canon calls, mpz oracle; sample -> OUT
//!   ladders : COUNT ladder calls at sizes the dispatcher routes elsewhere, against mpz_powm mod M
//!   layout  : alloc_aligned_pair layout checks
#[path = "../common.rs"]
mod common;
use common::*;
use neon_kernel::gmp::{__gmpn_sqr, mp_size_t};
use neon_kernel::review_hooks as hk;
use neon_kernel::Modulus;
use std::collections::BTreeMap;
use std::io::{BufWriter, Write};

fn pick_k_newdump(r: &mut Rng) -> usize {
    match r.below(20) {
        0..=3 => r.range(2, 16) as usize,
        4..=13 => r.range(17, 130) as usize,
        14 => [16usize, 17, 59, 60, 61, 64][r.idx(6)],
        15..=18 => r.range(131, 600) as usize,
        _ => {
            if r.chance(0.1) {
                [1024usize, 2048][r.idx(2)]
            } else {
                r.range(60, 70) as usize
            }
        }
    }
}

fn newdump(seed: u64, count: usize, out: &str) {
    let mut r = Rng::new(seed);
    let mut f = BufWriter::new(std::fs::File::create(out).unwrap());
    for i in 0..count {
        let k = pick_k_newdump(&mut r);
        let shape = r.below(NSHAPES as u64) as u32;
        let n = gen_modulus(&mut r, k, shape);
        let md = Modulus::new(&n);
        assert_eq!(md.limbs(), k);
        let d = md.review_dump();
        writeln!(
            f,
            "M {} {} {} {} {} {} {:x},{:x},{:x},{:x} {} {} {:x} {:x}",
            k,
            shape,
            hex(&d.n),
            hex(&d.m),
            d.scaled as u8,
            d.shift1 as u8,
            d.inv4[0],
            d.inv4[1],
            d.inv4[2],
            d.inv4[3],
            if d.ip.is_empty() { "-".to_string() } else { format!("{}:{}", d.ip.len(), hex(&d.ip)) },
            format!("{}:{}", d.r_mod_m.len(), hex(&d.r_mod_m)),
            d.d1,
            d.v1
        )
        .unwrap();
        if i % 4 == 0 {
            // neg_modinv_4 directly on 1..=6-limb odd values (2 and 3 limbs are zero-padded)
            let len = 1 + r.idx(6);
            let mut m = rand_limbs(&mut r, len);
            m[0] |= 1;
            let inv = neon_kernel::review_neg_modinv_4(&m);
            writeln!(f, "I {} {} {:x},{:x},{:x},{:x}", len, hex(&m), inv[0], inv[1], inv[2], inv[3]).unwrap();
        }
    }
}

fn kara_input(r: &mut Rng, n: usize) -> (Vec<u64>, usize) {
    let h = n / 2;
    let rnd = |r: &mut Rng, l: usize| -> Vec<u64> { (0..l).map(|_| r.next()).collect() };
    let cls = r.idx(14);
    let (lo, hi): (Vec<u64>, Vec<u64>) = match cls {
        0 => (rnd(r, h), rnd(r, h)),
        1 => (vec![u64::MAX; h], rnd(r, h)),
        2 => (rnd(r, h), vec![u64::MAX; h]),
        3 => (vec![u64::MAX; h], vec![u64::MAX; h]),
        4 => (vec![0; h], rnd(r, h)),
        5 => (rnd(r, h), vec![0; h]),
        6 => (vec![0; h], vec![0; h]),
        7 => {
            let a = rand_limbs(r, h);
            (a.clone(), a)
        }
        8 | 9 => {
            // differ by one (with carry/borrow chains)
            let mut a = rand_limbs(r, h);
            if r.chance(0.3) {
                let j = r.idx(h);
                for x in a.iter_mut().take(j) {
                    *x = u64::MAX;
                }
            }
            let mut b = a.clone();
            // b = a + 1 (mod B^h); if a was all ones, b = 0
            for x in b.iter_mut() {
                let (s, o) = x.overflowing_add(1);
                *x = s;
                if !o {
                    break;
                }
            }
            if cls == 8 { (a, b) } else { (b, a) }
        }
        10 => {
            // differ only in the top limb or only in the bottom limb
            let a = rand_limbs(r, h);
            let mut b = a.clone();
            let j = if r.chance(0.5) { h - 1 } else { 0 };
            b[j] = r.limb_edge();
            if r.chance(0.5) { (a, b) } else { (b, a) }
        }
        11 => (vec![u64::MAX; h], vec![0; h]),
        12 => (vec![0; h], vec![u64::MAX; h]),
        _ => (rand_limbs(r, h), rand_limbs(r, h)),
    };
    let mut x = lo;
    x.extend_from_slice(&hi);
    (x, cls)
}

fn kara_stream(seed: u64, count: usize) {
    let mut r = Rng::new(seed);
    let stdout = std::io::stdout();
    let mut w = BufWriter::with_capacity(1 << 22, stdout.lock());
    let mut buf = Vec::with_capacity(1 << 16);
    for &n in &[18usize, 20, 22, 24, 26, 28] {
        w.write_all(&(n as u32).to_le_bytes()).unwrap();
        w.write_all(&(count as u64).to_le_bytes()).unwrap();
        let mut t = vec![0u64; 2 * n];
        for _ in 0..count {
            let (x, _cls) = kara_input(&mut r, n);
            t.iter_mut().for_each(|v| *v = 0xA5A5_A5A5_A5A5_A5A5); // poison: every limb must be written
            hk::sqr_kara(&x, &mut t);
            buf.clear();
            for &v in x.iter().chain(t.iter()) {
                buf.extend_from_slice(&v.to_le_bytes());
            }
            w.write_all(&buf).unwrap();
        }
    }
    w.flush().unwrap();
}

fn karagmp(seed: u64, count: usize) {
    let mut r = Rng::new(seed);
    let mut fails = 0u64;
    let mut per: BTreeMap<String, u64> = BTreeMap::new();
    for &n in &[18usize, 20, 22, 24, 26, 28] {
        let mut t = vec![0u64; 2 * n];
        let mut g = vec![0u64; 2 * n];
        let h = n / 2;
        let mut tf = vec![0u64; n];
        let mut gf = vec![0u64; n];
        for _ in 0..count {
            let (x, cls) = kara_input(&mut r, n);
            t.iter_mut().for_each(|v| *v = 0xA5A5_A5A5_A5A5_A5A5);
            hk::sqr_kara(&x, &mut t);
            unsafe { __gmpn_sqr(g.as_mut_ptr(), x.as_ptr(), n as mp_size_t) };
            if t != g {
                fails += 1;
                if fails < 10 {
                    eprintln!("KARA FAIL n={} cls={} x={}", n, cls, hex(&x));
                }
            }
            // the leaf squaring sqr_fast::<H> on its own
            let xl = &x[..h];
            hk::sqr_fast_any(xl, &mut tf);
            unsafe { __gmpn_sqr(gf.as_mut_ptr(), xl.as_ptr(), h as mp_size_t) };
            if tf != gf {
                fails += 1;
                if fails < 10 {
                    eprintln!("SQR_FAST FAIL h={} x={}", h, hex(xl));
                }
            }
            *per.entry(format!("n={} cls={:02}", n, cls)).or_insert(0) += 1;
        }
    }
    println!("karagmp seed={} per_size={} fails={}", seed, count, fails);
    for (k, v) in per {
        println!("  {} {}", k, v);
    }
    std::process::exit(if fails == 0 { 0 } else { 1 });
}

/// Restatement of the kernel's quotient estimate, for coverage statistics only.
fn est_q(u1: u64, u0: u64, d1: u64, v1: u64) -> u64 {
    if d1 == 0 {
        u1
    } else {
        let u10 = ((u1 as u128) << 64) | u0 as u128;
        ((((u1 as u128) * (v1 as u128)).wrapping_add(u10)) >> 64) as u64
    }
}

fn mpz_from(l: &[u64]) -> Mpz {
    let mut z = Mpz::new();
    z.set_limbs(l);
    z
}

/// x * b - r divisible by m ?
fn congruent(x: &[u64], b: u64, r: &[u64], m: &[u64]) -> bool {
    let zx = mpz_from(x);
    let zr = mpz_from(r);
    let zm = mpz_from(m);
    let mut p = Mpz::new();
    unsafe {
        __gmpz_mul_ui(p.p(), zx.c(), b);
        __gmpz_sub(p.p(), p.c(), zr.c());
        __gmpz_divisible_p(p.c(), zm.c()) != 0
    }
}

fn mul1(seed: u64, count: usize, out: &str) {
    let mut r = Rng::new(seed);
    let mut f = BufWriter::new(std::fs::File::create(out).unwrap());
    let mut st: BTreeMap<String, u64> = BTreeMap::new();
    let mut bump = |s: String| *st.entry(s).or_insert(0) += 1;
    let mut fails = 0u64;
    let mut max_corr_nc = 0u64;
    let mut max_corr_c = 0u64;
    let mut done = 0usize;
    while done < count {
        let k = match r.below(4) {
            0 => r.range(17, 32) as usize,
            1 => r.range(33, 130) as usize,
            2 => [17usize, 18, 28, 29, 59, 60, 64, 128, 512][r.idx(9)],
            _ => r.range(2, 600) as usize,
        };
        let shape = r.below(NSHAPES as u64) as u32;
        let n = gen_modulus(&mut r, k, shape);
        let md = Modulus::new(&n);
        let d = md.review_dump();
        let m = d.m.clone();
        let m_hi = m[k - 1];
        let zm = mpz_from(&m);
        for _ in 0..16 {
            // ---- x: non-canonical candidates below B^k
            let pick = r.below(16);
            let x: Vec<u64> = {
                let mut v = match pick {
                    0 => vec![u64::MAX; k],
                    1 => {
                        let mut v = vec![u64::MAX; k];
                        v[0] = u64::MAX - 1;
                        v
                    }
                    2..=7 => {
                        // j*M + delta for j in 0..=3, delta in {-1, 0, 1}
                        let j = r.below(4);
                        let mut z = Mpz::new();
                        unsafe { __gmpz_mul_ui(z.p(), zm.c(), j) };
                        let delta = r.below(3) as i64 - 1;
                        let mut one = Mpz::new();
                        one.set_u64(1);
                        unsafe {
                            if delta == 1 {
                                __gmpz_add(z.p(), z.c(), one.c());
                            } else if delta == -1 && (j > 0) {
                                __gmpz_sub(z.p(), z.c(), one.c());
                            }
                        }
                        let bits = unsafe { __gmpz_sizeinbase(z.c(), 2) };
                        if bits > 64 * k { vec![u64::MAX; k] } else { z.to_limbs(k) }
                    }
                    8 => {
                        // top limb equal to m_hi, m_hi + 1, all ones
                        let mut v: Vec<u64> = (0..k).map(|_| r.next()).collect();
                        v[k - 1] = [m_hi, m_hi.wrapping_add(1), u64::MAX, m_hi.wrapping_sub(1)][r.idx(4)];
                        v
                    }
                    9 => vec![0; k],
                    10 => {
                        let mut v = vec![0; k];
                        v[0] = 1;
                        v
                    }
                    _ => rand_limbs(&mut r, k),
                };
                v.truncate(k);
                v
            };
            let b = match r.below(12) {
                0 => u64::MAX,
                1 => u64::MAX - 1,
                2 => 1 << 63,
                3 => (1 << 63) + 1,
                4 => (1 << 63) - 1,
                5 => [1u64, 2, 3, 1 << 32][r.idx(4)],
                // with x = B^k - 1, top = b - 1: b = d1, d1 + 1 put top exactly at d1 - 1, d1
                6 => [d.d1.wrapping_sub(1), d.d1, d.d1.wrapping_add(1), d.d1.wrapping_add(2)][r.idx(4)].max(2),
                7 => [m_hi, m_hi.wrapping_add(1), m_hi.wrapping_add(2)][r.idx(3)].max(2),
                _ => r.next() | if r.chance(0.5) { 1 << 63 } else { 0 },
            };
            // ---- statistics: would the pre-subtraction / estimate branches be taken?
            if !d.shift1 {
                let p = mul_small(&x, b);
                let top = p[k];
                let presub = d.d1 != 0 && top >= d.d1;
                bump(format!("nc !shift1 presub={} d1zero={}", presub, d.d1 == 0));
                if d.d1 != 0 && (top == d.d1 || top == d.d1 - 1) {
                    bump(format!("nc !shift1 top == d1{}", if top == d.d1 { "" } else { "-1" }));
                }
            } else {
                bump(format!("nc shift1 x>=M:{} d1zero={}", cmp_limbs(&x, &m) != std::cmp::Ordering::Less, d.d1 == 0));
            }
            // ---- noncanonical routine, exact-size buffers
            let mut dst = vec![0x5A5A_5A5A_5A5A_5A5Au64; k + 1];
            let mut src = x.clone();
            unsafe { hk::mul1_noncanon(d.shift1, dst.as_mut_ptr(), src.as_mut_ptr(), m.as_ptr(), k, d.d1, d.v1, b) };
            let res = &dst[..k];
            let ok = congruent(&x, b, res, &m);
            let src_ok = congruent(&x, 1, &src, &m);
            // how far above canonical the (allowed non-canonical) result is: floor(res / M)
            let excess = {
                let zres = mpz_from(res);
                let mut q = Mpz::new();
                unsafe { __gmpz_tdiv_q(q.p(), zres.c(), zm.c()) };
                unsafe { __gmpz_get_ui(q.c()) as u64 }
            };
            max_corr_nc = max_corr_nc.max(excess);
            bump(format!("nc result excess {}*M", excess));
            if !ok || !src_ok {
                fails += 1;
                if fails < 10 {
                    eprintln!("MUL1 NONCANON FAIL k={} shift1={} d1={:#x} M={} x={} b={:#x} res={} src_ok={}", k, d.shift1, d.d1, hex(&m), hex(&x), b, hex(res), src_ok);
                }
            }
            if r.chance(0.02) {
                writeln!(f, "NC {} {} {:#x} {}", hex(&m), hex(&x), b, hex(res)).unwrap();
            }
            // ---- canonical routine: x < M
            let xc: Vec<u64> = {
                let mut zx = mpz_from(&x);
                let mut zc = Mpz::new();
                unsafe { __gmpz_tdiv_r(zc.p(), zx.p(), zm.c()) };
                let _ = &mut zx;
                if r.chance(0.15) {
                    // M - 1
                    let mut one = Mpz::new();
                    one.set_u64(1);
                    let mut t = Mpz::new();
                    unsafe { __gmpz_sub(t.p(), zm.c(), one.c()) };
                    t.to_limbs(k)
                } else {
                    zc.to_limbs(k)
                }
            };
            let mut xx = xc.clone();
            let mut t = vec![0x5A5A_5A5A_5A5A_5A5Au64; k];
            unsafe { hk::mul1_canon(d.shift1, xx.as_mut_ptr(), t.as_mut_ptr(), m.as_ptr(), k, d.d1, d.v1, b) };
            let okc = congruent(&xc, b, &xx, &m) && cmp_limbs(&xx, &m) == std::cmp::Ordering::Less;
            // estimate statistics for the canonical routine
            {
                let p = mul_small(&xc, b);
                let (u1, u0) = if !d.shift1 { (p[k], p[k - 1]) } else { ((p[k] << 1) | (p[k - 1] >> 63), (p[k - 1] << 1) | (p[k - 2] >> 63)) };
                let q = est_q(u1, u0, d.d1, d.v1);
                // true quotient floor(P / M) via mpz; shortfall = floor(P/M) - q must be >= 0
                let zp = mpz_from(&p);
                let mut zq = Mpz::new();
                unsafe { __gmpz_tdiv_q(zq.p(), zp.c(), zm.c()) };
                let true_q = unsafe { __gmpz_get_ui(zq.c()) as u64 };
                let qfits = unsafe { __gmpz_sizeinbase(zq.c(), 2) } <= 64;
                let cnt = if !qfits || true_q < q {
                    fails += 1;
                    eprintln!("ESTIMATE TOO LARGE (q > floor(P/M)) k={} M={} x={} b={:#x} q={:#x}", k, hex(&m), hex(&xc), b, q);
                    0
                } else {
                    true_q - q
                };
                max_corr_c = max_corr_c.max(cnt);
                bump(format!("c estimate short by {} (shift1={})", cnt, d.shift1));
            }
            if !okc {
                fails += 1;
                if fails < 10 {
                    eprintln!("MUL1 CANON FAIL k={} shift1={} d1={:#x} M={} x={} b={:#x} res={}", k, d.shift1, d.d1, hex(&m), hex(&xc), b, hex(&xx));
                }
            }
            if r.chance(0.02) {
                writeln!(f, "C {} {} {:#x} {}", hex(&m), hex(&xc), b, hex(&xx)).unwrap();
            }
            done += 1;
        }
    }
    f.flush().unwrap();
    drop(f);
    println!("mul1 seed={} calls={} (each: noncanon + canon) fails={} max_excess_noncanon={}M max_estimate_shortfall_canon={}", seed, done, fails, max_corr_nc, max_corr_c);
    for (k, v) in st {
        println!("  {:<45} {}", k, v);
    }
    std::process::exit(if fails == 0 { 0 } else { 1 });
}

/// +M^{-1} mod B^k via mpz (for running the redc_n ladders below their threshold).
fn pos_inverse(m: &[u64]) -> Vec<u64> {
    let k = m.len();
    let zm = mpz_from(m);
    let mut one = Mpz::new();
    one.set_u64(1);
    let mut bk = Mpz::new();
    unsafe { __gmpz_mul_2exp(bk.p(), one.c(), (64 * k) as std::ffi::c_ulong) };
    let mut inv = Mpz::new();
    let ok = unsafe { __gmpz_invert(inv.p(), zm.c(), bk.c()) };
    assert!(ok != 0);
    inv.to_limbs(k)
}

fn ladders(seed: u64, count: usize) {
    let mut r = Rng::new(seed);
    let mut refm = Ref::new();
    let mut st: BTreeMap<String, u64> = BTreeMap::new();
    let mut fails = 0u64;
    for _ in 0..count {
        let which = r.below(5) as u32;
        let k = match which {
            4 => [18usize, 20, 22, 24, 26, 28][r.idx(6)],
            _ => {
                if r.chance(0.5) {
                    r.range(17, 59) as usize
                } else {
                    r.range(60, 130) as usize
                }
            }
        };
        let shape = r.below(NSHAPES as u64) as u32;
        let n = gen_modulus(&mut r, k, shape);
        let md = Modulus::new(&n);
        let d = md.review_dump();
        let ip = if d.ip.is_empty() { pos_inverse(&d.m) } else { d.ip.clone() };
        if !d.ip.is_empty() {
            assert_eq!(ip, pos_inverse(&d.m), "binvert ip differs from mpz_invert");
        }
        let b = match which {
            2 | 3 => {
                if r.chance(0.5) {
                    [2u64, 3, 5, 17, 18, 565, 566, WIN_MAX][r.idx(8)]
                } else {
                    r.range(2, WIN_MAX)
                }
            }
            _ => {
                if r.chance(0.3) {
                    [2u64, 3, 17, WIN_MAX, u64::MAX, 1 << 63][r.idx(6)]
                } else {
                    r.next() | 2
                }
            }
        };
        let (e, _) = gen_exp(&mut r, &n, 0.02);
        let mut el = e.len();
        while el > 0 && e[el - 1] == 0 {
            el -= 1;
        }
        if el == 0 || (el == 1 && e[0] == 1) {
            continue; // the ladders are only called for e >= 2
        }
        let e = &e[..el];
        let mut out = vec![0xDEAD_BEEF_DEAD_BEEFu64; k];
        hk::ladder(which, d.shift1, &d.m, &d.r_mod_m, [d.inv4[0], d.inv4[1]], &ip, d.d1, d.v1, b, e, &mut out);
        let want = refm.powm(b, e, &d.m);
        let name = ["redc2_bin", "redcn_bin", "win_redc2", "win_redcn", "kara_bin"][which as usize];
        let inrange = match which {
            0 => k < 60,
            1 => k >= 60,
            2 => k < 60,
            3 => k >= 60,
            _ => true,
        };
        *st.entry(format!("{} {} shift1={}", name, if inrange { "dispatched-size" } else { "other-size" }, d.shift1)).or_insert(0) += 1;
        if out != want {
            fails += 1;
            if fails < 10 {
                eprintln!("LADDER FAIL {} k={} M={} b={:#x} e={} got={} want={}", name, k, hex(&d.m), b, hex(e), hex(&out), hex(&want));
            }
        }
    }
    println!("ladders seed={} count={} fails={}", seed, count, fails);
    for (k, v) in st {
        println!("  {:<45} {}", k, v);
    }
    std::process::exit(if fails == 0 { 0 } else { 1 });
}

fn layout() {
    let mut bad = 0;
    for k in 17..=2100usize {
        for (first, second) in [(2 * k + 2, 2 * k + 2), (k, 2 * k + 2)] {
            let (addr, total, stride, align) = hk::alloc_pair_layout(first, second);
            let ok = addr % 128 == 0 && align == 128 && stride >= first && total - stride >= second && (stride / 16) % 2 == 1 && stride % 16 == 0;
            if !ok {
                bad += 1;
                eprintln!("LAYOUT BAD k={} first={} second={} addr={:#x} total={} stride={}", k, first, second, addr, total, stride);
            }
        }
    }
    println!("layout: k = 17..=2100, both pairs: bad = {}", bad);
}

/// Shows whether debug assertions and overflow checks are compiled into the KERNEL crate:
/// (1) neg_modinv_4 on an even value trips `debug_assert!(a & 1 == 1)` in modinv_u64;
/// (2) mul1_recip_noncanon with a deliberately inconsistent reciprocal v1 = u64::MAX makes
///     `top * v1 + u10` exceed u128 (only reachable with invalid input).
fn probe() {
    std::panic::set_hook(Box::new(|_| {}));
    let r1 = std::panic::catch_unwind(|| neon_kernel::review_neg_modinv_4(&[2u64, 0]));
    println!("probe 1 (debug_assert in kernel): {}", if r1.is_err() { "PANICKED -> debug assertions ON" } else { "no panic -> debug assertions OFF" });
    if !cfg!(debug_assertions) {
        println!("probe 2 skipped (release build: the invalid input would wrap and loop ~2^64 times)");
        return;
    }
    // d1 = u64::MAX (inconsistent with M = 2^(64k-1)+1), v1 = u64::MAX: top = 2^64-2 < d1, so no
    // pre-subtraction and top*(B+v1) ~ 2^129 overflows u128.
    let r2 = std::panic::catch_unwind(|| {
        let k = 17usize;
        let mut m = vec![0u64; k];
        m[k - 1] = 1 << 63;
        m[0] = 1;
        let mut src = vec![u64::MAX; k];
        let mut dst = vec![0u64; k + 1];
        unsafe { hk::mul1_noncanon(false, dst.as_mut_ptr(), src.as_mut_ptr(), m.as_ptr(), k, u64::MAX, u64::MAX, u64::MAX) };
        dst[0]
    });
    println!("probe 2 (u128 overflow in kernel): {}", if r2.is_err() { "PANICKED -> overflow checks ON" } else { "no panic -> overflow checks OFF (wrapped)" });
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let mode = a.get(1).map(|s| s.as_str()).unwrap_or("layout");
    let seed: u64 = a.get(2).map(|s| s.parse().unwrap()).unwrap_or(1);
    let count: usize = a.get(3).map(|s| s.parse().unwrap()).unwrap_or(1000);
    let out = a.get(4).cloned().unwrap_or_else(|| "/dev/null".into());
    match mode {
        "newdump" => newdump(seed, count, &out),
        "kara" => kara_stream(seed, count),
        "karagmp" => karagmp(seed, count),
        "mul1" => mul1(seed, count, &out),
        "ladders" => ladders(seed, count),
        "layout" => layout(),
        "probe" => probe(),
        _ => panic!("unknown mode"),
    }
}
