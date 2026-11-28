//! Usage: r3check VECTORS.txt [...]   Prints one line per failing record and a summary; exit code 1 on any failure.
use neon_kernel::{Modulus, MontScratch};
use std::io::{BufRead, BufReader};

fn limbs(hex: &str, k: usize) -> Vec<u64> {
    let mut v = vec![0u64; k];
    let b = hex.as_bytes();
    let mut i = 0;
    let mut end = b.len();
    while end > 0 {
        let start = end.saturating_sub(16);
        assert!(i < k, "value longer than {k} limbs");
        v[i] = u64::from_str_radix(std::str::from_utf8(&b[start..end]).unwrap(), 16).unwrap();
        i += 1;
        end = start;
    }
    v
}

fn exp(hex: &str, pad: bool) -> Vec<u64> {
    let k = hex.len().div_ceil(16).max(1);
    let mut v = limbs(hex, k);
    if pad {
        v.push(0); // leading zero limbs are allowed by the contract
    }
    v
}

#[cfg(feature = "fallback")]
mod api_pow {
    use super::*;
    pub fn pow_limb_multi<const S: usize>(m: &Modulus, bases: &[u64; S], e: &[u64], outs: &mut [&mut [u64]; S]) {
        for (b, o) in bases.iter().zip(outs.iter_mut()) {
            m.pow_limb(*b, e, o);
        }
    }
    pub fn pow_wide_multi<const S: usize>(m: &Modulus, bases: &[&[u64]; S], e: &[u64], outs: &mut [&mut [u64]; S]) {
        for (b, o) in bases.iter().zip(outs.iter_mut()) {
            m.pow_wide(b, e, o);
        }
    }
}

#[cfg(any(feature = "fallback", feature = "p1"))]
mod api_ladder {
    use super::*;
    pub fn lucas_v_q1(m: &Modulus, p: &[u64], e: &[u64], v: &mut [u64], v1: &mut [u64], s: &mut MontScratch) {
        let mut two = vec![0; m.limbs()];
        m.mont_double(m.mont_one(), &mut two);
        v.copy_from_slice(&two);
        v1.copy_from_slice(p);
        let bits = e.iter().rposition(|&x| x != 0).map_or(0, |i| 64 * i + 64 - e[i].leading_zeros() as usize);
        for i in (0..bits).rev() {
            let (sq, pr) = if e[i / 64] >> (i % 64) & 1 == 0 { (&mut *v, &mut *v1) } else { (&mut *v1, &mut *v) };
            m.mont_mul_assign(pr, sq, s);
            m.mont_sqr_in_place(sq, s);
            m.mont_sub_assign(pr, p);
            m.mont_sub_assign(sq, &two);
        }
    }
    pub fn bpsw_core(m: &Modulus, f: &[u64], p: &[u64], e: &[u64], o: &mut [u64], v: &mut [u64], v1: &mut [u64], s: &mut MontScratch) {
        m.pow_limb(2, f, o);
        lucas_v_q1(m, p, e, v, v1, s);
    }
}

#[cfg(not(feature = "fallback"))]
mod api_pow {
    use super::*;
    pub fn pow_limb_multi<const S: usize>(m: &Modulus, bases: &[u64; S], e: &[u64], outs: &mut [&mut [u64]; S]) {
        m.pow_limb_multi(bases, e, outs)
    }
    pub fn pow_wide_multi<const S: usize>(m: &Modulus, bases: &[&[u64]; S], e: &[u64], outs: &mut [&mut [u64]; S]) {
        m.pow_wide_multi(bases, e, outs)
    }
}

#[cfg(not(any(feature = "fallback", feature = "p1")))]
mod api_ladder {
    use super::*;
    pub fn lucas_v_q1(m: &Modulus, p: &[u64], e: &[u64], v: &mut [u64], v1: &mut [u64], s: &mut MontScratch) {
        m.lucas_v_q1(p, e, v, v1, s)
    }
    pub fn bpsw_core(m: &Modulus, f: &[u64], p: &[u64], e: &[u64], o: &mut [u64], v: &mut [u64], v1: &mut [u64], s: &mut MontScratch) {
        m.bpsw_core(f, p, e, o, v, v1, s)
    }
}

fn run_limb<const S: usize>(m: &Modulus, bases: &[u64], e: &[u64], want: &[Vec<u64>]) -> bool {
    let k = m.limbs();
    let b: [u64; S] = bases.try_into().unwrap();
    let mut outs = vec![vec![0xdead_beef_dead_beefu64; k]; S];
    {
        let mut refs: [&mut [u64]; S] = outs.iter_mut().map(|v| v.as_mut_slice()).collect::<Vec<_>>().try_into().ok().unwrap();
        api_pow::pow_limb_multi::<S>(m, &b, e, &mut refs);
    }
    outs.iter().zip(want).all(|(a, b)| a == b)
}

fn run_wide<const S: usize>(m: &Modulus, bases: &[Vec<u64>], e: &[u64], want: &[Vec<u64>]) -> bool {
    let k = m.limbs();
    let b: [&[u64]; S] = bases.iter().map(|v| v.as_slice()).collect::<Vec<_>>().try_into().ok().unwrap();
    let mut outs = vec![vec![0xdead_beef_dead_beefu64; k]; S];
    {
        let mut refs: [&mut [u64]; S] = outs.iter_mut().map(|v| v.as_mut_slice()).collect::<Vec<_>>().try_into().ok().unwrap();
        api_pow::pow_wide_multi::<S>(m, &b, e, &mut refs);
    }
    outs.iter().zip(want).all(|(a, b)| a == b)
}

/// mont_sqr_multi and mont_mul_multi against the kernel's own single-stream functions, on the residues of a W record.
#[cfg(not(feature = "fallback"))]
fn run_mont<const S: usize>(m: &Modulus, xs: &[Vec<u64>], ys: &[Vec<u64>]) -> bool {
    let k = m.limbs();
    let mut scr = m.new_scratch();
    let (mut xm, mut ym) = (vec![vec![0u64; k]; S], vec![vec![0u64; k]; S]);
    for s in 0..S {
        m.to_mont(&xs[s], &mut xm[s], &mut scr);
        m.to_mont(&ys[s], &mut ym[s], &mut scr);
    }
    let (mut want_sq, mut want_mul) = (xm.clone(), xm.clone());
    for s in 0..S {
        m.mont_sqr_in_place(&mut want_sq[s], &mut scr);
        m.mont_mul_assign(&mut want_mul[s], &ym[s], &mut scr);
    }
    let (mut got_sq, mut got_mul) = (xm.clone(), xm.clone());
    {
        let mut r: [&mut [u64]; S] = got_sq.iter_mut().map(|v| v.as_mut_slice()).collect::<Vec<_>>().try_into().ok().unwrap();
        m.mont_sqr_multi::<S>(&mut r, &mut scr);
    }
    {
        let mut r: [&mut [u64]; S] = got_mul.iter_mut().map(|v| v.as_mut_slice()).collect::<Vec<_>>().try_into().ok().unwrap();
        let y: [&[u64]; S] = ym.iter().map(|v| v.as_slice()).collect::<Vec<_>>().try_into().ok().unwrap();
        m.mont_mul_multi::<S>(&mut r, &y, &mut scr);
    }
    got_sq == want_sq && got_mul == want_mul
}
#[cfg(feature = "fallback")]
fn run_mont<const S: usize>(_m: &Modulus, _xs: &[Vec<u64>], _ys: &[Vec<u64>]) -> bool {
    true
}

macro_rules! by_s {
    ($s:expr, $f:ident, $($a:expr),*) => {
        match $s { 1 => $f::<1>($($a),*), 2 => $f::<2>($($a),*), 3 => $f::<3>($($a),*), 4 => $f::<4>($($a),*),
                   5 => $f::<5>($($a),*), 6 => $f::<6>($($a),*), 7 => $f::<7>($($a),*), 8 => $f::<8>($($a),*),
                   _ => panic!("S out of range") }
    };
}

fn main() {
    let files: Vec<String> = std::env::args().skip(1).collect();
    assert!(!files.is_empty(), "usage: r3check VECTORS.txt [...]");
    let (mut total, mut bad) = (0u64, 0u64);
    let mut per_kind = std::collections::BTreeMap::<(String, usize), (u64, u64)>::new();
    for file in &files {
        let rd = BufReader::new(std::fs::File::open(file).expect("open vectors"));
        for (lineno, line) in rd.lines().enumerate() {
            let line = line.unwrap();
            let t: Vec<&str> = line.split_whitespace().collect();
            if t.is_empty() {
                continue;
            }
            let kind = t[0];
            let k: usize = t[1].parse().unwrap();
            let n = limbs(t[2], k);
            let m = Modulus::new(&n);
            let mut scratch = m.new_scratch();
            let pad = lineno % 3 == 1;
            let ok = match kind {
                "L" | "W" => {
                    let e = exp(t[3], pad);
                    let s: usize = t[4].parse().unwrap();
                    let want: Vec<Vec<u64>> = t[5 + s..5 + 2 * s].iter().map(|h| limbs(h, k)).collect();
                    if kind == "L" {
                        let bases: Vec<u64> = t[5..5 + s].iter().map(|h| u64::from_str_radix(h, 16).unwrap()).collect();
                        by_s!(s, run_limb, &m, &bases, &e, &want)
                    } else {
                        let bases: Vec<Vec<u64>> = t[5..5 + s].iter().map(|h| limbs(h, k)).collect();
                        let a = by_s!(s, run_wide, &m, &bases, &e, &want);
                        let b = by_s!(s, run_mont, &m, &bases, &want);
                        if !b {
                            println!("FAIL {file}:{} mont_sqr_multi/mont_mul_multi disagree with the single-stream functions, k {k} S {s}", lineno + 1);
                        }
                        a && b
                    }
                }
                "U" | "B" => {
                    let (f, p_hex, e_hex, rest) = if kind == "U" { (None, t[4], t[3], &t[5..]) } else { (Some(exp(t[3], pad)), t[4], t[5], &t[6..]) };
                    let e = exp(e_hex, pad);
                    let p_plain = limbs(p_hex, k);
                    let mut p = vec![0; k];
                    m.to_mont(&p_plain, &mut p, &mut scratch);
                    let (mut v, mut v1, mut pow2) = (vec![1u64; k], vec![2u64; k], vec![3u64; k]);
                    let mut want = rest.iter().map(|h| limbs(h, k));
                    let mut ok = true;
                    if let Some(f) = f {
                        api_ladder::bpsw_core(&m, &f, &p, &e, &mut pow2, &mut v, &mut v1, &mut scratch);
                        ok &= pow2 == want.next().unwrap();
                    } else {
                        api_ladder::lucas_v_q1(&m, &p, &e, &mut v, &mut v1, &mut scratch);
                    }
                    let (mut a, mut b) = (vec![0; k], vec![0; k]);
                    m.from_mont(&v, &mut a, &mut scratch);
                    m.from_mont(&v1, &mut b, &mut scratch);
                    ok & (a == want.next().unwrap()) & (b == want.next().unwrap())
                }
                _ => panic!("unknown record kind {kind}"),
            };
            total += 1;
            let cell = per_kind.entry((kind.to_string(), k)).or_default();
            cell.0 += 1;
            if !ok {
                bad += 1;
                cell.1 += 1;
                println!("FAIL {file}:{} kind {kind} k {k} N {}...", lineno + 1, &t[2][..t[2].len().min(24)]);
            }
        }
    }
    for ((kind, k), (n, b)) in &per_kind {
        if *b > 0 {
            println!("kind {kind} k {k}: {b} of {n} failed");
        }
    }
    println!("records {total}, failures {bad}");
    std::process::exit(if bad == 0 { 0 } else { 1 });
}
