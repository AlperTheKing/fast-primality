//! One SQFT3 round. The long power and the startup power share one immutable modulus.
use crate::{Integer, Outcome, RoundTiming, Verdict, cpu, sampler};
use neon_kernel::{Modulus, MontScratch};

type Pair = (Vec<u64>, Vec<u64>);

struct Ring<'a> {
    n: &'a Integer,
    m: Modulus,
    c: i128,
}

impl<'a> Ring<'a> {
    fn new(n: &'a Integer, c: i128) -> Self {
        // The public frontend handles a word exactly. For round-level tests on
        // small rings, lift arithmetic to an odd multiple with two limbs and
        // project results back to n at every observation (including equality).
        let m = if let &[word] = n.limbs() {
            Modulus::new(&[word, word])
        } else {
            Modulus::new(n.limbs())
        };
        Self { n, m, c }
    }

    fn zero(&self) -> Pair {
        (vec![0; self.m.limbs()], vec![0; self.m.limbs()])
    }
    fn one(&self) -> Pair {
        (self.m.mont_one().to_vec(), vec![0; self.m.limbs()])
    }
    fn encode(&self, x: &Integer, scr: &mut MontScratch) -> Vec<u64> {
        let mut canon = vec![0; self.m.limbs()];
        canon[..x.limbs().len()].copy_from_slice(x.limbs());
        let mut out = vec![0; canon.len()];
        self.m.to_mont(&canon, &mut out, scr);
        out
    }
    fn decode(&self, x: &[u64], scr: &mut MontScratch) -> Integer {
        let mut canon = vec![0; self.m.limbs()];
        self.m.from_mont(x, &mut canon, scr);
        let v = Integer::from_limbs(&canon);
        if self.n.limbs().len() == 1 {
            Integer::from_u64(v.mod_word(self.n.limbs()[0]))
        } else {
            v
        }
    }
    fn eq(&self, a: &Pair, b: &Pair, scr: &mut MontScratch) -> bool {
        if self.n.limbs().len() == 1 {
            self.decode(&a.0, scr) == self.decode(&b.0, scr)
                && self.decode(&a.1, scr) == self.decode(&b.1, scr)
        } else {
            a == b
        }
    }
    fn sqr_into(&self, x: &Pair, out: &mut Pair, scr: &mut MontScratch) {
        self.m.sqr_quadratic_small_c(
            &x.0,
            &x.1,
            self.c.unsigned_abs() as u64,
            self.c < 0,
            &mut out.0,
            &mut out.1,
            scr,
        );
    }
    fn mul_into(&self, x: &Pair, y: &Pair, out: &mut Pair, scr: &mut MontScratch) {
        self.m.mul_quadratic_small_c(
            &x.0,
            &x.1,
            &y.0,
            &y.1,
            self.c.unsigned_abs() as u64,
            self.c < 0,
            &mut out.0,
            &mut out.1,
            scr,
        );
    }
    fn sqr(&self, x: &Pair, scr: &mut MontScratch) -> Pair {
        let mut out = self.zero();
        self.sqr_into(x, &mut out, scr);
        out
    }
    fn mul(&self, x: &Pair, y: &Pair, scr: &mut MontScratch) -> Pair {
        let mut out = self.zero();
        self.mul_into(x, y, &mut out, scr);
        out
    }
    fn conj(&self, x: &Pair) -> Pair {
        let mut out = x.clone();
        self.m.mont_neg_in_place(&mut out.1);
        out
    }
    fn norm(&self, x: &Pair, scr: &mut MontScratch) -> Pair {
        let mut out = self.zero();
        let mut t = vec![0; self.m.limbs()];
        self.m.mont_sqr(&x.0, &mut out.0, scr);
        self.m.mont_sqr(&x.1, &mut t, scr);
        self.m
            .mont_mul_u64_assign(&mut t, self.c.unsigned_abs() as u64, scr);
        if self.c < 0 {
            self.m.mont_add_assign(&mut out.0, &t);
        } else {
            self.m.mont_sub_assign(&mut out.0, &t);
        }
        out
    }
    fn small_pow(&self, x: &Pair, e: usize, scr: &mut MontScratch) -> Pair {
        if e == 0 {
            return self.one();
        }
        if e == 1 {
            return x.clone();
        }
        let half = self.small_pow(x, e / 2, scr);
        let square = self.sqr(&half, scr);
        if e.is_multiple_of(2) {
            square
        } else {
            self.mul(&square, x, scr)
        }
    }
    fn mul_power(&self, a: &Pair, z: &Pair, e: usize, scr: &mut MontScratch) -> Pair {
        if e == 0 {
            return a.clone();
        }
        let p = self.small_pow(z, e, scr);
        self.mul(a, &p, scr)
    }
    fn pow(&self, z: &Pair, e: &Integer, width: usize, scr: &mut MontScratch) -> Pair {
        let mut hi = e.bits();
        if hi == 0 {
            return self.one();
        }
        let width = width.min(hi);
        let z2 = self.sqr(z, scr);
        let count = 1 << (width - 1);
        let mut odd = Vec::with_capacity(count);
        odd.push(z.clone());
        for j in 1..count {
            odd.push(self.mul(&odd[j - 1], &z2, scr));
        }
        let bit = |i: usize| ((e.limbs()[i / 64] >> (i % 64)) & 1) as usize;
        let mut cur = self.zero();
        let mut tmp = self.zero();
        let mut first = true;
        while hi > 0 {
            if bit(hi - 1) == 0 {
                self.sqr_into(&cur, &mut tmp, scr);
                std::mem::swap(&mut cur, &mut tmp);
                hi -= 1;
                continue;
            }
            let mut lo = hi.saturating_sub(width);
            while bit(lo) == 0 {
                lo += 1;
            }
            let mut digit = 0;
            for i in (lo..hi).rev() {
                digit = 2 * digit + bit(i);
            }
            let factor = &odd[digit / 2];
            if first {
                cur.0.copy_from_slice(&factor.0);
                cur.1.copy_from_slice(&factor.1);
                first = false;
            } else {
                for _ in lo..hi {
                    self.sqr_into(&cur, &mut tmp, scr);
                    std::mem::swap(&mut cur, &mut tmp);
                }
                self.mul_into(&cur, factor, &mut tmp, scr);
                std::mem::swap(&mut cur, &mut tmp);
            }
            hi = lo;
        }
        cur
    }
}

// This table is measured by the window_sweep test. Select the nearest size.
const WINDOWS: [(usize, usize); 9] = [
    (512, 5),
    (768, 5),
    (1024, 6),
    (1536, 7),
    (2048, 7),
    (3072, 7),
    (4096, 7),
    (8192, 8),
    (16384, 8),
];
fn window(bits: usize) -> usize {
    if bits < 256 {
        return 3;
    }
    WINDOWS
        .iter()
        .min_by_key(|(b, _)| b.abs_diff(bits))
        .unwrap()
        .1
}

fn parameter(
    n: &Integer,
    random_c: bool,
    below: &mut impl FnMut(&Integer) -> Integer,
) -> Result<i128, &'static str> {
    match n.limbs()[0] & 7 {
        3 | 7 => return Ok(-1),
        5 => return Ok(2),
        _ if n.is_square() => return Err("square"),
        _ => (),
    }
    if random_c {
        let cap = (n.bits() as u64).saturating_pow(2).max(64);
        let cap = if let &[v] = n.limbs() {
            cap.min(v - 1)
        } else {
            cap
        };
        let end = Integer::from_u64(cap - 2);
        for _ in 0..100 {
            let c = below(&end).plus_word(3);
            match c.jacobi(n) {
                -1 => return Ok(c.limbs()[0] as i128),
                0 => return Err("cgcd"),
                _ => (),
            }
        }
    }
    for v in 3..=u64::MAX {
        match Integer::from_u64(v).jacobi(n) {
            -1 => return Ok(v as i128),
            0 => return Err("cgcd"),
            _ => (),
        }
    }
    unreachable!("least parameter exceeds one word")
}

fn startup(r: &Ring, scr: &mut MontScratch) -> Result<Pair, &'static str> {
    let (base, exponent) = match r.c {
        -1 => (2, r.n.minus_word(3).shift_right(2)),
        2 => (2, r.n.minus_word(1).shift_right(2)),
        _ => (r.c as u64, r.n.minus_word(1).shift_right(3)),
    };
    let mut canon = vec![0; r.m.limbs()];
    r.m.pow_limb(base, exponent.limbs(), &mut canon);
    let mut alpha = r.zero();
    r.m.to_mont(&canon, &mut alpha.0, scr);
    let mut test = r.sqr(&alpha, scr);
    let one = r.one();
    let mut negative = one.clone();
    r.m.mont_neg_in_place(&mut negative.0);
    let eps = match r.c {
        -1 => {
            r.m.mont_double_in_place(&mut test.0);
            if !r.eq(&test, &one, scr) && !r.eq(&test, &negative, scr) {
                return Err("mr2");
            }
            alpha.1.copy_from_slice(&alpha.0);
            alpha
        }
        2 => {
            if !r.eq(&test, &negative, scr) {
                return Err("mr2");
            }
            r.m.mont_add_assign(&mut alpha.0, &one.0);
            let mut eps = r.zero();
            r.m.mont_halve(&alpha.0, &mut eps.1);
            eps
        }
        _ => {
            test = r.sqr(&test, scr);
            if !r.eq(&test, &negative, scr) {
                return Err("mr2");
            }
            alpha
        }
    };
    Ok(eps)
}

fn sample(
    r: &Ring,
    below: &mut impl FnMut(&Integer) -> Integer,
    scr: &mut MontScratch,
) -> Result<Pair, &'static str> {
    loop {
        let a = below(r.n);
        let b = below(r.n);
        if a.bits() == 0 && b.bits() == 0 {
            continue;
        }
        let z = (r.encode(&a, scr), r.encode(&b, scr));
        let norm = r.norm(&z, scr);
        match r.decode(&norm.0, scr).jacobi(r.n) {
            -1 => return Ok(z),
            0 => return Err("zgcd"),
            _ => (),
        }
    }
}

struct Chain {
    plus: bool,
    u: usize,
    rho: usize,
    delta: usize,
    t0: Pair,
    t: Pair,
}
fn chain(r: &Ring, z: &Pair, width: usize, scr: &mut MontScratch) -> Chain {
    let plus = r.n.mod_word(3) == 1;
    let mut s = if plus {
        r.n.minus_word(1)
    } else {
        r.n.plus_word(1)
    };
    let delta = s.mod_word(8) as usize;
    let mut u = 0;
    while s.mod_word(3) == 0 {
        s = s.div_word(3);
        u += 1;
    }
    let rho = s.mod_word(8) as usize;
    let t0 = r.pow(z, &s.shift_right(3), width, scr);
    let mut t = t0.clone();
    let mut rem = rho;
    for _ in 0..u {
        t = r.small_pow(&t, 3, scr);
        t = r.mul_power(&t, z, 3 * rem / 8, scr);
        rem = 3 * rem % 8;
    }
    Chain {
        plus,
        u,
        rho,
        delta,
        t0,
        t,
    }
}

// Ratios in the final comparisons have unit denominators. Keeping numerator
// and denominator separate also lets the validation driver check carried roots.
struct Root {
    num: Pair,
    den: Pair,
}
impl Root {
    fn equals(&self, r: &Ring, v: &Pair, scr: &mut MontScratch) -> bool {
        let rhs = r.mul(v, &self.den, scr);
        r.eq(&self.num, &rhs, scr)
    }
}
struct RoundEnd {
    code: &'static str,
    #[cfg_attr(not(test), allow(dead_code))] // Checked against the supplied round vectors.
    index: Option<usize>,
    #[cfg_attr(not(test), allow(dead_code))]
    root: Option<Root>,
}
impl RoundEnd {
    fn fail(code: &'static str) -> Self {
        Self {
            code,
            index: None,
            root: None,
        }
    }
}
fn finish(
    r: &Ring,
    z: &Pair,
    ch: &Chain,
    eps: &Pair,
    eps3: &Pair,
    scr: &mut MontScratch,
) -> RoundEnd {
    let Chain {
        plus,
        u,
        rho,
        delta,
        t0,
        t,
    } = ch;
    let d = *delta;
    let t8 = r.small_pow(t, 8, scr);
    let check = r.mul_power(&t8, z, d + usize::from(*plus), scr);
    let want = if *plus { r.conj(z) } else { r.norm(z, scr) };
    if !r.eq(&check, &want, scr) {
        return RoundEnd::fail("conj");
    }
    let one = r.one();
    let w = if *plus {
        let a = r.norm(t, scr);
        let v = r.mul_power(&a, t, d, scr);
        Root {
            num: r.mul_power(&v, z, d * (d + 2) / 8, scr),
            den: one.clone(),
        }
    } else if d == 0 {
        Root {
            num: r.conj(t),
            den: t.clone(),
        }
    } else {
        let v = r.mul_power(&r.conj(t), t, d - 1, scr);
        Root {
            num: r.mul_power(&v, z, d * (d - 2) / 8, scr),
            den: one.clone(),
        }
    };
    let eps_cube = r.small_pow(eps, 3, scr);
    if ![eps, &eps_cube].iter().any(|v| {
        let mut target = r.mul(v, &w.den, scr);
        if r.eq(&w.num, &target, scr) {
            return true;
        }
        r.m.mont_neg_in_place(&mut target.0);
        r.m.mont_neg_in_place(&mut target.1);
        r.eq(&w.num, &target, scr)
    }) {
        return RoundEnd::fail("eighth");
    }
    let t08 = r.small_pow(t0, 8, scr);
    let mut y = r.mul_power(&t08, z, *rho, scr);
    if *plus {
        y = r.norm(&y, scr)
    }
    let mut prev = None;
    let mut i = 0;
    loop {
        let at_one = if *plus {
            r.eq(&y, &one, scr)
        } else if r.n.limbs().len() == 1 {
            r.decode(&y.1, scr).bits() == 0
        } else {
            r.m.mont_is_zero(&y.1)
        };
        if at_one {
            break;
        }
        assert!(i < *u, "inconsistent cubic chain");
        let next = r.small_pow(&y, 3, scr);
        prev = Some(y);
        y = next;
        i += 1;
    }
    let Some(prev) = prev else {
        return RoundEnd {
            code: "pass",
            index: Some(0),
            root: Some(Root {
                num: eps3.clone(),
                den: one,
            }),
        };
    };
    let root = if *plus {
        Root {
            num: prev,
            den: one.clone(),
        }
    } else {
        Root {
            num: r.conj(&prev),
            den: prev,
        }
    };
    let code = if r.eq(eps3, &one, scr) {
        // Homogenized Phi_3: numerator^2 + numerator*denominator + denominator^2.
        let mut sum = r.sqr(&root.num, scr);
        for term in [r.mul(&root.num, &root.den, scr), r.sqr(&root.den, scr)] {
            r.m.mont_add_assign(&mut sum.0, &term.0);
            r.m.mont_add_assign(&mut sum.1, &term.1);
        }
        if r.eq(&sum, &r.zero(), scr) {
            "pass"
        } else {
            "phi3"
        }
    } else if root.equals(r, eps3, scr) || root.equals(r, &r.sqr(eps3, scr), scr) {
        "pass"
    } else {
        "eps3"
    };
    RoundEnd {
        code,
        index: Some(i),
        root: (code == "pass").then_some(root),
    }
}

fn timed<T>(index: usize, f: impl FnOnce() -> T) -> (T, RoundTiming) {
    let cpu0 = cpu();
    let value = f();
    let elapsed = cpu() - cpu0;
    (
        value,
        RoundTiming {
            index,
            sample_ns: 0,
            pow_ns: elapsed,
            cpu_ns: elapsed,
        },
    )
}

fn decide_with(
    n: &Integer,
    threads: usize,
    random_c: bool,
    mut below: impl FnMut(&Integer) -> Integer,
) -> Outcome {
    let c = match parameter(n, random_c, &mut below) {
        Ok(c) => c,
        Err(why) => return Outcome::exact(false, why),
    };
    let ring = Ring::new(n, c);
    let mut scr = ring.m.new_scratch();
    let mut out = Outcome::new(
        Verdict::ProbablePrime,
        "sqft3",
        "quadratic",
        Some(crate::constants::SQFT3_BOUND),
    );
    let mut round_power = || {
        let begin = cpu();
        let result = sample(&ring, &mut below, &mut scr);
        let sample_ns = cpu() - begin;
        let value = result.map(|z| {
            let ch = chain(&ring, &z, window(n.bits()), &mut scr);
            (z, ch)
        });
        (sample_ns, value)
    };
    let mr2 = || startup(&ring, &mut ring.m.new_scratch());
    let lanes_start = cpu();
    let (anchor, power) = if threads > 1 {
        std::thread::scope(|scope| {
            let worker = scope.spawn(|| timed(1, mr2));
            let caller = timed(2, round_power);
            let other = worker.join().unwrap();
            out.worker_cpu_ns = vec![caller.1.cpu_ns, other.1.cpu_ns];
            (other, Some(caller))
        })
    } else {
        let anchor = timed(1, mr2);
        let power = anchor.0.is_ok().then(|| timed(2, &mut round_power));
        (anchor, power)
    };
    out.rounds.push(anchor.1);
    let power = power.map(|((sample_ns, v), mut tm)| {
        tm.sample_ns = sample_ns;
        tm.pow_ns = tm.pow_ns.saturating_sub(sample_ns);
        out.rounds.push(tm);
        v
    });
    let finish_start = cpu();
    let end = anchor.0.and_then(|eps| {
        let (z, ch) = power.unwrap()?;
        let v = finish(&ring, &z, &ch, &eps, &ring.one(), &mut scr);
        if v.code == "pass" {
            Ok(())
        } else {
            Err(v.code)
        }
    });
    if let Some(last) = out.rounds.last_mut() {
        last.cpu_ns += cpu() - finish_start;
    }
    if threads <= 1 {
        out.worker_cpu_ns.push(cpu() - lanes_start);
    }
    if let Err(why) = end {
        out.verdict = Verdict::Composite;
        out.branch = why;
        out.false_pass_bound = Some(0.0);
    }
    out.rounds_run = out.rounds.len();
    out
}

pub(crate) fn decide(n: &Integer, threads: usize) -> Outcome {
    decide_with(n, threads, false, sampler::below)
}

#[cfg(test)]
mod validation;
