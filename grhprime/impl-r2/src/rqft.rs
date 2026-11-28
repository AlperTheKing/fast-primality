//! One random quadratic iteration followed, on a pass, by an independent strong round.
use crate::{Integer, Outcome, RoundTiming, Verdict, cpu, is_prime_u64, sampler};
use neon_kernel::{Modulus, MontScratch};
use std::sync::OnceLock;

const LIMIT: usize = 50_000;

fn trial_product() -> &'static Integer {
    static PRODUCT: OnceLock<Integer> = OnceLock::new();
    PRODUCT.get_or_init(|| {
        let mut prime = vec![true; LIMIT + 1];
        let mut groups = Vec::new();
        let mut group = 1u64;
        for p in 2..=LIMIT {
            if !prime[p] {
                continue;
            }
            if p <= LIMIT / p {
                for k in (p * p..=LIMIT).step_by(p) {
                    prime[k] = false;
                }
            }
            if let Some(next) = group.checked_mul(p as u64) {
                group = next;
            } else {
                groups.push(Integer::from_u64(group));
                group = p as u64;
            }
        }
        groups.push(Integer::from_u64(group));
        fn product(factors: &[Integer]) -> Integer {
            if let [factor] = factors {
                return Integer::from_limbs(factor.limbs());
            }
            let (a, b) = factors.split_at(factors.len() / 2);
            product(a).times(&product(b))
        }
        product(&groups)
    })
}

fn prescreen(n: &Integer) -> Option<&'static str> {
    let has_divisor = if n.bits() <= 16 && n.limbs()[0] <= LIMIT as u64 {
        !is_prime_u64(n.limbs()[0])
    } else {
        n.gcd(trial_product()).limbs() != [1]
    };
    if has_divisor {
        Some("trial")
    } else if n.is_square() {
        Some("square")
    } else {
        None
    }
}

fn pair_screen(n: &Integer, b: &Integer, c: &Integer) -> Option<&'static str> {
    let disc = b.times(b).plus(&c.discriminant(2, 0));
    let ds = disc.jacobi(n);
    let qs = n.minus(c).jacobi(n);
    // b and c are nonzero and strictly below n. D may be a multiple of n.
    if b.gcd(n).limbs() != [1] || qs == 0 || (ds == 0 && disc.gcd(n) != *n) {
        Some("gcd")
    } else if ds != -1 || qs != 1 {
        Some("symbols")
    } else {
        None
    }
}

fn trailing_zeros(a: &Integer) -> usize {
    let i = a.limbs().iter().position(|&word| word != 0).unwrap();
    64 * i + a.limbs()[i].trailing_zeros() as usize
}

// Only the multi-limb implementation is reachable after the CLI's exact word screen.
// The word implementation also runs the identical ladder on the one-limb pair vectors.
trait Arithmetic {
    type E: Clone + Eq;
    fn encode(&mut self, a: &Integer) -> Self::E;
    #[cfg(test)]
    fn decode(&mut self, a: &Self::E) -> Integer;
    fn power(&mut self, base: &Integer, exp: &Integer) -> Self::E;
    fn square_in_place(&mut self, a: &mut Self::E);
    fn multiply(&mut self, a: &Self::E, b: &Self::E, out: &mut Self::E);
    fn subtract(&self, a: &mut Self::E, b: &Self::E);
    fn half(&self, a: &Self::E) -> Self::E;
    fn product(&mut self, a: &Self::E, b: &Self::E) -> Self::E {
        let mut out = a.clone();
        self.multiply(a, b, &mut out);
        out
    }
    fn negative(&mut self, a: &Self::E) -> Self::E {
        let mut out = self.encode(&Integer::from_u64(0));
        self.subtract(&mut out, a);
        out
    }
}

struct Multi {
    modulus: Modulus,
    scratch: MontScratch,
}
impl Multi {
    fn new(n: &Integer) -> Self {
        let modulus = Modulus::new(n.limbs());
        let scratch = modulus.new_scratch();
        Self { modulus, scratch }
    }
    fn padded(&self, a: &Integer) -> Vec<u64> {
        let mut data = a.limbs().to_vec();
        data.resize(self.modulus.limbs(), 0);
        data
    }
}
impl Arithmetic for Multi {
    type E = Vec<u64>;
    fn encode(&mut self, a: &Integer) -> Self::E {
        let mut out = vec![0; self.modulus.limbs()];
        self.modulus
            .to_mont(&self.padded(a), &mut out, &mut self.scratch);
        out
    }
    #[cfg(test)]
    fn decode(&mut self, a: &Self::E) -> Integer {
        let mut out = vec![0; self.modulus.limbs()];
        self.modulus.from_mont(a, &mut out, &mut self.scratch);
        Integer::from_limbs(&out)
    }
    fn power(&mut self, base: &Integer, exp: &Integer) -> Self::E {
        if exp.limbs().is_empty() {
            return self.modulus.mont_one().to_vec();
        }
        let mut out = vec![0; self.modulus.limbs()];
        self.modulus
            .pow_wide(&self.padded(base), exp.limbs(), &mut out);
        let mut encoded = vec![0; self.modulus.limbs()];
        self.modulus.to_mont(&out, &mut encoded, &mut self.scratch);
        encoded
    }
    fn square_in_place(&mut self, a: &mut Self::E) {
        self.modulus.mont_sqr_in_place(a, &mut self.scratch);
    }
    fn multiply(&mut self, a: &Self::E, b: &Self::E, out: &mut Self::E) {
        self.modulus.mont_mul(a, b, out, &mut self.scratch);
    }
    fn subtract(&self, a: &mut Self::E, b: &Self::E) {
        self.modulus.mont_sub_assign(a, b);
    }
    fn half(&self, a: &Self::E) -> Self::E {
        let mut out = vec![0; a.len()];
        self.modulus.mont_halve(a, &mut out);
        out
    }
}

struct Word(u64);
impl Arithmetic for Word {
    type E = u64;
    fn encode(&mut self, a: &Integer) -> u64 {
        a.mod_word(self.0)
    }
    #[cfg(test)]
    fn decode(&mut self, a: &u64) -> Integer {
        Integer::from_u64(*a)
    }
    fn power(&mut self, base: &Integer, exp: &Integer) -> u64 {
        self.encode(&base.pow_mod(exp, &Integer::from_u64(self.0)))
    }
    fn square_in_place(&mut self, a: &mut u64) {
        *a = (*a as u128 * *a as u128 % self.0 as u128) as u64;
    }
    fn multiply(&mut self, a: &u64, b: &u64, out: &mut u64) {
        *out = (*a as u128 * *b as u128 % self.0 as u128) as u64;
    }
    fn subtract(&self, a: &mut u64, b: &u64) {
        *a = if *a >= *b {
            *a - *b
        } else {
            self.0 - (*b - *a)
        };
    }
    fn half(&self, a: &u64) -> u64 {
        (a >> 1) + if a & 1 != 0 { (self.0 >> 1) + 1 } else { 0 }
    }
}

#[derive(Copy, Clone, Debug, Eq, PartialEq)]
struct Stage(&'static str, Option<isize>);
impl Stage {
    fn pass(j: isize) -> Self {
        Self("pass", Some(j))
    }
    fn fail(name: &'static str) -> Self {
        Self(name, None)
    }
}

// (V_e, V_{e+1}), with V_i = z^i + z^(-i), z = x^2 / Q, Q = -c.
// Keep V_t only when V_t = V_{t+1}, the sole use of this checkpoint in S5.
fn evaluate<F: Arithmetic>(
    f: &mut F,
    n: &Integer,
    b: &Integer,
    c: &Integer,
    observe: impl FnOnce(&mut F, &F::E, &F::E, &F::E, &F::E),
) -> Stage {
    let class3 = n.limbs()[0] & 3 == 3;
    let delta = if class3 {
        n.plus_word(1)
    } else {
        n.minus_word(1)
    };
    let r = trailing_zeros(&delta);
    let k = delta.shift_right(2);
    let t = delta.shift_right(r + 1);
    let q = n.minus(c);
    let b2 = b.mul_mod(b, n);
    let qi = q.inverse_mod(n).expect("unit after pair screen");
    let qr = f.encode(&q);
    let two = f.encode(&Integer::from_u64(2));
    let mut p = f.encode(&b2.mul_mod(&qi, n));
    f.subtract(&mut p, &two);
    let negative_p = f.negative(&p);
    let negative_two = f.negative(&two);

    // Start with (V_0, V_1). The first set bit moves to (P, P^2-2).
    let mut x = two.clone();
    let mut y = p.clone();
    let mut cross = x.clone();
    let mut at_t = None;
    let mut minus_at = None;
    for pos in (0..=k.bits()).rev() {
        if class3 {
            let used = k.bits() - pos;
            if used == t.bits() && x == y {
                at_t = Some(x.clone());
            }
            if used > t.bits() && minus_at.is_none() && x == negative_two && y == negative_p {
                minus_at = Some((used - t.bits()) as isize);
            }
        }
        if pos == 0 {
            break;
        }
        let i = pos - 1;
        f.multiply(&x, &y, &mut cross);
        f.subtract(&mut cross, &p);
        if (k.limbs()[i / 64] >> (i % 64)) & 1 == 1 {
            f.square_in_place(&mut y);
            f.subtract(&mut y, &two);
            std::mem::swap(&mut x, &mut cross);
        } else {
            f.square_in_place(&mut x);
            f.subtract(&mut x, &two);
            std::mem::swap(&mut y, &mut cross);
        }
    }

    let one = f.encode(&Integer::from_u64(1));
    let negative_one = f.negative(&one);
    let mut e1 = None;
    let g = if class3 {
        f.power(&q, &k)
    } else {
        let qt = f.power(&q, &t);
        let mut qt2 = qt.clone();
        f.square_in_place(&mut qt2);
        e1 = Some(qt);
        let mut power = f.product(&qt2, &qr);
        // The first candidate j=1 uses Q^s', before the first squaring.
        for i in 0..=r - 2 {
            if minus_at.is_none() && power == negative_one {
                minus_at = Some(i as isize + 1);
            }
            if i < r - 2 {
                f.square_in_place(&mut power);
            }
        }
        power
    };
    observe(f, &x, &y, &g, &p);
    let br = f.encode(b);
    let operands = if class3 {
        if f.product(&p, &x) != f.product(&two, &y) {
            return Stage::fail("step3");
        }
        let gv = f.product(&g, &x);
        let w = f.half(&gv);
        if f.product(&w, &w) != qr {
            return Stage::fail("step4");
        }
        at_t.map(|v| (f.product(&v, &qr), f.product(&w, &br)))
    } else {
        if x != y {
            return Stage::fail("step3");
        }
        let gv = f.product(&g, &x);
        let wb = f.product(&gv, &qr);
        let b2r = f.encode(&b2);
        if f.product(&wb, &wb) != f.product(&qr, &b2r) {
            return Stage::fail("step4");
        }
        Some((f.product(&wb, &e1.unwrap()), br))
    };
    if let Some((left, right)) = operands {
        if left == right {
            return Stage::pass(-1);
        }
        if left == f.negative(&right) {
            return Stage::pass(0);
        }
    }
    minus_at.map_or(Stage::fail("step5"), Stage::pass)
}

fn strong<F: Arithmetic>(f: &mut F, a: &Integer, n: &Integer, end: &Integer) -> bool {
    let s = trailing_zeros(end);
    let mut value = f.power(a, &end.shift_right(s));
    let one = f.encode(&Integer::from_u64(1));
    if value == one {
        return true;
    }
    let neg_one = f.encode(&n.minus_word(1));
    for i in 0..s {
        if value == neg_one {
            return true;
        }
        if i + 1 < s {
            f.square_in_place(&mut value);
        }
    }
    false
}

fn iteration<F: Arithmetic>(
    f: &mut F,
    n: &Integer,
    mut draw: impl FnMut(&Integer) -> Integer,
) -> (Outcome, Stage, usize) {
    let end = n.minus_word(1);
    let start = cpu();
    let mut sampled = 0;
    let mut powered = 0;
    let mut used = 0;
    let mut stage = Stage::fail("exhausted");
    for _ in 0..LIMIT {
        let ts = cpu();
        let b = draw(&end);
        let c = draw(&end);
        sampled += cpu() - ts;
        used += 1;
        match pair_screen(n, &b, &c) {
            Some("symbols") => continue,
            Some(other) => stage = Stage::fail(other),
            None => {
                let ts = cpu();
                stage = evaluate(f, n, &b, &c, |_, _, _, _, _| {});
                powered = cpu() - ts;
            }
        }
        break;
    }
    let mut verdict = Verdict::Composite;
    let mut branch = stage.0;
    let mut rounds = vec![RoundTiming {
        index: 1,
        sample_ns: sampled,
        pow_ns: powered,
        cpu_ns: cpu() - start,
    }];
    if stage.0 == "pass" || stage.0 == "exhausted" {
        let start = cpu();
        let a = draw(&end);
        let sampled = cpu();
        if strong(f, &a, n, &end) {
            verdict = Verdict::ProbablePrime;
            branch = "rqft";
        } else {
            branch = "strong";
        }
        let done = cpu();
        rounds.push(RoundTiming {
            index: 2,
            sample_ns: sampled - start,
            pow_ns: done - sampled,
            cpu_ns: done - start,
        });
    }
    let bound = if verdict == Verdict::Composite {
        0.0
    } else {
        crate::constants::RQFT_STRONG_BOUND
    };
    let mut out = Outcome::new(verdict, branch, "wide", Some(bound));
    out.rounds_run = rounds.len();
    out.rounds = rounds;
    out.worker_cpu_ns.push(cpu() - start);
    (out, stage, used)
}

fn execute(n: &Integer, draw: impl FnMut(&Integer) -> Integer) -> (Outcome, Stage, usize) {
    if let Some(stage) = prescreen(n) {
        return (Outcome::exact(false, stage), Stage::fail(stage), 0);
    }
    if n.bits() <= 64 {
        iteration(&mut Word(n.limbs()[0]), n, draw)
    } else {
        iteration(&mut Multi::new(n), n, draw)
    }
}

pub(crate) fn decide(n: &Integer) -> Outcome {
    // arc4random_buf words, rejection-sampled over [0,n-2], translated to [1,n-1].
    execute(n, |end| sampler::below(end).plus_word(1)).0
}

#[cfg(test)]
mod verification;
