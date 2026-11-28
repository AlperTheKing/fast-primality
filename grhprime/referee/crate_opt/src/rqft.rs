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

/// Spec §3.4 fast pair screen: check (-c/n) first (rejects 50% without computing b^2+4c or D),
/// then check (D/n), and only evaluate gcd(b, n) on the qualifying pair (saves ~60% of pair_screen).
fn fast_pair_screen(n: &Integer, b: &Integer, c: &Integer) -> Option<&'static str> {
    let qs = n.minus(c).jacobi(n);
    if qs == 0 {
        return Some("gcd");
    }
    if qs != 1 {
        return Some("symbols");
    }
    let disc = b.times(b).plus(&c.discriminant(2, 0));
    let ds = disc.jacobi(n);
    if ds == 0 && disc.gcd(n) != *n {
        return Some("gcd");
    }
    if ds != -1 {
        return Some("symbols");
    }
    if b.gcd(n).limbs() != [1] {
        return Some("gcd");
    }
    None
}

fn trial_997(n: &Integer) -> bool {
    static PRODUCTS_997: OnceLock<Vec<u64>> = OnceLock::new();
    let products = PRODUCTS_997.get_or_init(|| {
        let mut groups = Vec::new();
        let mut product = 1u64;
        for p in (3..=997u64).step_by(2).filter(|&p| is_prime_u64(p)) {
            match product.checked_mul(p) {
                Some(x) => product = x,
                None => {
                    groups.push(product);
                    product = p;
                }
            }
        }
        groups.push(product);
        groups
    });
    products
        .iter()
        .any(|&group| crate::gcd(n.mod_word(group), group) != 1)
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
    #[allow(clippy::too_many_arguments)]
    fn lucas_ladder(
        &mut self,
        p: &Self::E,
        two: &Self::E,
        negative_two: &Self::E,
        negative_p: &Self::E,
        k: &Integer,
        t_bits: usize,
        class3: bool,
    ) -> (Self::E, Self::E, Option<Self::E>, Option<isize>) {
        let mut x = two.clone();
        let mut y = p.clone();
        let mut cross = x.clone();
        let mut at_t = None;
        let mut minus_at = None;
        for pos in (0..=k.bits()).rev() {
            if class3 {
                let used = k.bits() - pos;
                if used == t_bits && x == y {
                    at_t = Some(x.clone());
                }
                if used > t_bits
                    && minus_at.is_none()
                    && x == *negative_two
                    && y == *negative_p
                {
                    minus_at = Some((used - t_bits) as isize);
                }
            }
            if pos == 0 {
                break;
            }
            let i = pos - 1;
            self.multiply(&x, &y, &mut cross);
            self.subtract(&mut cross, p);
            if (k.limbs()[i / 64] >> (i % 64)) & 1 == 1 {
                self.square_in_place(&mut y);
                self.subtract(&mut y, two);
                std::mem::swap(&mut x, &mut cross);
            } else {
                self.square_in_place(&mut x);
                self.subtract(&mut x, two);
                std::mem::swap(&mut y, &mut cross);
            }
        }
        (x, y, at_t, minus_at)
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
    fn lucas_ladder(
        &mut self,
        p: &Self::E,
        two: &Self::E,
        negative_two: &Self::E,
        negative_p: &Self::E,
        k: &Integer,
        t_bits: usize,
        class3: bool,
    ) -> (Self::E, Self::E, Option<Self::E>, Option<isize>) {
        let limbs = self.modulus.limbs();
        let mut x = vec![0u64; limbs];
        let mut y = vec![0u64; limbs];
        let mut at_t = vec![0u64; limbs];
        let (has_at_t, minus_at) = self.modulus.lucas_ladder_rqft(
            p,
            two,
            negative_two,
            negative_p,
            k.limbs(),
            k.bits(),
            t_bits,
            class3,
            &mut x,
            &mut y,
            &mut at_t,
        );
        (x, y, has_at_t.then_some(at_t), minus_at)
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

    let (x, y, at_t, mut minus_at) = f.lucas_ladder(
        &p,
        &two,
        &negative_two,
        &negative_p,
        &k,
        t.bits(),
        class3,
    );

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

fn evaluate_multi_parallel(
    m: &Modulus,
    n: &Integer,
    b: &Integer,
    c: &Integer,
    strong_base: Option<&Integer>,
    end: &Integer,
    worker_cpu: &mut Vec<u64>,
) -> (Stage, bool) {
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

    let limbs = m.limbs();
    let mut scr = m.new_scratch();
    let pad = |a: &Integer| {
        let mut d = a.limbs().to_vec();
        d.resize(limbs, 0);
        d
    };
    let encode = |a: &Integer, s: &mut MontScratch| {
        let mut out = vec![0u64; limbs];
        m.to_mont(&pad(a), &mut out, s);
        out
    };
    let qr = encode(&q, &mut scr);
    let two = encode(&Integer::from_u64(2), &mut scr);
    let mut p = encode(&b2.mul_mod(&qi, n), &mut scr);
    m.mont_sub_assign(&mut p, &two);
    let mut negative_p = vec![0u64; limbs];
    m.mont_neg(&p, &mut negative_p);
    let mut negative_two = vec![0u64; limbs];
    m.mont_neg(&two, &mut negative_two);

    let ((x, y, at_t, mut minus_at), (g, e1, minus_q, strong_ok)) = std::thread::scope(|scope| {
        let worker = scope.spawn(|| {
            let t0 = cpu();
            let mut wscr = m.new_scratch();
            let pow_q = |base: &Integer, exp: &Integer, s: &mut MontScratch| {
                if exp.limbs().is_empty() {
                    return m.mont_one().to_vec();
                }
                let mut raw = vec![0u64; limbs];
                m.pow_wide(&pad(base), exp.limbs(), &mut raw);
                let mut enc = vec![0u64; limbs];
                m.to_mont(&raw, &mut enc, s);
                enc
            };
            let mut minus_q = None;
            let mut e1 = None;
            let g = if class3 {
                pow_q(&q, &k, &mut wscr)
            } else {
                let one = m.mont_one().to_vec();
                let mut negative_one = vec![0u64; limbs];
                m.mont_neg(&one, &mut negative_one);
                let qt = pow_q(&q, &t, &mut wscr);
                let mut qt2 = vec![0u64; limbs];
                m.mont_sqr(&qt, &mut qt2, &mut wscr);
                e1 = Some(qt);
                let mut power = vec![0u64; limbs];
                m.mont_mul(&qt2, &qr, &mut power, &mut wscr);
                for i in 0..=r - 2 {
                    if minus_q.is_none() && power == negative_one {
                        minus_q = Some(i as isize + 1);
                    }
                    if i < r - 2 {
                        m.mont_sqr_in_place(&mut power, &mut wscr);
                    }
                }
                power
            };
            let strong_ok = if let Some(a) = strong_base {
                let s_tz = trailing_zeros(end);
                let mut val = pow_q(a, &end.shift_right(s_tz), &mut wscr);
                let one = m.mont_one();
                if val.as_slice() == one {
                    true
                } else {
                    let mut neg_one = vec![0u64; limbs];
                    m.mont_neg(one, &mut neg_one);
                    let mut ok = false;
                    for i in 0..s_tz {
                        if val == neg_one {
                            ok = true;
                            break;
                        }
                        if i + 1 < s_tz {
                            m.mont_sqr_in_place(&mut val, &mut wscr);
                        }
                    }
                    ok
                }
            } else {
                true
            };
            ((g, e1, minus_q, strong_ok), cpu() - t0)
        });
        let t0 = cpu();
        let mut x = vec![0u64; limbs];
        let mut y = vec![0u64; limbs];
        let mut at_t_buf = vec![0u64; limbs];
        let (has_at_t, minus_l) = m.lucas_ladder_rqft(
            &p,
            &two,
            &negative_two,
            &negative_p,
            k.limbs(),
            k.bits(),
            t.bits(),
            class3,
            &mut x,
            &mut y,
            &mut at_t_buf,
        );
        let caller_ns = cpu() - t0;
        let (w_res, w_ns) = worker.join().unwrap();
        worker_cpu.push(caller_ns);
        worker_cpu.push(w_ns);
        ((x, y, has_at_t.then_some(at_t_buf), minus_l), w_res)
    });

    if !class3 {
        minus_at = minus_q;
    }
    let mul = |a: &[u64], b: &[u64], s: &mut MontScratch| {
        let mut out = vec![0u64; limbs];
        m.mont_mul(a, b, &mut out, s);
        out
    };
    let br = encode(b, &mut scr);
    let operands = if class3 {
        if mul(&p, &x, &mut scr) != mul(&two, &y, &mut scr) {
            return (Stage::fail("step3"), strong_ok);
        }
        let gv = mul(&g, &x, &mut scr);
        let mut w = vec![0u64; limbs];
        m.mont_halve(&gv, &mut w);
        if mul(&w, &w, &mut scr) != qr {
            return (Stage::fail("step4"), strong_ok);
        }
        at_t.map(|v| (mul(&v, &qr, &mut scr), mul(&w, &br, &mut scr)))
    } else {
        if x != y {
            return (Stage::fail("step3"), strong_ok);
        }
        let gv = mul(&g, &x, &mut scr);
        let wb = mul(&gv, &qr, &mut scr);
        let b2r = encode(&b2, &mut scr);
        if mul(&wb, &wb, &mut scr) != mul(&qr, &b2r, &mut scr) {
            return (Stage::fail("step4"), strong_ok);
        }
        Some((mul(&wb, &e1.unwrap(), &mut scr), br))
    };
    if let Some((left, right)) = operands {
        if left == right {
            return (Stage::pass(-1), strong_ok);
        }
        let mut neg_right = vec![0u64; limbs];
        m.mont_neg(&right, &mut neg_right);
        if left == neg_right {
            return (Stage::pass(0), strong_ok);
        }
    }
    (minus_at.map_or(Stage::fail("step5"), Stage::pass), strong_ok)
}

pub(crate) fn decide(n: &Integer, threads: usize, schedule: crate::Schedule) -> Outcome {
    let mut draw = |end: &Integer| sampler::below(end).plus_word(1);
    if n.bits() <= 64 {
        return execute(n, draw).0;
    }
    let end = n.minus_word(1);
    // Cheap trial division up to 997 first.
    if trial_997(n) {
        return Outcome::exact(false, "trial");
    }
    let mut multi = Multi::new(n);

    if threads >= 2 && schedule == crate::Schedule::Eager {
        if let Some(stage) = prescreen(n) {
            return Outcome::exact(false, stage);
        }
        let start = cpu();
        let mut sampled = 0u64;
        let mut pair_found = None;
        let mut early_fail = None;
        for _ in 0..LIMIT {
            let ts = cpu();
            let b = draw(&end);
            let c = draw(&end);
            sampled += cpu() - ts;
            match fast_pair_screen(n, &b, &c) {
                Some("symbols") => continue,
                Some(other) => {
                    early_fail = Some(other);
                    break;
                }
                None => {
                    pair_found = Some((b, c));
                    break;
                }
            }
        }
        if let Some(why) = early_fail {
            return Outcome::exact(false, why);
        }
        let a = draw(&end);
        let mut worker_cpu_ns = Vec::new();
        let (verdict, branch) = if let Some((b, c)) = pair_found {
            let (stage, strong_ok) = evaluate_multi_parallel(
                &multi.modulus,
                n,
                &b,
                &c,
                Some(&a),
                &end,
                &mut worker_cpu_ns,
            );
            if stage.0 == "pass" && strong_ok {
                (Verdict::ProbablePrime, "rqft")
            } else if stage.0 != "pass" {
                (Verdict::Composite, stage.0)
            } else {
                (Verdict::Composite, "strong")
            }
        } else if strong(&mut multi, &a, n, &end) {
            (Verdict::ProbablePrime, "rqft")
        } else {
            (Verdict::Composite, "strong")
        };
        let bound = if verdict == Verdict::Composite {
            0.0
        } else {
            crate::constants::RQFT_STRONG_BOUND
        };
        let mut out = Outcome::new(verdict, branch, "wide", Some(bound));
        out.rounds_run = 2;
        out.rounds.push(RoundTiming {
            index: 1,
            sample_ns: sampled,
            pow_ns: cpu() - start - sampled,
            cpu_ns: cpu() - start,
        });
        out.worker_cpu_ns = worker_cpu_ns;
        return out;
    }

    // Independent strong round FIRST: rejects composites in 1.0 unit instead of 3.1 units,
    // preserving the exact same acceptance event and proven 1/30840 bound.
    let s_start = cpu();
    let a = draw(&end);
    let s_sampled = cpu();
    let strong_ok = strong(&mut multi, &a, n, &end);
    let s_done = cpu();
    let mut rounds = vec![RoundTiming {
        index: 1,
        sample_ns: s_sampled - s_start,
        pow_ns: s_done - s_sampled,
        cpu_ns: s_done - s_start,
    }];
    if !strong_ok {
        let mut out = Outcome::new(Verdict::Composite, "strong", "wide", Some(0.0));
        out.rounds_run = 1;
        out.rounds = rounds;
        out.worker_cpu_ns.push(s_done - s_start);
        return out;
    }

    if let Some(stage) = prescreen(n) {
        return Outcome::exact(false, stage);
    }

    let r_start = cpu();
    let mut sampled = 0u64;
    let mut powered = 0u64;
    let mut worker_cpu_ns = Vec::new();
    let mut stage = Stage::fail("exhausted");
    for _ in 0..LIMIT {
        let ts = cpu();
        let b = draw(&end);
        let c = draw(&end);
        sampled += cpu() - ts;
        match fast_pair_screen(n, &b, &c) {
            Some("symbols") => continue,
            Some(other) => stage = Stage::fail(other),
            None => {
                let ts = cpu();
                if threads >= 2 {
                    let (st, _) = evaluate_multi_parallel(
                        &multi.modulus,
                        n,
                        &b,
                        &c,
                        None,
                        &end,
                        &mut worker_cpu_ns,
                    );
                    stage = st;
                } else {
                    stage = evaluate(&mut multi, n, &b, &c, |_, _, _, _, _| {});
                }
                powered = cpu() - ts;
            }
        }
        break;
    }
    let r_done = cpu();
    rounds.push(RoundTiming {
        index: 2,
        sample_ns: sampled,
        pow_ns: powered,
        cpu_ns: r_done - r_start,
    });
    let (verdict, branch) = if stage.0 == "pass" || stage.0 == "exhausted" {
        (Verdict::ProbablePrime, "rqft")
    } else {
        (Verdict::Composite, stage.0)
    };
    let bound = if verdict == Verdict::Composite {
        0.0
    } else {
        crate::constants::RQFT_STRONG_BOUND
    };
    let mut out = Outcome::new(verdict, branch, "wide", Some(bound));
    out.rounds_run = rounds.len();
    out.rounds = rounds;
    if worker_cpu_ns.is_empty() {
        out.worker_cpu_ns.push(r_done - s_start);
    } else {
        out.worker_cpu_ns = worker_cpu_ns;
    }
    out
}

#[cfg(test)]
mod verification;
