//! Primality decisions for a fixed input with independent operating-system bases.
pub mod constants;
mod integer;
pub mod kernel;
mod sampler;
use constants::*;
pub use integer::Integer;
pub use kernel::Modulus;
pub use sampler::is_prime_u64;
use std::{sync::OnceLock, time::Instant};

#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Method {
    #[default]
    Ours,
    Mr7,
    Gmp24,
    Gmp31,
    Flint,
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Bases {
    #[default]
    Auto,
    Short,
    Wide,
}
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum Schedule {
    #[default]
    Gated,
    Eager,
}
#[derive(Clone, Debug)]
pub struct Config {
    pub method: Method,
    pub bases: Bases,
    pub threads: usize,
    pub schedule: Schedule,
}
impl Default for Config {
    fn default() -> Self {
        Self {
            method: Method::Ours,
            bases: Bases::Auto,
            threads: 1,
            schedule: Schedule::Gated,
        }
    }
}
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Verdict {
    Composite,
    Prime,
    ProbablePrime,
}
impl Verdict {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Composite => "composite",
            Self::Prime => "prime",
            Self::ProbablePrime => "probable_prime",
        }
    }
}
#[derive(Debug)]
pub struct RoundTiming {
    pub index: usize,
    pub sample_ns: u64,
    pub pow_ns: u64,
    pub cpu_ns: u64,
}
#[derive(Debug)]
pub struct Outcome {
    pub verdict: Verdict,
    pub branch: &'static str,
    pub rounds_run: usize,
    pub bases: &'static str,
    pub false_pass_bound: Option<f64>,
    pub elapsed_ns: u64,
    pub cpu_ns: u64,
    pub rounds: Vec<RoundTiming>,
}
impl Outcome {
    fn new(
        verdict: Verdict,
        branch: &'static str,
        bases: &'static str,
        bound: Option<f64>,
    ) -> Self {
        Self {
            verdict,
            branch,
            rounds_run: 0,
            bases,
            false_pass_bound: bound,
            elapsed_ns: 0,
            cpu_ns: 0,
            rounds: Vec::new(),
        }
    }
    fn exact(prime: bool, branch: &'static str) -> Self {
        Self::new(
            if prime {
                Verdict::Prime
            } else {
                Verdict::Composite
            },
            branch,
            "none",
            Some(0.0),
        )
    }
    /// A short-base probable-prime bound uses GRH for character L-functions.
    pub fn bound_uses_grh(&self) -> bool {
        self.bases == "short" && self.verdict == Verdict::ProbablePrime
    }
    pub fn json(&self) -> String {
        let basis = if self.bound_uses_grh() {
            r#","bound_basis":"GRH""#
        } else {
            ""
        };
        let bound = self
            .false_pass_bound
            .map_or_else(|| "null".to_owned(), |x| x.to_string());
        format!(
            r#"{{"verdict":"{}","branch":"{}","rounds_run":{},"bases":"{}","false_pass_bound":{},"elapsed_ns":{},"cpu_ns":{}{basis}}}"#,
            self.verdict.as_str(),
            self.branch,
            self.rounds_run,
            self.bases,
            bound,
            self.elapsed_ns,
            self.cpu_ns
        )
    }
}
unsafe extern "C" {
    fn grh_thread_ns() -> u64;
}
fn cpu() -> u64 {
    unsafe { grh_thread_ns() }
}

fn gcd(mut a: u64, mut b: u64) -> u64 {
    while b != 0 {
        (a, b) = (b, a % b)
    }
    a
}
fn screen(n: &Integer, residue: u64) -> Option<&'static str> {
    // A single limb remainder can check several trial divisors.
    static PRODUCTS: OnceLock<Vec<u64>> = OnceLock::new();
    let products = PRODUCTS.get_or_init(|| {
        let mut groups = Vec::new();
        let mut product = 1u64;
        for p in (3..=TRIAL_LIMIT as u64)
            .step_by(2)
            .filter(|&p| is_prime_u64(p))
        {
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
    if products
        .iter()
        .any(|&group| gcd(n.mod_word(group), group) != 1)
    {
        Some("trial")
    } else if n.is_square() {
        Some("square")
    } else if n.discriminant(3, 1).is_square() {
        Some("triangular")
    } else if residue == 1 && n.discriminant(4, 9).is_square() {
        Some("discriminant16")
    } else {
        None
    }
}

#[derive(Clone, Copy, PartialEq, Eq)]
enum Procedure {
    Strong,
    Quartic,
    Octic,
}
impl Procedure {
    fn rounds(self) -> usize {
        match self {
            Self::Strong => STRONG_ROUNDS,
            Self::Quartic => QUARTIC_ROUNDS,
            Self::Octic => OCTIC_ROUNDS,
        }
    }
    fn name(self) -> &'static str {
        match self {
            Self::Strong => "S7",
            Self::Quartic => "Phi4",
            Self::Octic => "Phi8",
        }
    }
    fn bound(self, short: bool) -> f64 {
        match (self, short) {
            (Self::Strong, false) => WIDE_STRONG_BOUND,
            (Self::Quartic, false) => WIDE_QUARTIC_BOUND,
            (Self::Octic, false) => WIDE_OCTIC_BOUND,
            (Self::Strong, true) => SHORT_STRONG_BOUND,
            (Self::Quartic, true) => SHORT_QUARTIC_BOUND,
            (Self::Octic, true) => SHORT_OCTIC_BOUND,
        }
    }
}

struct Witnesses<'a> {
    n: &'a Integer,
    end: Integer,
    e: Integer,
    s: usize,
    procedure: Procedure,
    kernel: Option<Modulus>,
}
enum Sample {
    Factor,
    Word(u64),
    Wide(Integer),
}
enum Value {
    Factor,
    Strong(bool),
    Root(Integer),
}
struct Round {
    timing: RoundTiming,
    value: Value,
}

impl Witnesses<'_> {
    fn sample(&self) -> Sample {
        loop {
            if self.kernel.is_some() {
                let p = sampler::short();
                if self.procedure == Procedure::Strong {
                    return if self.n.mod_word(p) == 0 {
                        Sample::Factor
                    } else {
                        Sample::Word(p)
                    };
                }
                match Integer::from_u64(p).jacobi(self.n) {
                    -1 => return Sample::Word(p),
                    0 => return Sample::Factor,
                    _ => continue,
                }
            }
            let a = sampler::wide(self.n.bits(), &self.end);
            if self.procedure == Procedure::Strong {
                return Sample::Wide(a);
            }
            match a.jacobi(self.n) {
                -1 => return Sample::Wide(a),
                0 => return Sample::Factor,
                _ => continue,
            }
        }
    }
    fn strong_pass(&self, mut value: Integer) -> bool {
        if value.limbs() == [1] || value == self.end {
            return true;
        }
        for _ in 1..self.s {
            value = value.mul_mod(&value, self.n);
            if value == self.end {
                return true;
            }
            if value.limbs() == [1] {
                return false;
            }
        }
        false
    }
    fn round(&self, index: usize) -> Round {
        let start = cpu();
        let sample = self.sample();
        let sampled = cpu();
        let z = match sample {
            Sample::Word(b) => {
                let kernel = self.kernel.as_ref().unwrap();
                let mut residue = vec![0; kernel.limbs()];
                kernel.pow_limb(b, self.e.limbs(), &mut residue);
                Some(Integer::from_limbs(&residue))
            }
            Sample::Wide(a) => Some(a.pow_mod(&self.e, self.n)),
            Sample::Factor => None,
        };
        let powered = cpu();
        let pow_ns = if z.is_some() { powered - sampled } else { 0 };
        let value = match z {
            None => Value::Factor,
            Some(x) if self.procedure == Procedure::Strong => Value::Strong(self.strong_pass(x)),
            Some(x) => Value::Root(x),
        };
        Round {
            value,
            timing: RoundTiming {
                index,
                sample_ns: sampled - start,
                pow_ns,
                cpu_ns: cpu() - start,
            },
        }
    }
    fn accept(&self, value: Value, anchor: &mut Vec<Integer>) -> bool {
        let z = match value {
            Value::Factor => return false,
            Value::Strong(ok) => return ok,
            Value::Root(x) => x,
        };
        if !anchor.is_empty() {
            return anchor.contains(&z);
        }
        let square = z.mul_mod(&z, self.n);
        if self.procedure == Procedure::Octic {
            if square.mul_mod(&square, self.n) != self.end {
                return false;
            }
            let cube = square.mul_mod(&z, self.n);
            anchor.push(self.n.minus(&cube));
            anchor.push(cube);
        } else if square != self.end {
            return false;
        }
        anchor.push(self.n.minus(&z));
        anchor.push(z);
        true
    }
    fn record(&self, mut round: Round, anchor: &mut Vec<Integer>, result: &mut Outcome) -> bool {
        let t = cpu();
        let accepted = self.accept(round.value, anchor);
        round.timing.cpu_ns += cpu() - t;
        result.rounds.push(round.timing);
        accepted
    }
    fn run(&self, cfg: &Config, result: &mut Outcome) -> bool {
        let total = self.procedure.rounds();
        let mut anchor = Vec::new();
        if cfg.threads <= 1 {
            return (1..=total).all(|i| self.record(self.round(i), &mut anchor, result));
        }
        let start = if cfg.schedule == Schedule::Gated {
            if !self.record(self.round(1), &mut anchor, result) {
                return false;
            }
            2
        } else {
            1
        };
        let workers = cfg.threads.min(total + 1 - start);
        let mut rounds = std::thread::scope(|scope| {
            let handles: Vec<_> = (0..workers)
                .map(|offset| {
                    scope.spawn(move || {
                        let t = cpu();
                        let runs: Vec<_> = (start + offset..=total)
                            .step_by(workers)
                            .map(|i| self.round(i))
                            .collect();
                        (runs, cpu() - t)
                    })
                })
                .collect();
            let mut merged = Vec::new();
            for h in handles {
                let (mut batch, work) = h.join().expect("witness worker");
                result.cpu_ns += work;
                merged.append(&mut batch);
            }
            merged
        });
        rounds.sort_unstable_by_key(|r| r.timing.index);
        let mut passed = true;
        for r in rounds {
            if passed {
                passed = self.record(r, &mut anchor, result)
            } else {
                result.rounds.push(r.timing)
            }
        }
        passed
    }
}
fn dispatch(n: &Integer, cfg: &Config) -> Outcome {
    let bits = n.bits();
    if n.negative() || bits <= 64 || n.limbs() == [0, 1] {
        let small =
            !n.negative() && bits <= 64 && is_prime_u64(n.limbs().first().copied().unwrap_or(0));
        return Outcome::exact(small, "exact");
    }
    if matches!(cfg.method, Method::Gmp24 | Method::Gmp31 | Method::Flint) {
        let (v, name) = match cfg.method {
            Method::Gmp24 => (n.gmp_test(24), "gmp24"),
            Method::Gmp31 => (n.gmp_test(31), "gmp31"),
            _ => (i32::from(n.flint_test()), "flint"),
        };
        return match v {
            0 => Outcome::exact(false, name),
            2 => Outcome::exact(true, name),
            _ => Outcome::new(Verdict::ProbablePrime, name, "library", None),
        };
    }
    let residue = n.limbs()[0] & 7;
    if residue & 1 == 0 {
        return Outcome::exact(false, "trial");
    }
    let ours = cfg.method == Method::Ours;
    if ours && let Some(branch) = screen(n, residue) {
        return Outcome::exact(false, branch);
    }
    let procedure = match (ours, residue) {
        (true, 1) => Procedure::Octic,
        (true, 5) => Procedure::Quartic,
        _ => Procedure::Strong,
    };
    let short = ours
        && bits <= SHORT_MAX_BITS
        && match cfg.bases {
            Bases::Short => true,
            Bases::Wide => false,
            Bases::Auto => bits >= SHORT_MIN_BITS,
        };
    let end = n.minus_word(1);
    let s = end.limbs().iter().take_while(|&&x| x == 0).count() * 64;
    let s = s + end.limbs()[s / 64].trailing_zeros() as usize;
    let shift = match procedure {
        Procedure::Strong => s,
        Procedure::Quartic => 2,
        Procedure::Octic => 3,
    };
    let e = end.shift_right(shift);
    let witnesses = Witnesses {
        n,
        end,
        e,
        s,
        procedure,
        kernel: short.then(|| Modulus::new(n.limbs())),
    };
    let mut result = Outcome::new(
        Verdict::ProbablePrime,
        if ours { procedure.name() } else { "mr7" },
        if short { "short" } else { "wide" },
        Some(procedure.bound(short)),
    );
    if !witnesses.run(cfg, &mut result) {
        result.verdict = Verdict::Composite;
        result.false_pass_bound = Some(0.0)
    }
    result.rounds_run = result.rounds.len();
    result
}

/// Check one integer. A definitive decision has bound zero. A missing bound
/// on a probable-prime decision means no numerical guarantee is asserted.
pub fn check(n: &Integer, cfg: &Config) -> Outcome {
    let start = Instant::now();
    let t = cpu();
    let mut out = dispatch(n, cfg);
    out.cpu_ns += cpu() - t;
    out.elapsed_ns = start.elapsed().as_nanos() as u64;
    out
}
