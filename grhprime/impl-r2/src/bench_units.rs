//! Prepared half-power operands for scalar measurements.
use crate::{Integer, Kernel, Modulus, sampler};

#[derive(Clone, Copy, PartialEq, Eq)]
pub enum PowerUnit {
    GmpWide,
    GmpTwo,
    NeonWide,
    NeonShort,
    RefShort,
}

impl PowerUnit {
    pub const ALL: [Self; 5] = [
        Self::GmpWide,
        Self::GmpTwo,
        Self::NeonWide,
        Self::NeonShort,
        Self::RefShort,
    ];

    pub const fn name(self) -> &'static str {
        match self {
            Self::GmpWide => "unit-mpz-wide",
            Self::GmpTwo => "unit-mpz-base2",
            Self::NeonWide => "unit-neon-wide",
            Self::NeonShort => "unit-neon-short",
            Self::RefShort => "unit-ref-short",
        }
    }

    fn is_gmp(self) -> bool {
        matches!(self, Self::GmpWide | Self::GmpTwo)
    }
}

pub struct PreparedPower {
    base: Integer,
    limbs: Vec<u64>,
    expected: Integer,
}

pub struct PowerUnits<'a> {
    n: &'a Integer,
    end: Integer,
    exponent: Integer,
    neon: Modulus,
    reference: Modulus,
    wide_out: Integer,
    kernel_out: Vec<u64>,
}

impl<'a> PowerUnits<'a> {
    pub fn new(n: &'a Integer) -> Self {
        let end = n.minus_word(1);
        let exponent = end.shift_right(1);
        Self {
            n,
            end,
            exponent,
            neon: Modulus::with_kernel(n.limbs(), Kernel::Neon),
            reference: Modulus::with_kernel(n.limbs(), Kernel::Ref),
            wide_out: Integer::from_limbs(n.limbs()),
            kernel_out: vec![0; n.limbs().len()],
        }
    }

    pub fn wide_base(&self) -> Integer {
        sampler::wide(self.n.bits(), &self.end)
    }

    pub fn short_base(&self) -> u64 {
        sampler::short()
    }

    pub fn run_wide(&mut self, base: &Integer) {
        base.pow_mod_into(&self.exponent, self.n, &mut self.wide_out);
    }

    pub fn run_short(&mut self, base: u64) {
        self.neon
            .pow_limb(base, self.exponent.limbs(), &mut self.kernel_out);
    }

    fn prime_expected(&self, base: &Integer) -> &[u64] {
        match base.jacobi(self.n) {
            1 => &[1],
            -1 => self.end.limbs(),
            _ => panic!("unit base shares a factor with a certified prime"),
        }
    }

    pub fn wide_correct(&self, base: &Integer) -> bool {
        self.wide_out.limbs() == self.prime_expected(base)
    }

    pub fn short_correct(&self, base: u64) -> bool {
        self.kernel_correct(self.prime_expected(&Integer::from_u64(base)))
    }

    fn kernel_correct(&self, expected: &[u64]) -> bool {
        self.kernel_out.starts_with(expected)
            && self.kernel_out[expected.len()..].iter().all(|&v| v == 0)
    }

    /// Generate operands and the expected answer outside the power interval.
    pub fn prepare(&self, unit: PowerUnit, prime: bool) -> PreparedPower {
        let base = match unit {
            PowerUnit::GmpWide | PowerUnit::NeonWide => self.wide_base(),
            PowerUnit::GmpTwo => Integer::from_u64(2),
            PowerUnit::NeonShort | PowerUnit::RefShort => Integer::from_u64(self.short_base()),
        };
        let mut limbs = base.limbs().to_vec();
        limbs.resize(self.neon.limbs(), 0);
        let expected = if prime {
            Integer::from_limbs(self.prime_expected(&base))
        } else if unit.is_gmp() {
            let mut out = vec![0; self.neon.limbs()];
            self.neon.pow_wide(&limbs, self.exponent.limbs(), &mut out);
            Integer::from_limbs(&out)
        } else {
            base.pow_mod(&self.exponent, self.n)
        };
        PreparedPower {
            base,
            limbs,
            expected,
        }
    }

    pub fn run(&mut self, unit: PowerUnit, operand: &PreparedPower) {
        match unit {
            PowerUnit::GmpWide | PowerUnit::GmpTwo => self.run_wide(&operand.base),
            PowerUnit::NeonWide => {
                self.neon
                    .pow_wide(&operand.limbs, self.exponent.limbs(), &mut self.kernel_out)
            }
            PowerUnit::NeonShort => self.run_short(operand.limbs[0]),
            PowerUnit::RefShort => self.reference.pow_limb(
                operand.limbs[0],
                self.exponent.limbs(),
                &mut self.kernel_out,
            ),
        }
    }

    pub fn correct(&self, unit: PowerUnit, operand: &PreparedPower) -> bool {
        if unit.is_gmp() {
            self.wide_out == operand.expected
        } else {
            self.kernel_correct(operand.expected.limbs())
        }
    }
}

pub struct SampleCosts {
    pub retained_ns: Vec<u64>,
    pub symbol_ns: Vec<u64>,
    pub clock_pair_ns: Vec<u64>,
    pub symbol_batch_ns: u64,
}

/// Costs of obtaining one production base, including all rejected proposals,
/// and of evaluating one symbol on operands prepared before the clock read.
pub fn sample_costs(n: &Integer, short: bool, draws: usize) -> SampleCosts {
    use crate::{Procedure, Sample, cpu, sample_base};
    use std::hint::black_box;
    let end = n.minus_word(1);
    let proc = match n.limbs()[0] & 7 {
        1 => Procedure::Octic,
        5 => Procedure::Quartic,
        _ => Procedure::Strong,
    };
    let mut retained_ns = Vec::with_capacity(draws);
    let mut symbol_ns = Vec::with_capacity(draws);
    let mut clock_pair_ns = Vec::with_capacity(draws);
    let mut operands = Vec::with_capacity(draws);
    for _ in 0..draws {
        let start = cpu();
        let sample = black_box(sample_base(n, &end, short, proc));
        retained_ns.push(cpu() - start);
        assert!(
            !matches!(sample, Sample::Factor),
            "factor found on sampling prime"
        );
        // Symbol cost uses a fresh candidate drawn before symbol conditioning.
        let a = if short {
            Integer::from_u64(sampler::short())
        } else {
            sampler::wide(n.bits(), &end)
        };
        let start = cpu();
        let symbol = black_box(a.jacobi(n));
        symbol_ns.push(cpu() - start);
        assert_eq!(symbol.abs(), 1);
        operands.push(a);
        let start = cpu();
        clock_pair_ns.push(cpu() - start);
    }
    let start = cpu();
    for a in &operands {
        black_box(a.jacobi(n));
    }
    let symbol_batch_ns = cpu() - start;
    SampleCosts {
        retained_ns,
        symbol_ns,
        clock_pair_ns,
        symbol_batch_ns,
    }
}
