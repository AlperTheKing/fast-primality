//! Operands and reusable output storage for the timing corpus's power units.
use crate::{Integer, Modulus, sampler};

pub struct PowerUnits<'a> {
    n: &'a Integer,
    end: Integer,
    exponent: Integer,
    modulus: Modulus,
    wide_out: Integer,
    short_out: Vec<u64>,
}

impl<'a> PowerUnits<'a> {
    pub fn new(n: &'a Integer) -> Self {
        let end = n.minus_word(1);
        let exponent = end.shift_right(1);
        Self {
            n,
            end,
            exponent,
            modulus: Modulus::new(n.limbs()),
            // Start with enough room for a full-size residue.
            wide_out: Integer::from_limbs(n.limbs()),
            short_out: vec![0; n.limbs().len()],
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
        self.modulus
            .pow_limb(base, self.exponent.limbs(), &mut self.short_out);
    }

    fn expected(&self, base: &Integer) -> &[u64] {
        // For a certified odd prime and 1 < base < n, the half exponent
        // gives 1 for symbol +1 and n-1 for symbol -1.
        match base.jacobi(self.n) {
            1 => &[1],
            -1 => self.end.limbs(),
            _ => &[],
        }
    }

    pub fn wide_correct(&self, base: &Integer) -> bool {
        let expected = self.expected(base);
        !expected.is_empty() && self.wide_out.limbs() == expected
    }

    pub fn short_correct(&self, base: u64) -> bool {
        let expected = self.expected(&Integer::from_u64(base));
        !expected.is_empty()
            && self.short_out.starts_with(expected)
            && self.short_out[expected.len()..].iter().all(|&v| v == 0)
    }
}
