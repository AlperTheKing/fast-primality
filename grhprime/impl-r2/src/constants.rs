//! Per-fixed-composite upper bounds under the base laws of SPEC v1 §2.5.
pub const SHORT_MIN_BITS: usize = 768;
pub const SHORT_MAX_BITS: usize = 131_072;
pub const TRIAL_LIMIT: usize = 997;
pub const STRONG_ROUNDS: usize = 7;
pub const QUARTIC_ROUNDS: usize = 4;
pub const OCTIC_ROUNDS: usize = 3;

pub const DELTA_FINAL: f64 = 31.0 / 1_000_000.0;
pub const TARGET_DELTA: f64 = DELTA_FINAL;
pub const WIDE_STRONG_BOUND: f64 = 1.0 / 16384.0;
pub const WIDE_QUARTIC_BOUND: f64 = WIDE_STRONG_BOUND;
pub const WIDE_OCTIC_BOUND: f64 = WIDE_STRONG_BOUND;

// The exact rational tests in integer.rs reproduce the upward rounding.
pub const SHORT_STRONG_BOUND: f64 = 6.10749012242e-5;
pub const SHORT_QUARTIC_BOUND: f64 = 6.12169926379e-5;
pub const SHORT_OCTIC_BOUND: f64 = 6.15243506890e-5;

// Both exact fractions round downward to nearest binary64. Move up one ULP
// so the public numeric bound is conservative as well as the exact JSON fraction.
pub const SQFT3_BOUND: f64 = (16.0_f64 / 331_776.0).next_up();
pub const RQFT_STRONG_BOUND: f64 = (1.0_f64 / 30_840.0).next_up();
