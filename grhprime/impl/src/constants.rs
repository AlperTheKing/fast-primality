//! Policy constants and fixed-composite bounds. The short bounds use the
//! specification's conservative bias limit under GRH. See REVIEW_bias.md.
pub const SHORT_MIN_BITS: usize = 768;
pub const SHORT_MAX_BITS: usize = 131_072;
pub const TRIAL_LIMIT: usize = 997;
pub const STRONG_ROUNDS: usize = 7;
pub const QUARTIC_ROUNDS: usize = 4;
pub const OCTIC_ROUNDS: usize = 3;

const DELTA_DEN: u128 = 2500;
pub const TARGET_DELTA: f64 = 1.0 / DELTA_DEN as f64;
pub const WIDE_STRONG_BOUND: f64 = 1.0 / 16384.0;
pub const WIDE_QUARTIC_BOUND: f64 = 1.0 / 16384.0;
pub const WIDE_OCTIC_BOUND: f64 = 1.0 / 15625.0;

// All rounding through the last decimal digit uses integer arithmetic.
const fn upper_decimal(num: u128, den: u128) -> f64 {
    const SCALE: u128 = 1_000_000_000_000;
    (num * SCALE).div_ceil(den) as f64 / SCALE as f64
}

// For x=1/k and delta=1/q, f(x)=(q-1+2(k-1))/(k(q-1)).
const fn anchor_bound(first: u128, later: u128, later_count: u32) -> f64 {
    let q = DELTA_DEN - 1;
    let numerator = (q + 2 * (first - 1)) * (q + 2 * (later - 1)).pow(later_count);
    let denominator = first * q * (later * q).pow(later_count);
    upper_decimal(numerator, denominator)
}
pub const SHORT_STRONG_BOUND: f64 = upper_decimal(
    (DELTA_DEN + 4).pow(STRONG_ROUNDS as u32),
    (4 * DELTA_DEN).pow(STRONG_ROUNDS as u32),
);
pub const SHORT_QUARTIC_BOUND: f64 = anchor_bound(4, 16, (QUARTIC_ROUNDS - 1) as u32);
const OCTIC_LATER: u32 = (OCTIC_ROUNDS - 1) as u32;
pub const SHORT_OCTIC_BOUND: f64 = anchor_bound(25, 25, OCTIC_LATER)
    .max(anchor_bound(10, 40, OCTIC_LATER))
    .max(anchor_bound(4, 64, OCTIC_LATER));
