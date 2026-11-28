//! The native word primality routine uses a complete table of witnesses for
//! base-2 strong pseudoprimes below 2^64. See REPORT.md for the reference.
use crate::Integer;
use std::cell::RefCell;

unsafe extern "C" {
    fn n_is_prime(n: u64) -> i32;
    fn arc4random_buf(buffer: *mut std::ffi::c_void, size: usize);
}

pub fn is_prime_u64(n: u64) -> bool {
    crate::integer::using_flint();
    unsafe { n_is_prime(n) != 0 }
}

struct Words {
    data: [u64; 512],
    next: usize,
}
impl Words {
    fn word(&mut self) -> u64 {
        if self.next == self.data.len() {
            unsafe { arc4random_buf(self.data.as_mut_ptr().cast(), size_of_val(&self.data)) };
            self.next = 0;
        }
        let n = self.data[self.next];
        self.next += 1;
        n
    }
}
thread_local! { static OS:RefCell<Words>=const {RefCell::new(Words{data:[0;512],next:512})}; }

fn prime_from(mut word: impl FnMut() -> u64) -> u64 {
    loop {
        let m = word().min(word()).min(word());
        if m & 1 == 1 && is_prime_u64(m) {
            return m;
        }
    }
}
pub(crate) fn short() -> u64 {
    OS.with_borrow_mut(|source| prime_from(|| source.word()))
}
fn interval(
    mut word: impl FnMut() -> u64,
    bits: usize,
    end: &Integer,
    exclude_zero_one: bool,
) -> Integer {
    let mut words = vec![0; bits.div_ceil(64)];
    let mask = u64::MAX >> ((64 - bits % 64) % 64);
    loop {
        for v in &mut words {
            *v = word()
        }
        *words.last_mut().unwrap() &= mask;
        let a = Integer::from_limbs(&words);
        if (!exclude_zero_one || a.bits() >= 2) && &a < end {
            return a;
        }
    }
}
/// Independent uniform draw in [0, end), using buffered OS words and rejection.
pub(crate) fn below(end: &Integer) -> Integer {
    assert!(end.bits() != 0 && !end.negative());
    OS.with_borrow_mut(|source| interval(|| source.word(), end.bits(), end, false))
}
fn wide_from(word: impl FnMut() -> u64, bits: usize, end: &Integer) -> Integer {
    interval(word, bits, end, true)
}
// end is N-1, the exclusive upper endpoint.
pub(crate) fn wide(bits: usize, end: &Integer) -> Integer {
    OS.with_borrow_mut(|source| wide_from(|| source.word(), bits, end))
}

#[cfg(test)]
mod tests {
    use super::*;
    fn sieve(limit: usize) -> Vec<bool> {
        let mut flags = vec![true; limit + 1];
        flags[..2].fill(false);
        for i in 2..=limit.isqrt() {
            if flags[i] {
                for j in (i * i..=limit).step_by(i) {
                    flags[j] = false
                }
            }
        }
        flags
    }
    #[test]
    fn native_word_test_matches_sieves_and_strong_pseudoprimes() {
        let flags = sieve(1_000_000);
        for (n, &expected) in flags.iter().enumerate() {
            assert_eq!(is_prime_u64(n as u64), expected, "{n}");
        }
        // Segmented sieve crossing 2^32. Every composite here has a
        // factor below 65538, safely inside the small sieve above.
        let start = (1u64 << 32) - 32_768;
        let mut segment = vec![true; 65_536];
        for (p, _) in flags.iter().enumerate().take(65_538).filter(|(_, v)| **v) {
            let first = start.next_multiple_of(p as u64) - start;
            for j in (first as usize..segment.len()).step_by(p) {
                segment[j] = false
            }
        }
        for (i, expected) in segment.into_iter().enumerate() {
            assert_eq!(is_prime_u64(start + i as u64), expected);
        }
        for composite in [
            2047,
            1_373_653,
            25_326_001,
            3_215_031_751,
            2_152_302_898_747,
            3_474_749_660_383,
            341_550_071_728_321,
            3_825_123_056_546_413_051,
            u64::MAX,
        ] {
            assert!(!is_prime_u64(composite), "{composite}");
        }
        assert!(is_prime_u64(18_446_744_073_709_551_557));
    }

    #[test]
    fn scaled_three_word_law() {
        const T: u64 = 32;
        let primes: Vec<u64> = (3..T).filter(|&v| is_prime_u64(v)).collect();
        let weight = |p: u64| (T - p).pow(3) - (T - p - 1).pow(3);
        // Exhaust the triples through the production sampler. Following a rejected
        // triple, the sentinel triple always yields 3. The call count distinguishes it.
        let mut counts = [0u64; T as usize];
        for a in 0..T {
            for b in 0..T {
                for c in 0..T {
                    let mut triple = [a, b, c].into_iter().chain(std::iter::repeat(3));
                    let mut used = 0;
                    let m = prime_from(|| {
                        used += 1;
                        triple.next().unwrap()
                    });
                    if used == 3 {
                        counts[m as usize] += 1
                    }
                }
            }
        }
        for &p in &primes {
            assert_eq!(counts[p as usize], weight(p))
        }
        let sum: u64 = primes.iter().map(|&p| weight(p)).sum();
        // Seeded uniform-word simulation exercises the rejection loop rather
        // than generating directly from the expected prime weights.
        let mut state = 0x7123_679a_6b5d_4321u64;
        counts.fill(0);
        for _ in 0..200_000 {
            let p = prime_from(|| {
                state ^= state << 13;
                state ^= state >> 7;
                state ^= state << 17;
                state >> (64 - 5)
            });
            counts[p as usize] += 1;
        }
        let chi2: f64 = primes
            .iter()
            .map(|&p| {
                let expected = 200_000.0 * weight(p) as f64 / sum as f64;
                (counts[p as usize] as f64 - expected).powi(2) / expected
            })
            .sum();
        assert!(chi2 < 40.0, "chi square {chi2}");
        println!(
            "scaled T=32, 200000 accepted samples, chi-square={chi2:.6}, df={}",
            primes.len() - 1
        );
    }
    #[test]
    fn wide_rejects_both_ends_and_masks_unused_bits() {
        for k in 2..=17 {
            let mut words = [0, 1, 18, 19, 31, u64::MAX - 31 + k].into_iter();
            assert_eq!(
                wide_from(|| words.next().unwrap(), 5, &Integer::from_u64(18)).limbs(),
                &[k]
            );
        }
    }
}
