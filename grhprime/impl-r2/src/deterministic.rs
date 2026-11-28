//! Strong tests at every prime through a certified one-limb cutoff.
use super::{Integer, Outcome, Verdict, Witnesses, cpu, is_prime_u64};
use std::sync::atomic::{AtomicBool, Ordering};

// Each segment contains 256 consecutive odd candidates. Small segments let
// several workers share even the smallest inputs above the exact word path.
const ODDS: usize = 256;
const STRIDE: u64 = 2 * ODDS as u64;
const SIEVE_ROOT: u64 = 65_535;

fn visit_segment(low: u64, high: u64, primes: &[u64], mut visit: impl FnMut(u64) -> bool) -> bool {
    let len = ((high - low) / 2 + 1) as usize;
    let mut composite = [false; ODDS];
    for &p in primes {
        if p * p > high {
            break;
        }
        // Work in two limbs while rounding the multiple at the top endpoint.
        let word = u128::from(p);
        let mut first = (u128::from(low).div_ceil(word) * word).max(word * word);
        if first.is_multiple_of(2) {
            first += word;
        }
        if first <= u128::from(high) {
            let index = ((first as u64 - low) / 2) as usize;
            for slot in (index..len).step_by(p as usize) {
                composite[slot] = true;
            }
        }
    }
    for (i, &marked) in composite[..len].iter().enumerate() {
        let a = low + 2 * i as u64;
        if !marked && (a <= SIEVE_ROOT * SIEVE_ROOT || is_prime_u64(a)) && !visit(a) {
            return false;
        }
    }
    true
}

pub(super) fn prove(w: &Witnesses<'_>, limit: u64, threads: usize) -> Outcome {
    let kernel = w.kernel.as_ref().expect("deterministic word-base kernel");
    let test = |a, residue: &mut [u64]| {
        kernel.pow_limb(a, w.e.limbs(), residue);
        w.strong_pass(Integer::from_limbs(residue))
    };
    let mut result = Outcome::new(Verdict::Prime, "miller", "all_primes", Some(0.0));
    result.prime_base_limit = Some(limit);
    let primes: Vec<u64> = (3..=limit.isqrt().min(SIEVE_ROOT))
        .step_by(2)
        .filter(|&p| is_prime_u64(p))
        .collect();
    // Two was excluded by the even screen. Establish the theorem's
    // small-factor hypothesis for every odd prime before testing any bases.
    for low in (3..=limit).step_by(STRIDE as usize) {
        let high = limit.min(low.saturating_add(STRIDE - 2));
        if !visit_segment(low, high, &primes, |p| w.n.mod_word(p) != 0) {
            result.verdict = Verdict::Composite;
            result.branch = "trial_log_squared";
            return result;
        }
    }
    result.rounds_run = 1;
    if !test(2, &mut vec![0; kernel.limbs()]) {
        result.verdict = Verdict::Composite;
        return result;
    }
    let workers = threads.clamp(1, 4);
    let failed = AtomicBool::new(false);
    let worker = |lane: usize| {
        let mut count = 0usize;
        let mut residue = vec![0; kernel.limbs()];
        let mut low = 3 + STRIDE * lane as u64;
        while low <= limit && !failed.load(Ordering::Relaxed) {
            let high = limit.min(low.saturating_add(STRIDE - 2));
            let passed = visit_segment(low, high, &primes, |a| {
                if failed.load(Ordering::Relaxed) {
                    return false;
                }
                count += 1;
                if !test(a, &mut residue) {
                    failed.store(true, Ordering::Relaxed);
                    return false;
                }
                true
            });
            if !passed {
                break;
            }
            let Some(next) = low.checked_add(STRIDE * workers as u64) else {
                break;
            };
            low = next;
        }
        count
    };
    std::thread::scope(|scope| {
        let jobs: Vec<_> = (1..workers)
            .map(|lane| {
                let work = &worker;
                scope.spawn(move || {
                    let t = cpu();
                    let n = work(lane);
                    (n, cpu() - t)
                })
            })
            .collect();
        let t = cpu();
        result.rounds_run += worker(0);
        result.worker_cpu_ns.push(cpu() - t);
        for job in jobs {
            let (count, work) = job.join().expect("prime-base worker");
            result.rounds_run += count;
            result.worker_cpu_ns.push(work);
        }
    });
    if failed.load(Ordering::Relaxed) {
        result.verdict = Verdict::Composite;
    }
    result
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Config, Method, try_check};

    #[test]
    fn deterministic_decisions_and_base_counts() {
        let prime = Integer::parse("618970019642690137449562111").unwrap(); // 2^89−1
        let limit = prime.grh_prime_base_bound().unwrap();
        assert_eq!(limit, 3806);
        assert_eq!(Integer::from_u64(2999).grh_prime_base_bound(), None);
        assert_eq!(Integer::from_u64(3000).grh_prime_base_bound(), Some(65));
        let count = (2..=limit).filter(|&p| is_prime_u64(p)).count();
        for threads in [1, 2] {
            let cfg = Config {
                method: Method::Deterministic,
                threads,
                ..Config::default()
            };
            let out = try_check(&prime, &cfg).unwrap();
            assert_eq!((out.verdict, out.rounds_run), (Verdict::Prime, count));
            assert_eq!(out.prime_base_limit, Some(limit));
            assert!(out.json().contains(r#""bound_basis":"GRH""#));
        }
        let cfg = Config {
            method: Method::Deterministic,
            ..Config::default()
        };
        for (value, verdict, branch, count) in [
            ("997", Verdict::Prime, "exact", 0),
            // 4294967311 cubed survives all four pre-screens.
            (
                "79228163344367823809576701231",
                Verdict::Composite,
                "perfect_power",
                0,
            ),
            (
                "1009000000000000009081",
                Verdict::Composite,
                "trial_log_squared",
                0,
            ),
            // 193707721 * 761838257287 passes at 2 and fails at 3.
            ("147573952589676412927", Verdict::Composite, "miller", 2),
        ] {
            let out = try_check(&Integer::parse(value).unwrap(), &cfg).unwrap();
            assert_eq!(
                (out.verdict, out.branch, out.rounds_run),
                (verdict, branch, count)
            );
            assert!(!out.json().contains("bound_basis"));
        }
    }

    #[test]
    fn segments_cover_small_primes_and_the_last_word() {
        let limit = 4000u64;
        let primes: Vec<_> = (3..=limit.isqrt())
            .step_by(2)
            .filter(|&p| is_prime_u64(p))
            .collect();
        let mut got = vec![2];
        for lo in (3..=limit).step_by(STRIDE as usize) {
            assert!(visit_segment(
                lo,
                limit.min(lo + STRIDE - 2),
                &primes,
                |a| {
                    got.push(a);
                    true
                }
            ));
        }
        assert_eq!(
            got,
            (2..=limit).filter(|&n| is_prime_u64(n)).collect::<Vec<_>>()
        );
        let last = u64::MAX;
        let mut got = Vec::new();
        visit_segment(last - 510, last, &[3, 5], |a| {
            got.push(a);
            true
        });
        assert_eq!(
            got,
            (last - 510..=last)
                .filter(|&n| is_prime_u64(n))
                .collect::<Vec<_>>()
        );
    }
}
