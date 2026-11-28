use grhprime::{Bases, Config, Integer, Method, Schedule, Verdict, check};
use std::ffi::c_int;

// A read-only GMP view of independently generated input limbs. Each view is valid
// for the duration of the call, and the test reads no data through the crate's
// parsing, prescreens, sampler, power routines, or baseline dispatch.
#[repr(C)]
struct ReadOnlyInteger {
    alloc: c_int,
    size: c_int,
    limbs: *const u64,
}
unsafe extern "C" {
    fn __gmpz_probab_prime_p(n: *const ReadOnlyInteger, reps: c_int) -> c_int;
}
fn reference(words: &[u64]) -> bool {
    let n = ReadOnlyInteger {
        alloc: 0,
        size: words.len().try_into().unwrap(),
        limbs: words.as_ptr(),
    };
    unsafe { __gmpz_probab_prime_p(&n, 31) != 0 }
}

// Input generation is reproducible. All witness selection uses the library's OS source.
fn next_word(state: &mut u64) -> u64 {
    *state = state.wrapping_add(0x9e3779b97f4a7c15);
    let mut z = *state;
    z = (z ^ (z >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94d049bb133111eb);
    z ^ (z >> 31)
}

fn differential_method(bits: usize, count: usize, method: Method) {
    let cfg = Config {
        method,
        ..Config::default()
    };
    let seed = 0x4e6f_7620_3230_3236 ^ (bits as u64);
    let mut state = seed;
    let mut words = vec![0_u64; bits.div_ceil(64)];
    let high_bit = 1u64 << ((bits - 1) % 64);
    let mut positive = 0;
    let mut branches = [0; 3];
    let mut accepted = [0; 3];
    let mut branch_counts = std::collections::BTreeMap::new();
    for index in 0..count {
        words.iter_mut().for_each(|v| *v = next_word(&mut state));
        let top = words.last_mut().unwrap();
        *top = (*top & (high_bit - 1)) | high_bit;
        words[0] |= 1;
        let is_positive = reference(&words);
        let result = check(&Integer::from_limbs(&words), &cfg);
        *branch_counts.entry(result.branch).or_insert(0usize) += 1;
        assert_eq!(
            result.verdict != Verdict::Composite,
            is_positive,
            "bits={bits} index={index} seed={seed:#x} limbs={words:x?}"
        );
        positive += usize::from(is_positive);
        if let Some(slot) = ["Phi8", "Phi4", "S7"]
            .iter()
            .position(|&b| b == result.branch)
        {
            branches[slot] += 1;
            accepted[slot] += usize::from(is_positive);
        }
    }
    if count >= 100_000 && bits > 64 && method == Method::Ours {
        assert!(branches.iter().all(|&n| n > 0));
    }
    println!("method={method:?} bits={bits} branches={branch_counts:?}");
    println!(
        "audit,{bits},{count},{seed:#018x},{positive},{},{},{},{},{},{},0",
        branches[0], branches[1], branches[2], accepted[0], accepted[1], accepted[2]
    );
}

fn differential(bits: usize, count: usize) {
    differential_method(bits, count, Method::Ours);
}

#[test]
#[ignore = "complete production decisions against independent GMP on seeded odd inputs"]
fn frobenius_random_census() {
    for method in [Method::Sqft3, Method::Rqft, Method::Best] {
        for bits in [768, 1024, 2048] {
            differential_method(bits, 100_000, method);
        }
    }
}

#[test]
fn random_odd_smoke() {
    for bits in [64, 65, 128, 767, 768, 1024] {
        differential(bits, 64);
    }
}

#[test]
#[ignore = "100000 random odd inputs per width; reproducible extended audit"]
fn random_odd_census() {
    let widths =
        std::env::var("GRH_AUDIT_BITS").unwrap_or_else(|_| "64,65,128,768,1024,2048,4096".into());
    println!(
        "audit,bits,count,input_seed,gmp_positive,phi8_run,phi4_run,s7_run,phi8_positive,phi4_positive,s7_positive,disagreements"
    );
    for width in widths.split(',') {
        differential(width.parse().unwrap(), 100_000);
    }
}

#[test]
fn regression_fixtures_and_screens() {
    for line in include_str!("../evidence/verdict_fixtures.tsv").lines() {
        let mut columns = line.split('\t');
        let kind = columns.next().unwrap();
        let branch = columns.next().unwrap();
        let n = Integer::parse(columns.next().unwrap()).unwrap();
        for bases in [Bases::Short, Bases::Wide] {
            let cfg = Config {
                method: Method::Ours,
                bases,
                ..Default::default()
            };
            let first = check(&n, &cfg);
            assert_eq!(first.branch, branch, "{kind}");
            match kind {
                "exact_prime" => assert_eq!(first.verdict, Verdict::Prime),
                "certified_prime" => {
                    assert_eq!(first.verdict, Verdict::ProbablePrime);
                    assert_eq!(first.rounds_run, 3);
                }
                "first_fails" => {
                    assert_eq!(first.verdict, Verdict::Composite);
                    assert_eq!(first.rounds_run, 1);
                    for schedule in [Schedule::Gated, Schedule::Eager] {
                        let cfg = Config {
                            method: Method::Ours,
                            bases,
                            threads: 2,
                            schedule,
                            ..Default::default()
                        };
                        let outcome = check(&n, &cfg);
                        assert_eq!(outcome.verdict, Verdict::Composite);
                        let expected = match (schedule, branch) {
                            (Schedule::Gated, _) => 1,
                            (_, "Phi8") => 3,
                            _ => 4,
                        };
                        assert_eq!(outcome.rounds_run, expected);
                    }
                }
                "strong397" | "three_primes" => {
                    // A legal random false pass should not make the quick regression suite flaky.
                    let rejected = first.verdict == Verdict::Composite
                        || (0..3).any(|_| check(&n, &cfg).verdict == Verdict::Composite);
                    assert!(
                        rejected,
                        "all four independent runs passed the {kind} composite"
                    );
                }
                _ => assert_eq!(first.verdict, Verdict::Composite, "{kind}"),
            }
        }
    }
}

#[test]
fn all_branches_and_schedules_on_certified_inputs() {
    let primes = [
        (include_str!("../bench/fixtures/1024-phi8.txt"), "Phi8", 3),
        (include_str!("../bench/fixtures/1024-phi4.txt"), "Phi4", 4),
        (include_str!("../bench/fixtures/1024-s7.txt"), "S7", 7),
    ];
    for (decimal, branch, rounds) in primes {
        let n = Integer::parse(decimal).unwrap();
        for bases in [Bases::Short, Bases::Wide] {
            for schedule in [Schedule::Eager, Schedule::Gated] {
                for threads in [1, 2] {
                    let cfg = Config {
                        method: Method::Ours,
                        bases,
                        schedule,
                        threads,
                        ..Default::default()
                    };
                    let outcome = check(&n, &cfg);
                    assert_eq!(outcome.verdict, Verdict::ProbablePrime);
                    assert_eq!(outcome.branch, branch);
                    assert_eq!(outcome.rounds_run, rounds);
                    assert_eq!(outcome.rounds.len(), rounds);
                    assert_eq!(outcome.worker_cpu_ns.len(), threads);
                    assert_eq!(
                        outcome.cpu_ns,
                        outcome.serial_cpu_ns + outcome.worker_cpu_ns.iter().sum::<u64>()
                    );
                    assert_eq!(
                        outcome.critical_path_ns,
                        outcome.serial_cpu_ns + outcome.worker_cpu_ns.iter().max().unwrap()
                    );
                }
            }
        }
    }
}

#[test]
fn exact_word_census() {
    // The least strong pseudoprime to all twelve bases exceeds 2^64.
    // Theorem 1.1, https://doi.org/10.1090/mcom/3134 .
    const BASES: [u128; 12] = [2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37];
    let mut seed = 0x4e6f_7620_3230_3236_u64 ^ 64;
    let mut primes = 0;
    for _ in 0..100_000 {
        let word = next_word(&mut seed) | (1u64 << 63) | 1;
        let n = u128::from(word);
        let s = (n - 1).trailing_zeros();
        let expected = BASES.iter().all(|&base| {
            let mut e = (n - 1) >> s;
            let mut a = base;
            let mut x = 1;
            while e != 0 {
                if e & 1 == 1 {
                    x = x * a % n;
                }
                a = a * a % n;
                e >>= 1;
            }
            if x == 1 || x == n - 1 {
                return true;
            }
            for _ in 1..s {
                x = x * x % n;
                if x == n - 1 {
                    return true;
                }
            }
            false
        });
        let verdict = check(&Integer::from_u64(word), &Config::default()).verdict;
        assert_eq!(
            verdict,
            if expected {
                Verdict::Prime
            } else {
                Verdict::Composite
            },
            "{word}"
        );
        primes += usize::from(expected);
    }
    println!(
        "independent exact word test: 100000 odd 64-bit inputs, {primes} prime, 0 disagreements"
    );
}

// Generate seeded, fixed-width odd candidates and retain those with factor 3.
// Because 2^64 = 1 mod 3, the limb sum independently verifies each divisor.
fn screened_census(bits: usize, requested: usize) {
    let seed = 0xa1b2_c3d4_3230_3236_u64 ^ bits as u64;
    let mut state = seed;
    let mut words = vec![0u64; bits.div_ceil(64)];
    let high_bit = 1u64 << ((bits - 1) % 64);
    let mut count = 0;
    let mut attempts = 0;
    let mut residues = [0; 3];
    while count < requested {
        words.iter_mut().for_each(|v| *v = next_word(&mut state));
        let top = words.last_mut().unwrap();
        *top = (*top & (high_bit - 1)) | high_bit;
        words[0] |= 1;
        attempts += 1;
        if words.iter().map(|&x| u128::from(x)).sum::<u128>() % 3 != 0 {
            continue;
        }
        assert!(!reference(&words));
        let n = Integer::from_limbs(&words);
        assert_eq!(n.bits(), bits);
        let outcome = check(&n, &Config::default());
        assert_eq!(outcome.branch, "trial");
        assert_eq!(outcome.verdict, Verdict::Composite);
        assert_eq!(outcome.rounds_run, 0);
        let slot = match words[0] % 8 {
            1 => 0,
            5 => 1,
            _ => 2,
        };
        residues[slot] += 1;
        count += 1;
    }
    println!(
        "screened,bits={bits},count={count},attempts={attempts},seed={seed:#018x},mod1of8={},mod5of8={},mod3of4={},trial={count},disagreements=0",
        residues[0], residues[1], residues[2]
    );
}

#[test]
#[ignore = "100000 per large width, with separately counted unrestricted and factor-three strata"]
fn large_width_census() {
    for bits in [8192, 16384] {
        screened_census(bits, 99_488);
        differential(bits, 512);
    }
    screened_census(131_073, 100_000);
}

#[test]
#[ignore = "one full 131073-bit wide witness per residue class, with independent GMP agreement"]
fn mandatory_wide_unplanted_branches() {
    std::thread::scope(|scope| {
        for (branch, mask, residue) in [("Phi8", 7, 1), ("Phi4", 7, 5), ("S7", 3, 3)] {
            scope.spawn(move || {
                let seed = 0x726f_756e_6432_0000_u64 | residue;
                let mut state = seed;
                let mut words = vec![0u64; 2049];
                words[2048] = 1;
                let cfg = Config { method: Method::Ours, bases: Bases::Short, threads: 1, ..Default::default() };
                for attempt in 1u64.. {
                    for word in &mut words[..2048] { *word = next_word(&mut state); }
                    words[0] = (words[0] & !mask) | residue;
                    let n = Integer::from_limbs(&words);
                    assert_eq!(n.bits(), 131_073);
                    println!("begin,{branch},seed={seed:#018x},attempt={attempt}");
                    let expected = reference(&words);
                    let result = check(&n, &cfg);
                    assert_eq!(result.verdict != Verdict::Composite, expected, "{branch} input seed={seed:#018x}, attempt={attempt}");
                    let full_power = result.rounds.iter().any(|round| round.pow_ns > 0);
                    println!("result,{branch},seed={seed:#018x},attempt={attempt},gmp_positive={expected},verdict={},route={},bases={},rounds={},full_power={full_power}",result.verdict.as_str(),result.branch,result.bases,result.rounds_run);
                    if result.rounds_run > 0 {
                        assert_eq!(result.branch, branch);
                        assert_eq!(result.bases, "wide");
                    }
                    if full_power { return; }
                }
            });
        }
    });
}
