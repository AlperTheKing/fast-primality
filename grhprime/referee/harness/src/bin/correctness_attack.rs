use grhprime::{Bases, Config, Integer, Kernel, Method, Schedule, Verdict, check, try_check};
use referee_harness::{load_average, load_corpus};
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::io::{BufRead, BufReader, BufWriter, Write};
use std::path::Path;
use std::sync::atomic::{AtomicUsize, Ordering};
use std::time::Instant;

fn all_methods() -> Vec<(&'static str, Config)> {
    vec![
        ("best", Config { method: Method::Best, bases: Bases::Auto, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }),
        ("ours-short", Config { method: Method::Ours, bases: Bases::Short, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }),
        ("ours-wide", Config { method: Method::Ours, bases: Bases::Wide, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }),
        ("ours-ref", Config { method: Method::Ours, bases: Bases::Short, kernel: Kernel::Ref, threads: 1, schedule: Schedule::Gated }),
        ("sqft3", Config { method: Method::Sqft3, bases: Bases::Auto, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }),
        ("rqft", Config { method: Method::Rqft, bases: Bases::Auto, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }),
        ("mr7", Config { method: Method::Mr7, bases: Bases::Wide, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }),
        ("mr7-neon", Config { method: Method::Mr7Neon, bases: Bases::Wide, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }),
        ("gmp24", Config { method: Method::Gmp24, bases: Bases::Auto, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }),
        ("gmp31", Config { method: Method::Gmp31, bases: Bases::Auto, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }),
        ("flint", Config { method: Method::Flint, bases: Bases::Auto, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }),
    ]
}

fn parse_jsonl_field<'a>(line: &'a str, key: &str) -> Option<&'a str> {
    let needle = format!("\"{key}\":");
    let pos = line.find(&needle)?;
    let rest = &line[pos + needle.len()..];
    if let Some(s) = rest.strip_prefix('"') {
        let end = s.find('"')?;
        Some(&s[..end])
    } else {
        let end = rest.find([',', '}']).unwrap_or(rest.len());
        Some(rest[..end].trim())
    }
}

fn main() {
    let t0 = Instant::now();
    let load0 = load_average();
    fs::create_dir_all("../results").unwrap();
    let skip_corpora = std::env::args().any(|a| a == "--part2" || a == "--part3");
    let part3_only = std::env::args().any(|a| a == "--part3");
    let out_path = if part3_only {
        "../results/correctness_part3.txt"
    } else if skip_corpora {
        "../results/correctness_part2.txt"
    } else {
        "../results/correctness_attack.txt"
    };
    let mut log = BufWriter::new(File::create(out_path).unwrap());

    macro_rules! logln {
        ($($arg:tt)*) => {{
            let s = format!($($arg)*);
            println!("{s}");
            writeln!(log, "{s}").unwrap();
            log.flush().unwrap();
        }};
    }

    logln!("=== REFEREE ADVERSARIAL CORRECTNESS AUDIT ===");
    logln!("load_start={load0:?}");

    let methods = all_methods();
    let mut prime_rejections = 0usize;
    let mut total_prime_tests = 0usize;
    let mut composite_false_passes: BTreeMap<(&'static str, String), (usize, usize)> = BTreeMap::new();

    if !skip_corpora {

    // =========================================================================
    // 1. ALL 127 RECORDS OF ../bench/vectors/ (copied to vectors/)
    // =========================================================================
    logln!("\n=== 1. Vector corpus (127 records from ../bench/vectors/) ===");
    let jsonl_files = [
        ("primes.jsonl", true),
        ("semiprimes.jsonl", false),
        ("families.jsonl", false),
        ("kfamily.jsonl", false),
        ("carmichael.jsonl", false),
        ("prime_powers.jsonl", false),
        ("psi.jsonl", false),
    ];
    let mut vec_count = 0usize;
    let mut vec_primes = 0usize;
    let mut vec_comps = 0usize;
    for (fname, is_prime) in jsonl_files {
        let path = Path::new("../vectors").join(fname);
        let file = BufReader::new(File::open(&path).expect("open vector jsonl"));
        for line in file.lines() {
            let line = line.unwrap();
            if line.trim().is_empty() {
                continue;
            }
            let id = parse_jsonl_field(&line, "id").unwrap().to_string();
            let bits: usize = parse_jsonl_field(&line, "bits").unwrap().parse().unwrap();
            let hex = parse_jsonl_field(&line, "hex").unwrap();
            let n = Integer::parse(&format!("0x{hex}")).unwrap();
            assert_eq!(n.bits(), bits, "bit length mismatch on {id}");
            vec_count += 1;
            if is_prime {
                vec_primes += 1;
            } else {
                vec_comps += 1;
            }
            let reps = if is_prime {
                if bits <= 2048 { 10 } else if bits <= 4096 { 4 } else if bits <= 8192 { 2 } else { 1 }
            } else if bits <= 2048 {
                5
            } else {
                2
            };
            for (mname, cfg) in &methods {
                // Skip slow ours-ref at >= 8192 bits (just 1 rep at 4096)
                if *mname == "ours-ref" && bits > 4096 {
                    continue;
                }
                let r_eff = if *mname == "ours-ref" && bits == 4096 { 1 } else { reps };
                for rep in 0..r_eff {
                    let out = check(&n, cfg);
                    if is_prime {
                        total_prime_tests += 1;
                        if out.verdict == Verdict::Composite {
                            prime_rejections += 1;
                            logln!("CRITICAL PRIME REJECTION: id={id} bits={bits} method={mname} rep={rep} branch={} verdict={:?}", out.branch, out.verdict);
                        }
                    } else {
                        let e = composite_false_passes.entry((mname, id.clone())).or_insert((0, 0));
                        e.1 += 1;
                        if out.verdict != Verdict::Composite {
                            e.0 += 1;
                            logln!("COMPOSITE ACCEPTED: id={id} bits={bits} method={mname} rep={rep} branch={} verdict={:?}", out.branch, out.verdict);
                        }
                    }
                }
            }
        }
    }
    logln!("vectors checked: total={vec_count} (primes={vec_primes}, composites={vec_comps}), prime_tests={total_prime_tests}, prime_rejections={prime_rejections}");
    assert_eq!(vec_count, 127);

    // =========================================================================
    // 2. ALL 114 RECORDS OF crate/bench/corpus/
    // =========================================================================
    logln!("\n=== 2. Benchmark corpus (114 records from crate/bench/corpus/) ===");
    let corpus_dir = Path::new("../crate/bench/corpus");
    let mut corp_total = 0usize;
    let mut corp_primes = 0usize;
    let mut corp_comps = 0usize;
    let mut corp_prime_tests = 0usize;
    let mut corp_comp_pass = 0usize;
    for bits in [512, 768, 1024, 1536, 2048, 3072, 4096, 8192, 16384] {
        let inputs = load_corpus(corpus_dir, bits);
        for inp in &inputs {
            corp_total += 1;
            if inp.prime { corp_primes += 1; } else { corp_comps += 1; }
            let reps = if bits <= 2048 { 8 } else if bits <= 4096 { 3 } else if bits <= 8192 { 2 } else { 1 };
            for (mname, cfg) in &methods {
                if *mname == "ours-ref" && bits > 4096 { continue; }
                let r_eff = if *mname == "ours-ref" && bits >= 3072 { 1 } else { reps };
                for rep in 0..r_eff {
                    let out = check(&inp.n, cfg);
                    if inp.prime {
                        corp_prime_tests += 1;
                        total_prime_tests += 1;
                        if out.verdict == Verdict::Composite {
                            prime_rejections += 1;
                            logln!("CRITICAL CORPUS PRIME REJECTION: file={} bits={bits} method={mname} rep={rep} branch={}", inp.file, out.branch);
                        }
                    } else if out.verdict != Verdict::Composite {
                        corp_comp_pass += 1;
                        logln!("CORPUS COMPOSITE ACCEPTED: file={} bits={bits} method={mname} rep={rep} branch={}", inp.file, out.branch);
                    }
                }
            }
        }
    }
    logln!("corpus checked: total={corp_total} (primes={corp_primes}, composites={corp_comps}), prime_tests={corp_prime_tests}, prime_rejections={prime_rejections}, comp_false_passes={corp_comp_pass}");
    assert_eq!(corp_total, 114);

    // =========================================================================
    // 3. SPECIAL PRIMES & EDGE CASES
    // =========================================================================
    logln!("\n=== 3. Special primes, primes just above 2^64, Mersenne, high-v3, large-c, boundaries ===");
    let mut special_primes: Vec<(String, Integer)> = Vec::new();

    // 3a. Primes just above 2^64 (first 24 primes above 2^64, covering every mod-24 class)
    {
        let mut cand = Integer::parse("18446744073709551617").unwrap(); // 2^64 + 1
        let mut found = 0usize;
        while found < 24 {
            let out = check(&cand, &Config { method: Method::Gmp31, ..Default::default() });
            if out.verdict != Verdict::Composite {
                // Verify with FLINT and deterministic Miller too!
                let det = try_check(&cand, &Config { method: Method::Deterministic, ..Default::default() }).unwrap();
                assert_eq!(det.verdict, Verdict::Prime, "Miller disagreed on 65-bit prime");
                special_primes.push((format!("above_2p64_{found}_mod8_{}", cand.limbs()[0] & 7), Integer::from_limbs(cand.limbs())));
                found += 1;
            }
            cand = Integer::parse(&format!("{}", {
                // cand += 2 via limb arithmetic
                let mut l = cand.limbs().to_vec();
                let (v, cy) = l[0].overflowing_add(2);
                l[0] = v;
                if cy { l[1] += 1; }
                // convert via hex
                format!("0x{:x}{:016x}", l[1], l[0])
            })).unwrap();
        }
    }

    // 3b. Mersenne primes 2^p - 1 (all s7 / 7 mod 8, v2(N+1) = p -> t = 0 in RQFT!)
    for p in [89usize, 107, 127, 521, 607, 1279, 2203, 2281] {
        let mut limbs = vec![u64::MAX; p / 64];
        let rem = p % 64;
        if rem > 0 {
            limbs.push((1u64 << rem) - 1);
        }
        special_primes.push((format!("mersenne_M{p}"), Integer::from_limbs(&limbs)));
    }

    // 3c. High v3(N-1) and v3(N+1) primes: k * 3^u +- 1 (hits tiny s >> 3 and deep cubic chains in SQFT3!)
    for (label, s) in [
        ("high_v3_plus_1", "1053122916685571866979180276836704323188950954005491112543109775361"), // 2*3^139 + 1? let's check via miller/gmp31
    ] {
        let _ = (label, s);
    }
    // Search small k * 3^u +- 1 for u in [45, 80, 120, 200]
    {
        for u in [45u32, 80, 130, 200] {
            // Compute 3^u using big decimal via repeated mul in Integer? We can build via limbs using simple base-2^64 loop
            let mut pow3 = vec![1u64];
            for _ in 0..u {
                let mut cy = 0u128;
                for w in &mut pow3 {
                    let v = (*w as u128) * 3 + cy;
                    *w = v as u64;
                    cy = v >> 64;
                }
                if cy > 0 { pow3.push(cy as u64); }
            }
            for sign in [1i64, -1i64] {
                for k in (2u64..2000).step_by(2) {
                    let mut limbs = pow3.clone();
                    let mut cy = 0u128;
                    for w in &mut limbs {
                        let v = (*w as u128) * (k as u128) + cy;
                        *w = v as u64;
                        cy = v >> 64;
                    }
                    if cy > 0 { limbs.push(cy as u64); }
                    if sign == 1 {
                        limbs[0] = limbs[0].wrapping_add(1);
                    } else {
                        // k*3^u is even >= 2, so limbs[0] >= 2 or borrow
                        let mut bw = 1u64;
                        for w in &mut limbs {
                            let (d, b) = w.overflowing_sub(bw);
                            *w = d;
                            bw = b as u64;
                            if bw == 0 { break; }
                        }
                        while limbs.last() == Some(&0) { limbs.pop(); }
                    }
                    let cand = Integer::from_limbs(&limbs);
                    if cand.bits() <= 64 { continue; }
                    if check(&cand, &Config { method: Method::Gmp31, ..Default::default() }).verdict != Verdict::Composite {
                        special_primes.push((
                            format!("high_v3_{k}x3p{u}_{}", if sign > 0 { "plus1" } else { "minus1" }),
                            cand,
                        ));
                        break;
                    }
                }
            }
        }
    }

    // 3d. Proth primes k * 2^m + 1 (high v2(N-1)!)
    for m in [64usize, 128, 512, 1024, 2048] {
        for k in (1u64..5000).step_by(2) {
            let mut limbs = vec![0u64; m / 64 + 1];
            limbs[m / 64] = k << (m % 64);
            limbs[0] |= 1;
            let cand = Integer::from_limbs(&limbs);
            if check(&cand, &Config { method: Method::Gmp31, ..Default::default() }).verdict != Verdict::Composite {
                special_primes.push((format!("proth_{k}x2p{m}_plus1"), cand));
                break;
            }
        }
    }

    // 3e. Primes N = 1 mod 8 with large least quadratic non-residue c (forces SQFT3 parameter() search past small primes!)
    {
        // Construct N = 1 mod 8 that is a QR mod 3, 5, 7, 11, 13, 17, 19, 23, 29 (all = 1 mod p -> N = 1 mod 8*3*5*7*11*13*17*19*23*29)
        let modulus: u128 = 8 * 3 * 5 * 7 * 11 * 13 * 17 * 19 * 23 * 29; // ~5.18e10
        let mut found = 0usize;
        for t in 1u128..10000 {
            let val = (1u128 << 65) + t * modulus;
            let n_val = val - (val % modulus) + 1;
            let limbs = [n_val as u64, (n_val >> 64) as u64];
            let cand = Integer::from_limbs(&limbs);
            if check(&cand, &Config { method: Method::Gmp31, ..Default::default() }).verdict != Verdict::Composite {
                let det = try_check(&cand, &Config { method: Method::Deterministic, ..Default::default() }).unwrap();
                assert_eq!(det.verdict, Verdict::Prime);
                special_primes.push((format!("large_nqr_ge31_{found}"), cand));
                found += 1;
                if found >= 4 { break; }
            }
        }
    }

    // Test all special primes across ALL methods (20 reps each!)
    let mut sp_tests = 0usize;
    for (name, p) in &special_primes {
        for (mname, cfg) in &methods {
            for rep in 0..20 {
                let out = check(p, cfg);
                sp_tests += 1;
                total_prime_tests += 1;
                if out.verdict == Verdict::Composite {
                    prime_rejections += 1;
                    logln!("CRITICAL SPECIAL PRIME REJECTION: {name} bits={} method={mname} rep={rep} branch={}", p.bits(), out.branch);
                }
            }
        }
    }
    logln!("special primes checked: {} primes, {} tests, {} rejections", special_primes.len(), sp_tests, prime_rejections);
    } // end if !skip_corpora

    if !part3_only {
    // 3f. Exact small/boundary inputs across ALL methods (including Deterministic!)
    let exact_cases: [(&str, bool); 25] = [
        ("-18446744073709551629", false),
        ("-7", false),
        ("-2", false),
        ("-1", false),
        ("0", false),
        ("1", false),
        ("2", true),
        ("3", true),
        ("4", false),
        ("5", true),
        ("7", true),
        ("9", false),
        ("15", false),
        ("41", true),
        ("997", true),
        ("998", false),
        ("999", false),
        ("1009", true),
        ("49999", true),
        ("50003", false),
        ("50021", true),
        ("18446744073709551557", true),  // 2^64 - 59 (largest 64-bit prime)
        ("18446744073709551615", false), // 2^64 - 1
        ("18446744073709551616", false), // 2^64
        ("18446744073709551617", false), // 2^64 + 1 = F_6 = 274177 * 67280421310721
    ];
    let mut boundary_ok = 0usize;
    for (s, expect_prime) in exact_cases {
        let n = Integer::parse(s).unwrap();
        for (mname, cfg) in &methods {
            let out = check(&n, cfg);
            let got_prime = out.verdict != Verdict::Composite;
            assert_eq!(got_prime, expect_prime, "BOUNDARY FAIL: n={s} method={mname} got={:?} branch={}", out.verdict, out.branch);
            boundary_ok += 1;
        }
        let det = try_check(&n, &Config { method: Method::Deterministic, ..Default::default() }).unwrap();
        assert_eq!(det.verdict != Verdict::Composite, expect_prime, "BOUNDARY FAIL miller: n={s}");
        boundary_ok += 1;
    }
    logln!("exact/boundary tests passed: {boundary_ok}/{} (0 errors)", exact_cases.len() * (methods.len() + 1));

    // =========================================================================
    // 4. ROUTING AT 131071, 131072, 131073 BITS (all 3 odd classes mod 8)
    // =========================================================================
    logln!("\n=== 4. Boundary routing at 131071, 131072, 131073 bits ===");
    for bits in [131_071usize, 131_072, 131_073] {
        for (cname, residue) in [("phi8", 1u64), ("phi4", 5u64), ("s7", 3u64)] {
            // Find an odd integer of exact bit length `bits` with residue mod 8 and no prime factor <= 997,
            // AND not a square/triangular/16N+9, so it executes 1 full witness round and reports actual routing!
            let nlimbs = bits.div_ceil(64);
            let hi_shift = (bits - 1) % 64;
            let mut cand_limbs = vec![0u64; nlimbs];
            cand_limbs[nlimbs - 1] = 1u64 << hi_shift;
            cand_limbs[0] = residue;
            let mut found_n = None;
            for step in 0u64..10000 {
                cand_limbs[0] = residue + 8 * step;
                cand_limbs[1] = 0x1234_5678_9abc_def1u64.wrapping_add(step.wrapping_mul(0x9e37_79b9_7f4a_7c15));
                let n = Integer::from_limbs(&cand_limbs);
                assert_eq!(n.bits(), bits);
                // Quick screen check: run ours-short; if rounds_run >= 1 we passed all screens!
                let o_short = check(&n, &Config { method: Method::Ours, bases: Bases::Short, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated });
                if o_short.rounds_run >= 1 {
                    let o_best = check(&n, &Config { method: Method::Best, bases: Bases::Auto, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated });
                    logln!(
                        "  bits={bits} class={cname}: ours(--bases short) -> bases={} branch={} rounds={} | best -> selected={:?} branch={} bases={} rounds={}",
                        o_short.bases, o_short.branch, o_short.rounds_run,
                        o_best.selected_method, o_best.branch, o_best.bases, o_best.rounds_run
                    );
                    if bits <= 131_072 {
                        assert_eq!(o_short.bases, "short", "expected short bases at {bits} bits");
                    } else {
                        assert_eq!(o_short.bases, "wide", "expected wide fallback at 131073 bits");
                        assert_eq!(o_best.selected_method, Some("sqft3"), "expected best->sqft3 at 131073 bits");
                    }
                    found_n = Some(n);
                    break;
                }
            }
            assert!(found_n.is_some(), "failed to find unscreened {bits}-bit {cname}");
        }
    }

    // =========================================================================
    // 5. EXTREMAL COMPOSITES FALSE-PASS RATES (THEOREMS.md §2.1, §2.2, §4)
    // =========================================================================
    logln!("\n=== 5. Extremal composites false-pass rate stress test (4 threads) ===");
    let extremals: [(&str, &str, &str); 13] = [
        // 3 S7 extremals (all factors 3 mod 4, exact uniform rate 4^-7 = 6.1035e-5)
        ("S7_ext_1", "18482222789491348291", "S7"),
        ("S7_ext_2", "18544244232165345091", "S7"),
        ("S7_ext_3", "18615464349840115759", "S7"),
        // 3 Phi4 extremals (all factors 5 mod 8, exact uniform rate 2^-14 = 6.1035e-5)
        ("Phi4_ext_1", "18473200051539750301", "Phi4"),
        ("Phi4_ext_2", "18489870545298309541", "Phi4"),
        ("Phi4_ext_3", "18545653312514070157", "Phi4"),
        // 3 Phi8 extremals (all factors 1 mod 8 with t_i = s, exact uniform rate 2^-14 = 6.1035e-5)
        ("Phi8_ext_1", "18572076182116041841", "Phi8"),
        ("Phi8_ext_2", "20174599212058811521", "Phi8"),
        ("Phi8_ext_3", "20906854617133152361", "Phi8"),
        // N_1 from THEOREMS.md 3.1 (162-bit 3-prime Carmichael, all factors 3 mod 4)
        ("S7_N1_162b", "3035587040062730345446023790720233628588045268459", "S7"),
        // Unscreened p(4p-3) in Phi4 (rate 2^-15 = 3.05e-5) & prime power p^3 & p^5 above 2^64
        ("p3_65b", "18446759148096417811", "Phi4"), // placeholder, replaced below!
        ("p2_65b", "18446744080643015009", "Phi8"), // placeholder, replaced below!
        ("p2p1_65b", "18446744085865456103", "S7"), // placeholder, replaced below!
    ];

    // Build exact real p^2, p^3, p^5, p(2p-1), p(4p-3) above 2^64
    let mut extra_comps: Vec<(String, Integer, &'static str)> = Vec::new();
    for &(name, dec, cls) in &extremals[..10] {
        extra_comps.push((name.to_string(), Integer::parse(dec).unwrap(), cls));
    }
    // p^2 with p > 2^32 (4294967311 is prime, 7 mod 8 -> p^2 = 1 mod 8)
    {
        let p: u128 = 4_294_967_311;
        let p2 = p * p;
        extra_comps.push(("p2_above2p64".into(), Integer::parse(&p2.to_string()).unwrap(), "square"));
    }
    // p^3 with p > 2^22 (4194319 is prime, 7 mod 8 -> p^3 = 7 mod 8; 4194301? check with is_prime_u64)
    {
        let mut p = 4_194_319u64;
        while !grhprime::is_prime_u64(p) { p += 2; }
        let p3 = (p as u128) * (p as u128) * (p as u128);
        extra_comps.push((format!("p3_{p}"), Integer::parse(&p3.to_string()).unwrap(), "cube"));
    }
    // p(2p-1) with p > 2^32 (both prime, caught by 8N+1 screen in ours, NOT in mr7/rqft/sqft3)
    {
        let mut p = 4_294_967_311u64;
        while !(grhprime::is_prime_u64(p) && grhprime::is_prime_u64(2 * p - 1) && (p & 3) == 3) {
            p += 2;
        }
        let v = (p as u128) * ((2 * p - 1) as u128);
        extra_comps.push((format!("p2p1_{p}"), Integer::parse(&v.to_string()).unwrap(), "triangular"));
    }
    // p(4p-3) with p = 9 mod 16 (N = 1 mod 8, caught by 16N+9 in ours) and p = 5 mod 8 (N = 5 mod 8, NOT caught by screens!)
    {
        let mut p = 2_147_483_657u64; // 9 mod 16
        while !(grhprime::is_prime_u64(p) && grhprime::is_prime_u64(4 * p - 3) && (p & 15) == 9) {
            p += 16;
        }
        let v = (p as u128) * ((4 * p - 3) as u128);
        extra_comps.push((format!("p4p3_phi8_{p}"), Integer::parse(&v.to_string()).unwrap(), "disc16"));

        let mut p2 = 2_147_483_653u64; // 5 mod 8
        while !(grhprime::is_prime_u64(p2) && grhprime::is_prime_u64(4 * p2 - 3) && (p2 & 7) == 5) {
            p2 += 8;
        }
        let v2 = (p2 as u128) * ((4 * p2 - 3) as u128);
        extra_comps.push((format!("p4p3_phi4_{p2}"), Integer::parse(&v2.to_string()).unwrap(), "Phi4_2m15"));
    }

    let rate_methods: [(&str, Config, f64); 6] = [
        ("ours-short", Config { method: Method::Ours, bases: Bases::Short, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }, 6.153e-5),
        ("ours-wide", Config { method: Method::Ours, bases: Bases::Wide, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }, 6.104e-5),
        ("best", Config { method: Method::Best, bases: Bases::Auto, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }, 6.153e-5),
        ("sqft3", Config { method: Method::Sqft3, bases: Bases::Auto, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }, 4.823e-5),
        ("rqft", Config { method: Method::Rqft, bases: Bases::Auto, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }, 3.243e-5),
        ("mr7-neon", Config { method: Method::Mr7Neon, bases: Bases::Wide, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }, 6.104e-5),
    ];

    let trials_per_pair: usize = 200_000;
    logln!("Running {trials_per_pair} trials per (extremal, method) on 4 threads:");
    logln!("name,class,bits,method,passes,trials,rate,bound,z_vs_bound");
    for (name, n, cls) in &extra_comps {
        let trials = if n.bits() > 100 { 40_000 } else { trials_per_pair };
        for (mname, cfg, bound) in &rate_methods {
            let passes = AtomicUsize::new(0);
            let per_t = trials / 4;
            std::thread::scope(|s| {
                for _ in 0..4 {
                    s.spawn(|| {
                        let mut local = 0usize;
                        for _ in 0..per_t {
                            if check(n, cfg).verdict != Verdict::Composite {
                                local += 1;
                            }
                        }
                        passes.fetch_add(local, Ordering::Relaxed);
                    });
                }
            });
            let p = passes.load(Ordering::Relaxed);
            let tot = per_t * 4;
            let rate = p as f64 / tot as f64;
            let sigma = (bound * (1.0 - bound) / tot as f64).sqrt();
            let z = (rate - bound) / sigma;
            logln!("{name},{cls},{},{mname},{p},{tot},{rate:.6e},{bound:.6e},{z:+.2}", n.bits());
            // Flag if > 4 sigma above bound!
            if z > 4.0 {
                logln!("WARNING: {name} on {mname} exceeded proven bound by {z:+.2} sigma!");
            }
        }
    }
    } // end if !part3_only

    // Also verify Arnault's 397-digit Carmichael number (500 reps each)
    {
        let rate_methods: [(&str, Config, f64); 6] = [
            ("ours-short", Config { method: Method::Ours, bases: Bases::Short, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }, 6.153e-5),
            ("ours-wide", Config { method: Method::Ours, bases: Bases::Wide, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }, 6.104e-5),
            ("best", Config { method: Method::Best, bases: Bases::Auto, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }, 6.153e-5),
            ("sqft3", Config { method: Method::Sqft3, bases: Bases::Auto, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }, 4.823e-5),
            ("rqft", Config { method: Method::Rqft, bases: Bases::Auto, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }, 3.243e-5),
            ("mr7-neon", Config { method: Method::Mr7Neon, bases: Bases::Wide, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }, 6.104e-5),
        ];
        let arnault_txt = fs::read_to_string("../vectors/dec/arnault_397.txt").unwrap();
        let arnault = Integer::parse(&arnault_txt).unwrap();
        logln!("\nArnault 397-digit Carmichael ({} bits, 500 reps/method):", arnault.bits());
        for (mname, cfg, _) in &rate_methods {
            let passes = AtomicUsize::new(0);
            std::thread::scope(|s| {
                for _ in 0..4 {
                    s.spawn(|| {
                        let mut local = 0;
                        for _ in 0..125 {
                            if check(&arnault, cfg).verdict != Verdict::Composite {
                                local += 1;
                            }
                        }
                        passes.fetch_add(local, Ordering::Relaxed);
                    });
                }
            });
            logln!("  arnault {mname}: {}/500 accepted", passes.load(Ordering::Relaxed));
        }
    }

    // =========================================================================
    // 6. THREADING & SCHEDULE AUDIT (k = 1, 2, 3, 7; gated and eager)
    // =========================================================================
    logln!("\n=== 6. Threading & schedule audit (k = 1, 2, 3, 7; gated vs eager) ===");
    let p_phi8 = Integer::parse(&fs::read_to_string("../crate/bench/fixtures/1024-phi8.txt").unwrap()).unwrap();
    let p_phi4 = Integer::parse(&fs::read_to_string("../crate/bench/fixtures/1024-phi4.txt").unwrap()).unwrap();
    let p_s7 = Integer::parse(&fs::read_to_string("../crate/bench/fixtures/1024-s7.txt").unwrap()).unwrap();
    // Composite with factor 1019 = 3 mod 4, N = 1 mod 8 (fails round 1 of Phi8 / MR2!)
    let c_fail1 = Integer::parse("1019000000000000003057").unwrap();
    // 1024-bit composite from corpus
    let c_1024 = load_corpus(Path::new("../crate/bench/corpus"), 1024).into_iter().find(|x| !x.prime).unwrap().n;

    for &(tname, n, expect_prime) in &[
        ("prime_phi8_1024", &p_phi8, true),
        ("prime_phi4_1024", &p_phi4, true),
        ("prime_s7_1024", &p_s7, true),
        ("comp_fail1_phi8", &c_fail1, false),
        ("comp_1024", &c_1024, false),
    ] {
        for method in [Method::Best, Method::Ours, Method::Sqft3, Method::Rqft, Method::Mr7Neon, Method::Mr7] {
            for threads in [1usize, 2, 3, 7] {
                for schedule in [Schedule::Gated, Schedule::Eager] {
                    let cfg = Config {
                        method,
                        bases: Bases::Short,
                        kernel: Kernel::Neon,
                        threads,
                        schedule,
                    };
                    let out = check(n, &cfg);
                    assert_eq!(
                        out.verdict != Verdict::Composite,
                        expect_prime,
                        "THREAD VERDICT MISMATCH: {tname} {method:?} k={threads} {schedule:?}"
                    );
                    assert_eq!(
                        out.cpu_ns,
                        out.serial_cpu_ns + out.worker_cpu_ns.iter().sum::<u64>(),
                        "cpu_ns accounting mismatch"
                    );
                    assert_eq!(
                        out.critical_path_ns,
                        out.serial_cpu_ns + out.worker_cpu_ns.iter().max().copied().unwrap_or(0),
                        "critical_path_ns accounting mismatch"
                    );
                    if !expect_prime && tname == "comp_1024" && threads == 2 {
                        logln!(
                            "  composite-k2: {method:?} {schedule:?} -> branch={} rounds_run={} workers={} worker_cpu_ns={:?}",
                            out.branch, out.rounds_run, out.worker_cpu_ns.len(), out.worker_cpu_ns
                        );
                    }
                    if expect_prime && tname == "prime_s7_1024" && matches!(threads, 2 | 3 | 7) && schedule == Schedule::Gated {
                        logln!(
                            "  prime-s7-k{threads}: {method:?} {schedule:?} -> branch={} rounds_run={} workers={} elapsed_us={} cpu_us={}",
                            out.branch, out.rounds_run, out.worker_cpu_ns.len(), out.elapsed_ns / 1000, out.cpu_ns / 1000
                        );
                    }
                }
            }
        }
    }

    let load1 = load_average();
    logln!("\n=== SUMMARY ===");
    logln!("total_prime_tests={total_prime_tests}, prime_rejections={prime_rejections}");
    logln!("elapsed_s={:.2}, load_end={load1:?}", t0.elapsed().as_secs_f64());
    log.flush().unwrap();
    assert_eq!(prime_rejections, 0, "CRITICAL: at least one prime was rejected!");
}
