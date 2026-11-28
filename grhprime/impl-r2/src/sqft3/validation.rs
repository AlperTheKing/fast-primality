use super::*;
use std::fs::File;
use std::io::{BufRead, BufReader};
const DIR: &str = "bench/results-2b2/sqft3";

fn hex(s: &str) -> Integer {
    Integer::parse(&format!("0x{s}")).unwrap()
}
fn pair(r: &Ring, words: &[&str], scr: &mut MontScratch) -> Pair {
    (r.encode(&hex(words[0]), scr), r.encode(&hex(words[1]), scr))
}

#[test]
fn random_parameter_stays_below_input() {
    let n = Integer::from_u64(41);
    let mut tried = 0;
    let c = parameter(&n, true, &mut |end| {
        assert_eq!(end.limbs(), [38]);
        tried += 1;
        end.minus_word(1)
    })
    .unwrap();
    assert_eq!(tried, 100);
    assert_eq!(c, 3);
}

#[test]
#[ignore = "full reference vectors"]
fn vectors() {
    let rows = BufReader::new(File::open(format!("{DIR}/vectors.tsv")).unwrap());
    let mut count = 0;
    for line in rows.lines() {
        let line = line.unwrap();
        let f: Vec<_> = line.split_whitespace().collect();
        let n = hex(f[1]);
        let c = f[2].parse().unwrap();
        let forced = parameter(&n, false, &mut |_| unreachable!()).unwrap();
        assert_eq!(c, forced, "{}", f[0]);
        let r = Ring::new(&n, c);
        let mut s = r.m.new_scratch();
        let st = startup(&r, &mut s);
        let eps = pair(&r, &f[4..], &mut s);
        let state = pair(&r, &f[6..], &mut s);
        let z = pair(&r, &f[8..], &mut s);
        if f[3] == "pass" {
            assert!(r.eq(&eps, &st.unwrap(), &mut s), "{}", f[0]);
        } else {
            assert_eq!(st.unwrap_err(), f[3], "{}", f[0]);
        }
        let ch = chain(&r, &z, window(n.bits()), &mut s);
        assert!(
            r.eq(&ch.t0, &pair(&r, &f[10..], &mut s), &mut s),
            "{} T0",
            f[0]
        );
        assert!(
            r.eq(&ch.t, &pair(&r, &f[12..], &mut s), &mut s),
            "{} T",
            f[0]
        );
        assert_eq!(if ch.plus { 1 } else { -1 }, f[18].parse::<i32>().unwrap());
        assert_eq!(ch.u, f[19].parse::<usize>().unwrap());
        let reduced = hex(f[20]);
        assert_eq!(ch.rho, reduced.mod_word(8) as usize);
        let m = if ch.plus {
            n.minus_word(1)
        } else {
            n.plus_word(1)
        };
        let mut recomposed = hex(f[20]);
        for _ in 0..ch.u {
            recomposed = recomposed.times(&Integer::from_u64(3));
        }
        assert!(m == recomposed && reduced.mod_word(3) != 0);
        assert_eq!(ch.delta, f[21].parse::<usize>().unwrap());
        let n2m1 = n.times(&n).minus_word(1);
        let ord3 = if ch.plus {
            reduced.times(&n.plus_word(1))
        } else {
            reduced.times(&n.minus_word(1))
        };
        for (power, at) in [(&n, 22), (&n2m1.shift_right(3), 24), (&ord3, 26)] {
            let value = r.pow(&z, power, window(n.bits()), &mut s);
            let wanted = pair(&r, &f[at..], &mut s);
            assert!(r.eq(&value, &wanted, &mut s), "{} field {at}", f[0]);
        }
        let norm = r.norm(&z, &mut s);
        assert_eq!(
            r.decode(&norm.0, &mut s).jacobi(&n),
            f[28].parse::<i32>().unwrap()
        );
        if f[30] != "-" {
            let mut alpha = if c == 2 { eps.1.clone() } else { eps.0.clone() };
            if c == 2 {
                r.m.mont_double_in_place(&mut alpha);
                r.m.mont_sub_assign(&mut alpha, r.m.mont_one());
            }
            assert!(r.decode(&alpha, &mut s) == hex(f[30]));
        }
        assert_eq!(n.bits(), f[31].parse::<usize>().unwrap());
        assert_eq!(n.mod_word(8), f[32].parse::<u64>().unwrap());
        assert_eq!(n.mod_word(24), f[33].parse::<u64>().unwrap());
        let end = finish(&r, &z, &ch, &eps, &state, &mut s);
        assert_eq!(
            if matches!(end.code, "conj" | "eighth") {
                end.code
            } else {
                "pass"
            },
            f[29]
        );
        assert_eq!(end.code, f[14], "{}", f[0]);
        assert_eq!(end.index, f[15].parse().ok(), "{}", f[0]);
        if let Some(out) = end.root {
            assert!(
                out.equals(&r, &pair(&r, &f[16..], &mut s), &mut s),
                "{} root",
                f[0]
            );
        } else {
            assert_eq!(f[16], "-");
        }
        count += 1;
    }
    assert_eq!(count, 264);
    println!("vectors={count}");
}

#[test]
#[ignore = "complete differential replay"]
fn reference_decisions() {
    let rows = BufReader::new(File::open(format!("{DIR}/decisions.tsv")).unwrap());
    let mut count = 0;
    let mut reasons = std::collections::BTreeMap::new();
    const PRIMES: [u64; 46] = [
        2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89,
        97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179, 181,
        191, 193, 197, 199,
    ];
    for line in rows.lines() {
        let line = line.unwrap();
        let mut f = line.split_whitespace();
        let n = hex(f.next().unwrap());
        let random = f.next() == Some("random");
        let expected = f.next().unwrap();
        let trial = PRIMES.iter().any(|p| n.mod_word(*p) == 0);
        let out = if trial {
            Outcome::exact(false, "trial")
        } else {
            decide_with(&n, 1, random, |end| {
                let (m, val) = f.next().expect("unexpected draw").split_once('/').unwrap();
                assert!(hex(m) == *end);
                hex(val)
            })
        };
        assert!(f.next().is_none(), "unconsumed draw at {count}");
        let actual = if out.verdict == Verdict::ProbablePrime {
            "pass"
        } else {
            out.branch
        };
        assert_eq!(actual, expected, "line {}", count + 1);
        *reasons.entry(actual).or_insert(0u32) += 1;
        count += 1;
    }
    assert!(count >= 100000);
    println!("complete_decisions={count} reasons={reasons:?}");
}

#[test]
#[ignore = "window sweep, use --nocapture"]
fn window_sweep() {
    let mut minima = std::collections::BTreeMap::new();
    println!("bits,class,rep,width,cpu_ns");
    for (bits, _) in WINDOWS {
        for class in ["phi4", "phi8", "s7"] {
            let input =
                std::fs::read_to_string(format!("bench/corpus/inputs/{bits}-{class}-plus-0.txt"))
                    .unwrap();
            let n = Integer::parse(&input).unwrap();
            let c = parameter(&n, false, &mut |_| unreachable!()).unwrap();
            let r = Ring::new(&n, c);
            let mut s = r.m.new_scratch();
            // Full-width deterministic operands. Use the exponent of the actual round.
            let z = (
                r.encode(&n.shift_right(2), &mut s),
                r.encode(&n.div_word(7), &mut s),
            );
            let mut e = if n.mod_word(3) == 1 {
                n.minus_word(1)
            } else {
                n.plus_word(1)
            };
            while e.mod_word(3) == 0 {
                e = e.div_word(3)
            }
            let e = e.shift_right(3);
            let mut check = None;
            for rep in 0..3 {
                for j in 0..5 {
                    let w = 4 + (j + 2 * rep) % 5;
                    let start = cpu();
                    let out = r.pow(&z, &e, w, &mut s);
                    let ns = cpu() - start;
                    if let Some(ref v) = check {
                        assert!(r.eq(v, &out, &mut s))
                    } else {
                        check = Some(out)
                    }
                    println!("{bits},{class},{rep},{w},{ns}");
                    minima
                        .entry((bits, class, w))
                        .and_modify(|v: &mut u64| *v = (*v).min(ns))
                        .or_insert(ns);
                }
            }
        }
        let best = (4..=8)
            .min_by_key(|w| {
                ["phi4", "phi8", "s7"]
                    .map(|c| minima[&(bits, c, *w)])
                    .iter()
                    .sum::<u64>()
            })
            .unwrap();
        println!("selected,{bits},{best}");
    }
}

#[test]
#[ignore = "exhaustive reference count replay"]
fn counts() {
    let rows = BufReader::new(File::open(format!("{DIR}/counts.tsv")).unwrap());
    let mut totals = std::collections::BTreeMap::new();
    let mut count = 0;
    for line in rows.lines() {
        let line = line.unwrap();
        let f: Vec<_> = line.split_whitespace().collect();
        let n = Integer::parse(f[0]).unwrap();
        let c = f[1].parse().unwrap();
        let r = Ring::new(&n, c);
        let mut s = r.m.new_scratch();
        let mut element = |pos| {
            (
                r.encode(&Integer::parse(f[pos]).unwrap(), &mut s),
                r.encode(&Integer::parse(f[pos + 1]).unwrap(), &mut s),
            )
        };
        let eps = element(2usize);
        let z = element(4);
        let ch = chain(&r, &z, window(n.bits()), &mut s);
        let out = finish(&r, &z, &ch, &eps, &r.one(), &mut s);
        assert_eq!(out.code, f[7], "{line}");
        *totals.entry((n.limbs()[0], out.code)).or_insert(0u64) += f[6].parse::<u64>().unwrap();
        count += 1;
    }
    assert_eq!(
        totals
            .keys()
            .map(|(n, _)| n)
            .collect::<std::collections::BTreeSet<_>>()
            .len(),
        4
    );
    println!("replays={count} weighted_counts={totals:?}");
}
