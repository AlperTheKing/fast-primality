use super::*;
use std::{
    fs::File,
    io::{BufRead, BufReader},
};

fn integer(s: &str) -> Integer {
    Integer::parse(s).unwrap()
}

// For z^k=A*x+B, 2*V_{k+1}-P*V_k = A*b*D/Q, and V_k = b*A+2*B.
// Recover w and y from the *actual* final ladder state, even on S3 rejections.
fn recover(
    n: &Integer,
    b: &Integer,
    c: &Integer,
    vk: Integer,
    next: Integer,
    g: Integer,
    p: Integer,
) -> [Integer; 4] {
    let one = Integer::from_u64(1);
    let disc = b.times(b).plus(&c.discriminant(2, 0));
    let scale = b
        .mul_mod(&disc, n)
        .inverse_mod(n)
        .unwrap()
        .mul_mod(&n.minus(c), n);
    let a = next
        .discriminant(1, 0)
        .minus(&p.times(&vk))
        .mul_mod(&scale, n);
    let constant = vk
        .minus(&b.times(&a))
        .mul_mod(&n.plus_word(1).shift_right(1), n);
    let ax = a.mul_mod(&g, n);
    let bx = constant.mul_mod(&g, n);
    let (w1, w0) = if n.limbs()[0] & 3 == 3 {
        (ax, bx)
    } else {
        (bx.plus(&ax.times(b)).mul_mod(&one, n), ax.mul_mod(c, n))
    };
    let square = w1.mul_mod(&w1, n);
    let y1 = w1
        .times(&w0)
        .discriminant(1, 0)
        .plus(&b.times(&square))
        .mul_mod(&one, n);
    let y0 = w0.times(&w0).plus(&c.times(&square)).mul_mod(&one, n);
    [w1, w0, y1, y0]
}

fn pair<F: Arithmetic>(
    f: &mut F,
    n: &Integer,
    b: &Integer,
    c: &Integer,
) -> (Stage, Option<[Integer; 4]>) {
    if let Some(name) = prescreen(n) {
        return (Stage::fail(name), None);
    }
    core_pair(f, n, b, c)
}

fn core_pair<F: Arithmetic>(
    f: &mut F,
    n: &Integer,
    b: &Integer,
    c: &Integer,
) -> (Stage, Option<[Integer; 4]>) {
    if let Some(name) = pair_screen(n, b, c) {
        return (Stage::fail(name), None);
    }
    let mut values = None;
    let stage = evaluate(f, n, b, c, |f, x, y, g, p| {
        values = Some(recover(
            n,
            b,
            c,
            f.decode(x),
            f.decode(y),
            f.decode(g),
            f.decode(p),
        ));
    });
    (stage, values)
}

#[test]
fn exhausted_iteration_still_requires_the_independent_round() {
    let n = Integer::from_u64(3);
    let mut draws = 0;
    let (out, stage, used) = execute(&n, |_| {
        draws += 1;
        Integer::from_u64(1)
    });
    assert_eq!((used, draws, stage.0), (LIMIT, LIMIT * 2 + 1, "exhausted"));
    assert_eq!(out.verdict, Verdict::ProbablePrime);
    assert_eq!(out.rounds_run, 2);
}

#[test]
fn square_and_trial_precede_all_pair_draws() {
    for (s, expected) in [
        ("49999", "pass"),
        ("2499900001", "trial"),
        ("2502100441", "square"),
    ] {
        let n = integer(s);
        assert_eq!(prescreen(&n).unwrap_or("pass"), expected);
        if expected != "pass" {
            let (out, _, used) = execute(&n, |_| panic!("preliminary test drew a pair"));
            assert_eq!((out.verdict, used), (Verdict::Composite, 0));
        }
    }
}

#[test]
fn class_one_zero_exponent_on_two_limb_input() {
    let n = integer("18446744073709551617");
    let (out, stage, count) = execute(&n, |_| Integer::from_u64(1));
    assert_eq!(
        (out.verdict, stage, count),
        (Verdict::Composite, Stage::fail("step3"), 1)
    );
}

#[test]
fn class_one_tests_the_first_power() {
    let n = integer("17493969500922971957");
    let (stage, _) = pair(
        &mut Word(n.limbs()[0]),
        &n,
        &integer("16312569234350392263"),
        &integer("15672884427763677754"),
    );
    assert_eq!(stage, Stage::pass(1));
}

#[test]
#[ignore = "generate target/rqft-replay.tsv using the round-2b2 reference driver"]
fn replay() {
    let f = File::open("target/rqft-replay.tsv").unwrap();
    let (mut pairs, mut decisions, mut draws, mut values) = (0, 0, 0, 0);
    for (i, line) in BufReader::new(f).lines().enumerate() {
        let line = line.unwrap();
        let mut it = line.split_whitespace();
        let kind = it.next().unwrap();
        let n = integer(it.next().unwrap());
        match kind {
            "pair" => {
                let b = integer(it.next().unwrap());
                let c = integer(it.next().unwrap());
                let verdict = it.next().unwrap();
                let stage = it.next().unwrap();
                let j = it.next().unwrap().parse().ok();
                let (seen, ring) = if n.bits() <= 64 {
                    pair(&mut Word(n.limbs()[0]), &n, &b, &c)
                } else {
                    pair(&mut Multi::new(&n), &n, &b, &c)
                };
                let actual = match seen.0 {
                    "pass" => "probable_prime",
                    "symbols" => "skip",
                    _ => "composite",
                };
                assert_eq!(
                    (actual, seen.0, seen.1),
                    (verdict, stage, j),
                    "vector {}",
                    i + 1
                );
                if let Some(ring) = ring {
                    for v in ring {
                        assert!(
                            v == integer(it.next().unwrap()),
                            "field mismatch on vector {}",
                            i + 1
                        );
                        values += 1;
                    }
                } else {
                    for _ in 0..4 {
                        assert_eq!(it.next(), Some("-"));
                    }
                }
                pairs += 1;
            }
            "decision" => {
                let verdict = it.next().unwrap();
                let stage = it.next().unwrap();
                let j = it.next().unwrap().parse().ok();
                let count: usize = it.next().unwrap().parse().unwrap();
                let (out, seen, used) = execute(&n, |end| {
                    let a = integer(it.next().expect("read past reference stream"));
                    assert!(a.bits() != 0 && &a <= end);
                    a
                });
                assert_eq!(
                    (out.verdict.as_str(), seen.0, seen.1, used),
                    (verdict, stage, j, count),
                    "fixture line {}",
                    i + 1
                );
                decisions += 1;
                draws += used;
            }
            _ => panic!("unknown fixture type"),
        }
        assert_eq!(
            it.next(),
            None,
            "unused reference draws on fixture line {}",
            i + 1
        );
    }
    assert_eq!((pairs, decisions, draws), (318, 100_000, 302_119));
    println!(
        "vectors={pairs} nonnull_ring_coefficients={values} complete_decisions={decisions} pair_draws={draws} mismatches=0"
    );
}

#[test]
#[ignore = "generate target/rqft-small-pairs.tsv using exhaustive_reference.py"]
fn exhaustive_small_pairs() {
    let path = "target/rqft-small-pairs.tsv";
    let mut expected = BufReader::new(File::open(path).unwrap()).lines();
    let mut total = 0;
    let mut coefficients = 0;
    let mut stages = std::collections::BTreeMap::new();
    for n in (3u64..=151).step_by(2) {
        let modulus = Integer::from_u64(n);
        let mut engine = Word(n);
        for b in 1..n {
            let first = Integer::from_u64(b);
            for c in 1..n {
                let second = Integer::from_u64(c);
                let (stage, values) = core_pair(&mut engine, &modulus, &first, &second);
                let verdict = match stage.0 {
                    "pass" => "probable_prime",
                    "symbols" => "skip",
                    _ => "composite",
                };
                let index = stage.1.map_or_else(|| "-".into(), |i| i.to_string());
                let ring = values.map_or_else(
                    || "- - - -".into(),
                    |v| {
                        coefficients += 4;
                        v.map(|x| x.limbs().first().copied().unwrap_or(0).to_string())
                            .join(" ")
                    },
                );
                let row = format!("{verdict} {} {index} {ring}", stage.0);
                assert_eq!(row, expected.next().unwrap().unwrap(), "n={n} b={b} c={c}");
                *stages.entry(stage.0).or_insert(0usize) += 1;
                total += 1;
            }
        }
    }
    assert!(expected.next().is_none());
    assert_eq!(total, 573_800);
    println!(
        "odd_moduli=75 pairs={total} nonnull_ring_coefficients={coefficients} stages={stages:?} mismatches=0"
    );
}
