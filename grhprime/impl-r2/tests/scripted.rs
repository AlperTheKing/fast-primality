//! Supply known proposed words to the ordinary entry point in this test executable.
//! No deterministic source or seed option is compiled into the library or CLI.
use grhprime::{Bases, Config, Integer, Method, Schedule, Verdict, check};
use std::{cell::Cell, ffi::c_void, slice};

thread_local! {
    static TRIPLES: Cell<[u64; 2]> = const { Cell::new([3, 3]) };
}

// Keep the substitute confined to this integration-test executable. All calls
// made by the crate's word buffer request 4096 bytes. Write bytes so the
// routine also satisfies calls with an unaligned destination or a partial word.
#[unsafe(export_name = "arc4random_buf")]
unsafe extern "C" fn fixture_words(dst: *mut c_void, len: usize) {
    if len == 0 {
        return;
    }
    let bytes = unsafe { slice::from_raw_parts_mut(dst.cast::<u8>(), len) };
    let bases = TRIPLES.get();
    for (i, chunk) in bytes.chunks_mut(8).enumerate() {
        let word = bases[usize::from(i >= 3)].to_ne_bytes();
        chunk.copy_from_slice(&word[..chunk.len()]);
    }
}

fn scripted(n: &str, first: u64, later: u64) -> grhprime::Outcome {
    // Each run must start with an empty production word buffer.
    std::thread::scope(|scope| {
        scope
            .spawn(move || {
                TRIPLES.set([first, later]);
                check(
                    &Integer::parse(n).unwrap(),
                    &Config {
                        method: Method::Ours,
                        bases: Bases::Short,
                        ..Default::default()
                    },
                )
            })
            .join()
            .unwrap()
    })
}

#[test]
fn drawn_factor_ends_each_procedure_before_powering() {
    for (n, branch) in [
        ("1009000000000000009081", "Phi8"),
        ("1009000000000000061549", "Phi4"),
        ("1009000000000000003027", "S7"),
    ] {
        assert_eq!(n.parse::<u128>().unwrap() % 1009, 0);
        let out = scripted(n, 1009, 1009);
        assert_eq!(
            (out.verdict, out.branch, out.rounds_run),
            (Verdict::Composite, branch, 1)
        );
        assert_eq!(out.rounds[0].pow_ns, 0);
    }
}

#[test]
fn parallel_mr7_cancels_unstarted_rounds() {
    // With the default test words, every 66-bit draw is 3*2^64+3.
    // Both the base and the input have factor 3, so every round fails.
    let n = Integer::parse("55340232221128654881").unwrap();
    let out = check(
        &n,
        &Config {
            method: Method::Mr7,
            threads: 2,
            schedule: Schedule::Eager,
            ..Config::default()
        },
    );
    assert_eq!(out.verdict, Verdict::Composite);
    assert!((1..=2).contains(&out.rounds_run));
}

#[test]
fn fixed_passing_anchor_excludes_other_primitive_roots() {
    for (n, first, incompatible, total) in [
        ("1120499667102710416861", 19, 59, 4),
        ("1115001344781292575961", 83, 97, 3),
    ] {
        // Each constant base alone passes on this factored composite. A fresh
        // draw of the second base after the first produces another root orbit.
        for base in [first, incompatible] {
            let passes = scripted(n, base, base);
            assert_eq!(passes.verdict, Verdict::ProbablePrime);
            assert_eq!(passes.rounds_run, total);
            assert!(passes.bound_uses_grh());
            let conditional_bound = if total == 4 {
                6.12169926379e-5
            } else {
                6.15243506890e-5
            };
            assert_eq!(passes.false_pass_bound, Some(conditional_bound));
        }
        let mismatch = scripted(n, first, incompatible);
        assert_eq!(mismatch.verdict, Verdict::Composite);
        assert_eq!(mismatch.rounds_run, 2);
    }
}
