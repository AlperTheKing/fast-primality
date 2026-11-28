//! Differential coverage survives substitution of any SPEC 3 implementation.
use grhprime::{Integer, Modulus, kernel::Kernel};

fn check(context: &Modulus, modulus: &Integer, b: u64, e: &[u64]) {
    let mut actual = vec![u64::MAX; context.limbs()];
    context.pow_limb(b, e, &mut actual);
    let expected = Integer::from_u64(b).pow_mod(&Integer::from_limbs(e), modulus);
    let expected = expected.limbs();
    let mut canonical = vec![0; context.limbs()];
    canonical[..expected.len()].copy_from_slice(expected);
    assert_eq!(
        actual,
        canonical,
        "modulus={:x?}, b={b}, e={e:x?}",
        modulus.limbs()
    );
}

fn next_word(state: &mut u64) -> u64 {
    *state ^= *state << 13;
    *state ^= *state >> 7;
    *state ^= *state << 17;
    *state
}

#[test]
fn edge_cases_against_powm() {
    // 5 widths x 5 top limbs x 5 bases x 6 exponent representations.
    for n in [2, 3, 42, 43, 64] {
        for top_limb in [1, 2, 1 << 62, 1 << 63, u64::MAX] {
            let mut limbs = vec![u64::MAX; n];
            limbs[n - 1] = top_limb;
            let context = Modulus::new(&limbs);
            let modulus = Integer::from_limbs(&limbs);
            assert_eq!(context.limbs(), n);
            for b in [0, 1, 2, 1 << 63, u64::MAX] {
                for e in [
                    &[1][..],
                    &[2],
                    &[3],
                    &[u64::MAX],
                    &[0, 1, 0, 0],
                    &[u64::MAX, u64::MAX],
                ] {
                    check(&context, &modulus, b, e);
                }
            }
        }
    }
}

#[test]
fn random_cases_against_powm() {
    // 1,024 cases; every normalization shift appears at each of 8 widths.
    let mut seed = 0xcfdc_4567_a28d_ef13;
    for n in [2, 3, 8, 42, 43, 44, 128, 256] {
        for i in 0..128 {
            let mut limbs: Vec<u64> = (0..n).map(|_| next_word(&mut seed)).collect();
            limbs[0] |= 1;
            limbs[n - 1] = (limbs[n - 1] | (1 << 63)) >> (i % 64);
            let context = Modulus::new(&limbs);
            let modulus = Integer::from_limbs(&limbs);
            let b = next_word(&mut seed);
            let e = [next_word(&mut seed), next_word(&mut seed) | 1];
            check(&context, &modulus, b, &e);
        }
    }
}

#[test]
fn full_length_exponents_against_powm() {
    let mut seed = 0xddd3_feb2_bde8_7311;
    for n in [2, 16, 42, 43, 128, 256] {
        let mut limbs: Vec<u64> = (0..n).map(|_| next_word(&mut seed)).collect();
        limbs[0] |= 1;
        limbs[n - 1] |= 1 << 63;
        let context = Modulus::new(&limbs);
        let modulus = Integer::from_limbs(&limbs);
        let mut e: Vec<u64> = (0..n).map(|_| next_word(&mut seed)).collect();
        e[n - 1] |= 1 << 63;
        check(&context, &modulus, next_word(&mut seed), &e);
    }
}

#[test]
fn sparse_and_nonunit_cases_against_powm() {
    fn assert_shared<T: Send + Sync>() {}
    assert_shared::<Modulus>();
    for n in [2, 43, 128] {
        // The least modulus with this limb count, and a multiple of three.
        for low in [1, 5] {
            let mut limbs = vec![0; n];
            limbs[n - 1] = 1;
            limbs[0] = low;
            let modulus = Integer::from_limbs(&limbs);
            let context = Modulus::new(&limbs);
            for b in [3, u64::MAX] {
                check(&context, &modulus, b, &[u64::MAX; 2]);
            }
        }
    }
}

fn expected(base: &[u64], exponent: &[u64], n: &Integer) -> Vec<u64> {
    let residue = Integer::from_limbs(base).pow_mod(&Integer::from_limbs(exponent), n);
    let mut padded = vec![0; n.limbs().len()];
    padded[..residue.limbs().len()].copy_from_slice(residue.limbs());
    padded
}

fn check_pair(contexts: &[Modulus; 2], n: &Integer, short: u64, wide: &[u64], exponent: &[u64]) {
    let short_expected = expected(&[short], exponent, n);
    let wide_expected = expected(wide, exponent, n);
    for (i, m) in contexts.iter().enumerate() {
        let mut out = vec![u64::MAX; m.limbs()];
        m.pow_limb(short, exponent, &mut out);
        assert_eq!(
            out,
            short_expected,
            "pow_limb impl={i} n={:x?} base={short:x} exponent={exponent:x?}",
            n.limbs()
        );
        out.fill(u64::MAX);
        m.pow_wide(wide, exponent, &mut out);
        assert_eq!(
            out,
            wide_expected,
            "pow_wide impl={i} n={:x?} base={wide:x?} exponent={exponent:x?}",
            n.limbs()
        );
    }
}

fn contexts(n: &[u64]) -> [Modulus; 2] {
    [
        Modulus::with_kernel(n, Kernel::Neon),
        Modulus::with_kernel(n, Kernel::Ref),
    ]
}

// A uniform draw below n, including leading-zero limbs and zero.
fn canonical(seed: &mut u64, n: &[u64]) -> Vec<u64> {
    let top = n.len() - 1;
    loop {
        let mut base: Vec<_> = n.iter().map(|_| next_word(seed)).collect();
        base[top] >>= n[top].leading_zeros();
        if base.iter().rev().lt(n.iter().rev()) {
            return base;
        }
    }
}

#[test]
fn wide_base_contract_and_padded_exponents() {
    let n = [3, 0, 1];
    let m = contexts(&n);
    for b in [[0, 0, 0], [1, 0, 0], [2, 0, 1], [2, 1, 0]] {
        check_pair(&m, &Integer::from_limbs(&n), b[0], &b, &[0, 1, 0]);
    }
    for k in &m {
        for base in [&n[..], &n[..2]] {
            assert!(std::panic::catch_unwind(|| k.pow_wide(base, &[1], &mut [0; 3])).is_err());
        }
    }
}

#[test]
#[ignore = "one million paired powers per kernel, split into 20 resumable batches"]
fn integrated_random_census() {
    let batch: usize = std::env::var("GRH_KERNEL_BATCH")
        .expect("run via kernel campaign")
        .parse()
        .unwrap();
    assert!(batch < 20);
    let mut seed = 0xb1b5_4a32_0f17_1337 ^ (batch as u64 + 1).wrapping_mul(0x9e37_79b9_7f4a_7c15);
    let mut widths = [0u32; 513];
    for i in 0..50_000 {
        let k = if i < 511 {
            i + 2
        } else {
            match next_word(&mut seed) % 100 {
                0..=74 => 2 + next_word(&mut seed) as usize % 5,
                75..=94 => 7 + next_word(&mut seed) as usize % 10,
                95..=98 => 17 + next_word(&mut seed) as usize % 16,
                _ => 33 + next_word(&mut seed) as usize % 32,
            }
        };
        widths[k] += 1;
        let mut n: Vec<_> = (0..k).map(|_| next_word(&mut seed)).collect();
        n[0] |= 1;
        let shift = next_word(&mut seed) % 64;
        n[k - 1] = (n[k - 1] | 1 << 63) >> shift;
        let bits = match next_word(&mut seed) % 16 {
            // Full-width powers at every medium and small width, with a
            // separate full 32768-bit exponent in full_length_exponents_against_powm.
            0 if k <= 64 => 64 * k,
            1 => 65 + next_word(&mut seed) as usize % 128,
            _ => 1 + next_word(&mut seed) as usize % 64,
        };
        let mut e: Vec<_> = (0..bits.div_ceil(64))
            .map(|_| next_word(&mut seed))
            .collect();
        let last = e.len() - 1;
        e[last] = (e[last] | (1 << 63)) >> ((64 - bits % 64) % 64);
        if i % 9 == 0 {
            e.push(0);
        }
        let wide = canonical(&mut seed, &n);
        let short = next_word(&mut seed);
        check_pair(&contexts(&n), &Integer::from_limbs(&n), short, &wide, &e);
    }
    assert!(widths[2..].iter().all(|&w| w > 0));
    println!("batch={batch} kernels=neon,ref cases_per_kernel_per_api=50000 widths=2..512");
}

#[test]
#[ignore = "eight edge shapes at every vendored boundary"]
fn integrated_edge_matrix() {
    let widths = [
        2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15, 16, 17, 18, 20, 23, 24, 27, 28, 29, 32, 36,
        37, 38, 42, 43, 48, 56, 57, 58, 59, 60, 61, 64, 96, 128, 256, 512,
    ];
    let mut seed = 0xe13b_c16c_69a9_5c27;
    let mut count = 0;
    for k in widths {
        for (fill, top) in [
            (0, 1),
            (u64::MAX, 1),
            (0, 1 << 63),
            (u64::MAX, u64::MAX),
            (0, 0x5555_5555_5555_5554),
            (u64::MAX, 0x5555_5555_5555_5555),
            (u64::MAX, (1 << 63) - 1),
            (0, 0),
        ] {
            let mut n = vec![fill; k];
            n[0] |= 1;
            n[k - 1] = top;
            if top == 0 {
                // The radix is 1 modulo 3, 5, 7, 11 jointly only for certain
                // widths. Build the known-factor shape by explicit multiplication.
                let f = 3 * 5 * 7 * 11 * 65537u128;
                let mut carry = 0;
                for (index, limb) in n.iter_mut().enumerate() {
                    let mut value = next_word(&mut seed);
                    if index + 1 == k {
                        value = (value >> 30) | (1 << 33);
                    }
                    if index == 0 {
                        value |= 1;
                    }
                    let product = u128::from(value) * f + carry;
                    *limb = product as u64;
                    carry = product >> 64;
                }
                assert_eq!(carry, 0);
            }
            let integer = Integer::from_limbs(&n);
            let contexts = contexts(&n);
            let mut near = n.clone();
            near[0] -= 1;
            let mut one = vec![0; k];
            one[0] = 1;
            let wide = [vec![0; k], one, near, canonical(&mut seed, &n)];
            let mut exponents = vec![
                vec![1],
                vec![1, 0, 0],
                vec![2],
                vec![3],
                vec![7],
                vec![63],
                vec![64],
                vec![1 << 63],
                vec![0, 1],
                vec![1, 1],
                vec![u64::MAX],
                vec![0, 0, 1],
                vec![1, 0, 0, 0, 1 << 63],
                vec![u64::MAX; 3],
                vec![0xaaaa_aaaa_aaaa_aaaa, 0x5555_5555_5555_5555],
            ];
            if k <= 64 {
                let mut runs = vec![0; k];
                runs[0] = 0xffff_ffff_0000_0001;
                runs[k / 2] = u64::MAX;
                runs[k - 1] = 1 << 62;
                exponents.push(runs);
            }
            let words = [
                0,
                1,
                2,
                3,
                5,
                17,
                565,
                566,
                2_642_245,
                2_642_246,
                (1 << 32) - 1,
                1 << 32,
                (1 << 63) - 1,
                1 << 63,
                u64::MAX - 1,
                u64::MAX,
            ];
            for (index, e) in exponents.iter().enumerate() {
                for rotation in 0..4 {
                    check_pair(
                        &contexts,
                        &integer,
                        words[(index + rotation) % 16],
                        &wide[rotation],
                        e,
                    );
                    count += 1;
                }
            }
        }
    }
    println!(
        "kernels=neon,ref edge_pairs_per_kernel={count} widths={} shapes_per_width=8",
        widths.len()
    );
}

#[test]
#[ignore = "full-width exponents at the two largest kernel boundaries"]
fn integrated_large_full_exponents() {
    let mut seed = 0x06ce_5a17_76bd_99a3;
    for k in [256, 512] {
        let mut n: Vec<_> = (0..k).map(|_| next_word(&mut seed)).collect();
        n[k - 1] |= 1 << 63;
        n[0] |= 1;
        let mut e: Vec<_> = (0..k).map(|_| next_word(&mut seed)).collect();
        e[k - 1] |= 1 << 63;
        let wide = canonical(&mut seed, &n);
        check_pair(
            &contexts(&n),
            &Integer::from_limbs(&n),
            next_word(&mut seed),
            &wide,
            &e,
        );
    }
}
