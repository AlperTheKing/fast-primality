//! Differential coverage survives substitution of any SPEC 3 implementation.
use grhprime::{Integer, Modulus};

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
