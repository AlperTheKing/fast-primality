//! Deterministic adversarial input generators for the kernel review.
//! Self-contained (no reference to the kernel), so the black-box driver can include it by path.
#![allow(dead_code)]

pub struct Rng(pub u64);

impl Rng {
    pub fn new(seed: u64) -> Rng {
        Rng(seed)
    }
    #[inline]
    pub fn next(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e37_79b9_7f4a_7c15);
        let mut z = self.0;
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^ (z >> 31)
    }
    /// Uniform in [0, n) (n >= 1), multiply-shift.
    #[inline]
    pub fn below(&mut self, n: u64) -> u64 {
        (((self.next() as u128) * (n as u128)) >> 64) as u64
    }
}

/// (B^2 - 1) / 3: the exact lower end of the shift1 band for the top two limbs.
pub const THIRD2: u128 = 0x5555_5555_5555_5555_5555_5555_5555_5555;
pub const THIRD: u64 = 0x5555_5555_5555_5555;

pub const SPECIAL: [u64; 30] = [
    0,
    1,
    2,
    3,
    u64::MAX,
    u64::MAX - 1,
    u64::MAX - 2,
    1 << 63,
    (1 << 63) - 1,
    (1 << 63) + 1,
    1 << 62,
    (1 << 62) - 1,
    (1 << 62) + 1,
    0x5555_5555_5555_5555,
    0x5555_5555_5555_5554,
    0x5555_5555_5555_5556,
    0xAAAA_AAAA_AAAA_AAAA,
    0xAAAA_AAAA_AAAA_AAAB,
    0xAAAA_AAAA_AAAA_AAA9,
    1 << 32,
    (1 << 32) - 1,
    (1 << 32) + 1,
    0xFFFF_FFFF_0000_0000,
    0x7FFF_FFFF_FFFF_FFFE,
    0xC000_0000_0000_0000,
    0xBFFF_FFFF_FFFF_FFFF,
    0x8000_0000_0000_0002,
    0xFFFF_FFFE_0000_0001,
    0x0000_0000_FFFF_FFFE,
    0xFFFF_FFFF_FFFF_FFFC,
];

#[inline]
pub fn special(rng: &mut Rng) -> u64 {
    SPECIAL[rng.below(SPECIAL.len() as u64) as usize]
}

/// A small non-negative offset with a skewed size distribution.
#[inline]
pub fn small(rng: &mut Rng) -> u64 {
    match rng.below(4) {
        0 => rng.below(4),
        1 => rng.below(1 << 16),
        2 => rng.next() >> rng.below(64),
        _ => special(rng),
    }
}

/// One limb drawn to hit extremes.
#[inline]
pub fn limb(rng: &mut Rng) -> u64 {
    match rng.below(7) {
        0 | 1 => special(rng),
        2 => rng.next(),
        3 => rng.next() >> rng.below(64),
        4 => !(rng.next() >> rng.below(64)),
        5 => (1u64 << 63).wrapping_add(rng.next() >> (32 + rng.below(32))),
        _ => (1u64 << 63).wrapping_sub(rng.next() >> (32 + rng.below(32))),
    }
}

pub fn bit_runs(rng: &mut Rng, v: &mut [u64]) {
    for l in v.iter_mut() {
        *l = 0;
    }
    let nbits = 64 * v.len();
    let choices = [3u64, 9, 33, 65, 130, nbits as u64];
    let maxrun = choices[rng.below(6) as usize].min(nbits as u64).max(1);
    let mut pos = 0usize;
    let mut bit = rng.below(2);
    while pos < nbits {
        let run = 1 + rng.below(maxrun) as usize;
        if bit == 1 {
            let end = (pos + run).min(nbits);
            for p in pos..end {
                v[p >> 6] |= 1u64 << (p & 63);
            }
        }
        pos += run;
        bit ^= 1;
    }
}

/// Fill a multi-limb value; mixture of uniform and extreme shapes (not uniform only).
pub fn fill(rng: &mut Rng, v: &mut [u64]) {
    let k = v.len();
    if k == 0 {
        return;
    }
    match rng.below(14) {
        0 | 1 | 2 => {
            for l in v.iter_mut() {
                *l = rng.next();
            }
        }
        3 => {
            for l in v.iter_mut() {
                *l = special(rng);
            }
        }
        4 | 5 => {
            for l in v.iter_mut() {
                *l = limb(rng);
            }
        }
        6 | 7 => bit_runs(rng, v),
        8 => {
            // B^k - 1 - small
            for l in v.iter_mut() {
                *l = u64::MAX;
            }
            let d = small(rng);
            sub_small(v, d);
        }
        9 => {
            // short value
            for l in v.iter_mut() {
                *l = 0;
            }
            let nz = 1 + rng.below(k as u64) as usize;
            for l in v.iter_mut().take(nz) {
                *l = limb(rng);
            }
        }
        10 => {
            // a few bits set
            for l in v.iter_mut() {
                *l = 0;
            }
            for _ in 0..(1 + rng.below(3)) {
                let p = rng.below(64 * k as u64) as usize;
                v[p >> 6] |= 1u64 << (p & 63);
            }
        }
        11 => {
            // a few bits cleared
            for l in v.iter_mut() {
                *l = u64::MAX;
            }
            for _ in 0..(1 + rng.below(3)) {
                let p = rng.below(64 * k as u64) as usize;
                v[p >> 6] &= !(1u64 << (p & 63));
            }
        }
        12 => {
            let c = limb(rng);
            for l in v.iter_mut() {
                *l = c;
            }
        }
        _ => {
            // extreme low part, random high part or the reverse
            let split = rng.below(k as u64 + 1) as usize;
            let lo_ext = rng.below(2) == 0;
            let ext = if rng.below(2) == 0 { u64::MAX } else { 0 };
            for (i, l) in v.iter_mut().enumerate() {
                let in_lo = i < split;
                *l = if in_lo == lo_ext { ext } else { rng.next() };
            }
        }
    }
}

pub fn add_small(v: &mut [u64], d: u64) -> u64 {
    let mut c = d;
    for l in v.iter_mut() {
        let (s, o) = l.overflowing_add(c);
        *l = s;
        c = o as u64;
        if c == 0 {
            break;
        }
    }
    c
}

pub fn sub_small(v: &mut [u64], d: u64) -> u64 {
    let mut b = d;
    for l in v.iter_mut() {
        let (s, o) = l.overflowing_sub(b);
        *l = s;
        b = o as u64;
        if b == 0 {
            break;
        }
    }
    b
}

pub fn add_n(a: &mut [u64], b: &[u64]) -> u64 {
    let mut c = 0u64;
    for i in 0..a.len() {
        let s = (a[i] as u128) + (b[i] as u128) + (c as u128);
        a[i] = s as u64;
        c = (s >> 64) as u64;
    }
    c
}

pub fn sub_n(a: &mut [u64], b: &[u64]) -> u64 {
    let mut br = 0u64;
    for i in 0..a.len() {
        let (d1, b1) = a[i].overflowing_sub(b[i]);
        let (d2, b2) = d1.overflowing_sub(br);
        a[i] = d2;
        br = (b1 as u64) | (b2 as u64);
    }
    br
}

/// Plain schoolbook product (generator-side reference, independent of the kernel squaring).
pub fn mul_school(a: &[u64], b: &[u64], out: &mut [u64]) {
    for l in out.iter_mut() {
        *l = 0;
    }
    for i in 0..a.len() {
        let mut c = 0u128;
        for j in 0..b.len() {
            let s = (out[i + j] as u128) + (a[i] as u128) * (b[j] as u128) + c;
            out[i + j] = s as u64;
            c = s >> 64;
        }
        out[i + b.len()] = c as u64;
    }
}

#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub enum MClass {
    /// top bit set: M = N
    Norm,
    /// top limb has exactly one leading zero and the top two limbs are >= (B^2-1)/3: shift1 path
    Band,
    /// everything smaller: M = scale * N
    Scaled,
}

/// Reviewer's own classification (derived by hand from Modulus::new; the Python checker verifies
/// that the kernel's flags agree with it on every generated modulus).
pub fn classify(n: &[u64]) -> MClass {
    let k = n.len();
    if n[k - 1] >> 63 == 1 {
        return MClass::Norm;
    }
    let d2 = ((n[k - 1] as u128) << 64) | (n[k - 2] as u128);
    if d2 >= THIRD2 {
        MClass::Band
    } else {
        MClass::Scaled
    }
}

const SCALE_C: [u64; 24] = [
    3,
    4,
    5,
    6,
    7,
    8,
    9,
    15,
    16,
    17,
    255,
    256,
    257,
    (1 << 32) - 1,
    1 << 32,
    (1 << 32) + 1,
    (1 << 63) - 1,
    1 << 63,
    (1 << 63) + 1,
    u64::MAX - 1,
    u64::MAX,
    0x5555_5555_5555_5555,
    0xAAAA_AAAA_AAAA_AAAB,
    10,
];

/// An odd modulus of exactly k limbs (top limb nonzero) in the requested class.
pub fn gen_modulus(rng: &mut Rng, v: &mut [u64], class: MClass) {
    let k = v.len();
    assert!(k >= 2);
    loop {
        fill(rng, v);
        match class {
            MClass::Norm => {
                v[k - 1] = match rng.below(10) {
                    0 => 1 << 63,
                    1 => u64::MAX,
                    2 => u64::MAX - 1,
                    3 => (1u64 << 63) + (rng.next() >> (1 + rng.below(63))),
                    4 => u64::MAX - (rng.next() >> (1 + rng.below(63))),
                    5 => (1u64 << 63) + 1,
                    _ => v[k - 1] | (1 << 63),
                };
            }
            MClass::Band => {
                v[k - 1] = match rng.below(10) {
                    0 => THIRD,
                    1 => THIRD + 1,
                    2 => 0x7FFF_FFFF_FFFF_FFFF,
                    3 => 0x7FFF_FFFF_FFFF_FFFE,
                    4 => THIRD + (rng.next() >> (3 + rng.below(61))),
                    5 => 0x7FFF_FFFF_FFFF_FFFF - (rng.next() >> (3 + rng.below(61))),
                    _ => THIRD + rng.below(0x2AAA_AAAA_AAAA_AAAB),
                };
                if v[k - 1] == THIRD && v[k - 2] < THIRD {
                    v[k - 2] = match rng.below(3) {
                        0 => THIRD,
                        1 => THIRD + 2 * rng.below(4),
                        _ => THIRD + (rng.next() >> (1 + rng.below(63))),
                    };
                }
                if rng.below(8) == 0 {
                    // top 64 bits of 2M all ones (d1 == 0 on the shift1 path)
                    v[k - 1] = 0x7FFF_FFFF_FFFF_FFFF;
                    v[k - 2] |= 1 << 63;
                }
            }
            MClass::Scaled => {
                let sel = rng.below(14);
                v[k - 1] = match sel {
                    0 => 1,
                    1 => 2,
                    2 => 3,
                    3 => THIRD - 1,
                    4 => THIRD,
                    5 => 0x4000_0000_0000_0000,
                    6 => 0x3FFF_FFFF_FFFF_FFFF,
                    7 => 0x3333_3333_3333_3333,
                    8 => 0x2AAA_AAAA_AAAA_AAAA,
                    9 => 1 + (rng.next() >> (1 + rng.below(63))),
                    10 | 11 => 0, // set below from an exact quotient boundary
                    _ => (rng.next() >> (2 + rng.below(62))).max(1),
                };
                if sel == 4 && v[k - 2] >= THIRD {
                    v[k - 2] = THIRD - 1 - 2 * rng.below(4) - (k == 2) as u64;
                }
                if sel == 10 || sel == 11 {
                    // top two limbs = floor((B^2-1)/c) + delta - 1, the points where c_est changes
                    let c = if rng.below(4) == 0 {
                        (rng.next() >> rng.below(62)).max(3)
                    } else {
                        SCALE_C[rng.below(SCALE_C.len() as u64) as usize]
                    };
                    let d0 = u128::MAX / (c as u128);
                    let delta = rng.below(5) as i128 - 2;
                    let d2 = ((d0 as i128).wrapping_add(delta).wrapping_sub(1)) as u128;
                    v[k - 1] = (d2 >> 64) as u64;
                    v[k - 2] = d2 as u64;
                    if k > 2 {
                        match rng.below(3) {
                            0 => {
                                for l in v.iter_mut().take(k - 2) {
                                    *l = u64::MAX;
                                }
                            }
                            1 => {
                                for l in v.iter_mut().take(k - 2) {
                                    *l = 0;
                                }
                            }
                            _ => {}
                        }
                    }
                }
            }
        }
        v[0] |= 1;
        if v[k - 1] != 0 && classify(v) == class {
            return;
        }
    }
}

/// A k-limb residue (any value below B^k is a legal non-canonical residue) placed relative to m.
pub fn gen_residue(rng: &mut Rng, x: &mut [u64], m: &[u64]) {
    let k = x.len();
    match rng.below(20) {
        0..=5 => fill(rng, x),
        6 => x.copy_from_slice(m),
        7 => {
            x.copy_from_slice(m);
            let d = 1 + small(rng) % 0xFFFF_FFFF;
            sub_small(x, d);
        }
        8 => {
            x.copy_from_slice(m);
            let d = 1 + small(rng) % 0xFFFF_FFFF;
            add_small(x, d);
        }
        9 => {
            for l in x.iter_mut() {
                *l = u64::MAX;
            }
            let d = small(rng);
            sub_small(x, d);
        }
        10 => {
            // 2M (mod B^k) +- small
            x.copy_from_slice(m);
            add_n(x, m);
            let d = small(rng);
            if rng.below(2) == 0 {
                add_small(x, d);
            } else {
                sub_small(x, d);
            }
        }
        11 => {
            // 3M (mod B^k) +- small
            x.copy_from_slice(m);
            add_n(x, m);
            add_n(x, m);
            let d = small(rng);
            if rng.below(2) == 0 {
                add_small(x, d);
            } else {
                sub_small(x, d);
            }
        }
        12 => {
            // same top limbs as M, the rest free
            fill(rng, x);
            x[k - 1] = m[k - 1];
            if rng.below(2) == 0 {
                x[k - 2] = m[k - 2];
            }
        }
        13 => {
            let ext = if rng.below(2) == 0 { u64::MAX } else { 0 };
            for l in x.iter_mut() {
                *l = ext;
            }
            x[k - 1] = match rng.below(3) {
                0 => m[k - 1],
                1 => m[k - 1].wrapping_add(1),
                _ => m[k - 1].wrapping_sub(1),
            };
        }
        14 => {
            for l in x.iter_mut() {
                *l = 0;
            }
            x[0] = small(rng);
        }
        15 => {
            // B^k - M +- small  (the complement)
            for l in x.iter_mut() {
                *l = 0;
            }
            sub_n(x, m);
            let d = small(rng);
            if rng.below(2) == 0 {
                add_small(x, d);
            } else {
                sub_small(x, d);
            }
        }
        16 => {
            // top limb around M's top limb, second limb extreme
            fill(rng, x);
            x[k - 1] = m[k - 1].wrapping_add(rng.below(5)).wrapping_sub(2);
            x[k - 2] = special(rng);
        }
        17 => {
            // M with one low limb changed
            x.copy_from_slice(m);
            let i = rng.below(k as u64) as usize;
            x[i] = limb(rng);
        }
        _ => {
            for l in x.iter_mut() {
                *l = limb(rng);
            }
        }
    }
}

pub const BASE_SPECIAL: [u64; 30] = [
    2,
    3,
    4,
    5,
    7,
    16,
    17,
    18,
    19,
    20,
    564,
    565,
    566,
    567,
    2_642_244,
    2_642_245,
    2_642_246,
    2_642_247,
    (1 << 32) - 1,
    1 << 32,
    (1 << 32) + 1,
    (1 << 63) - 1,
    1 << 63,
    (1 << 63) + 1,
    u64::MAX - 1,
    u64::MAX,
    0xFFFF_FFFF_0000_0001,
    0xFFFF_FFFF_FFFF_FFC5,
    6,
    15,
];

/// A base for the exponentiation tests (>= 2).
pub fn gen_base(rng: &mut Rng) -> u64 {
    match rng.below(10) {
        0 | 1 | 2 => BASE_SPECIAL[rng.below(BASE_SPECIAL.len() as u64) as usize],
        3 => u64::MAX,
        4 => 1 << 63,
        5 => 2 + rng.below(2_642_300),
        6 => (rng.next() >> rng.below(63)).max(2),
        _ => rng.next().max(2),
    }
}

/// A one-limb multiplier for the direct mul1 tests: bases and the odd powers a window table holds.
pub fn gen_mul_base(rng: &mut Rng) -> u64 {
    match rng.below(12) {
        0 => rng.below(2), // 0 and 1 (not produced by the kernel, harmless)
        1 => {
            // an odd power b0^(2j+1) below 2^64, as stored in a window table
            let b0 = 2 + rng.below(600);
            let mut p = b0 as u128;
            let b2 = (b0 as u128) * (b0 as u128);
            let steps = rng.below(32);
            for _ in 0..steps {
                if p * b2 > u64::MAX as u128 {
                    break;
                }
                p *= b2;
            }
            p as u64
        }
        _ => gen_base(rng),
    }
}

/// Exponent > 0, little-endian, possibly with leading zero limbs; shorter and longer than k limbs.
pub fn gen_exp(rng: &mut Rng, k: usize, e: &mut Vec<u64>, max_limbs: usize) {
    let k64 = k as u64;
    let len = match rng.below(10) {
        0 | 1 => 1,
        2 => 1 + rng.below(2) as usize,
        3 => k,
        4 => k + 1,
        5 => 1 + rng.below(k64) as usize,
        6 => k + rng.below(3) as usize,
        7 => 2 * k + 1,
        _ => 1 + rng.below(k64 + 2) as usize,
    }
    .min(max_limbs)
    .max(1);
    e.clear();
    e.resize(len, 0);
    let nbits = 64 * len as u64;
    match rng.below(12) {
        0 => e[0] = 1 + rng.below(4),
        1 => {
            let p = rng.below(nbits) as usize;
            e[p >> 6] = 1u64 << (p & 63);
        }
        2 => {
            // 2^j - 1
            let j = 1 + rng.below(nbits) as usize;
            for p in 0..j {
                e[p >> 6] |= 1u64 << (p & 63);
            }
        }
        3 => {
            for l in e.iter_mut() {
                *l = u64::MAX;
            }
        }
        4 => {
            // 2^j + 1
            let p = rng.below(nbits) as usize;
            e[p >> 6] = 1u64 << (p & 63);
            e[0] |= 1;
        }
        5 => {
            // top bit of the top limb only, or top limb == 1
            if rng.below(2) == 0 {
                e[len - 1] = 1 << 63;
            } else {
                fill(rng, e);
                e[len - 1] = 1;
            }
        }
        _ => fill(rng, e),
    }
    if e.iter().all(|&w| w == 0) {
        e[0] = 1 + rng.below(3);
    }
    if rng.below(4) == 0 {
        for _ in 0..(1 + rng.below(3)) {
            e.push(0);
        }
    }
}

/// A 2k-limb input for the Montgomery reduction, placed relative to the modulus m.
pub fn gen_redc_input(rng: &mut Rng, t: &mut [u64], m: &[u64]) {
    let k = m.len();
    let mut x = [0u64; 64];
    match rng.below(14) {
        0..=3 => {
            gen_residue(rng, &mut x[..k], m);
            let (xa, _) = x.split_at(k);
            mul_school(xa, xa, t);
        }
        4 | 5 => fill(rng, t),
        6 => {
            // low half == M: every quotient digit is B-1
            t[..k].copy_from_slice(m);
            fill(rng, &mut t[k..]);
        }
        7 => {
            // maximal value of (T + Q*M)/B^k
            t[..k].copy_from_slice(m);
            for l in t[k..].iter_mut() {
                *l = u64::MAX;
            }
            let d = small(rng);
            sub_small(&mut t[k..], d);
        }
        8 | 9 => {
            // exit conversion: T = x (high half zero)
            gen_residue(rng, &mut x[..k], m);
            t[..k].copy_from_slice(&x[..k]);
            for l in t[k..].iter_mut() {
                *l = 0;
            }
        }
        10 => {
            fill(rng, &mut t[..k]);
            for l in t[k..].iter_mut() {
                *l = u64::MAX;
            }
            let d = small(rng);
            sub_small(&mut t[k..], d);
        }
        11 => {
            for l in t.iter_mut() {
                *l = u64::MAX;
            }
            let d = small(rng);
            sub_small(t, d);
        }
        12 => {
            // low half == B^k - M: quotient 1
            for l in t[..k].iter_mut() {
                *l = 0;
            }
            sub_n(&mut t[..k], m);
            fill(rng, &mut t[k..]);
        }
        _ => {
            fill(rng, &mut x[..k]);
            let (xa, _) = x.split_at(k);
            mul_school(xa, xa, t);
        }
    }
}
