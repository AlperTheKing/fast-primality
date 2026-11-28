//! Black-box review harness for the one-limb-base kernel: RNG, input generators,
//! independent helpers (u64 modpow, Jacobi symbol), formatting.
pub mod gmpref;

use gmpref::Mpz;

// ---------------------------------------------------------------- RNG
pub fn splitmix64(s: &mut u64) -> u64 {
    *s = s.wrapping_add(0x9E37_79B9_7F4A_7C15);
    let mut z = *s;
    z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
    z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
    z ^ (z >> 31)
}

/// Hash of a seed and a list of indices (for per-case reproducible streams).
pub fn mix(seed: u64, a: u64, b: u64) -> u64 {
    let mut s = seed ^ 0x5DEE_CE66_D1CE_4E5B;
    let x = splitmix64(&mut s);
    let mut s2 = x ^ a.wrapping_mul(0xD1B5_4A32_D192_ED03);
    let y = splitmix64(&mut s2);
    let mut s3 = y ^ b.wrapping_mul(0xAEF1_7502_108E_F2D9);
    splitmix64(&mut s3)
}

/// xoshiro256**
#[derive(Clone)]
pub struct Rng {
    s: [u64; 4],
}

impl Rng {
    pub fn new(seed: u64) -> Rng {
        let mut sm = seed;
        let mut s = [0u64; 4];
        for x in s.iter_mut() {
            *x = splitmix64(&mut sm);
        }
        Rng { s }
    }
    #[inline]
    pub fn next(&mut self) -> u64 {
        let result = self.s[1].wrapping_mul(5).rotate_left(7).wrapping_mul(9);
        let t = self.s[1] << 17;
        self.s[2] ^= self.s[0];
        self.s[3] ^= self.s[1];
        self.s[1] ^= self.s[2];
        self.s[0] ^= self.s[3];
        self.s[2] ^= t;
        self.s[3] = self.s[3].rotate_left(45);
        result
    }
    /// uniform in [0, n), n > 0
    #[inline]
    pub fn below(&mut self, n: u64) -> u64 {
        debug_assert!(n > 0);
        ((self.next() as u128 * n as u128) >> 64) as u64
    }
    /// uniform in [lo, hi] inclusive
    #[inline]
    pub fn range(&mut self, lo: u64, hi: u64) -> u64 {
        debug_assert!(lo <= hi);
        if lo == 0 && hi == u64::MAX {
            return self.next();
        }
        lo + self.below(hi - lo + 1)
    }
    #[inline]
    pub fn chance(&mut self, num: u64, den: u64) -> bool {
        self.below(den) < num
    }
    /// random value with a uniformly random bit length in [1, 64]
    pub fn logu64(&mut self) -> u64 {
        let b = self.range(1, 64);
        let v = if b == 64 { self.next() } else { self.next() & ((1u64 << b) - 1) };
        v | (1u64 << (b - 1))
    }
    /// log-uniform integer in [1, max]
    pub fn logrange(&mut self, max: u64) -> u64 {
        if max <= 1 {
            return 1;
        }
        let bmax = 64 - max.leading_zeros() as u64;
        loop {
            let b = self.range(1, bmax);
            let lo = 1u64 << (b - 1);
            let hi = if b == 64 { u64::MAX } else { (1u64 << b) - 1 };
            let v = self.range(lo, hi);
            if v <= max {
                return v;
            }
        }
    }
    pub fn pick<T: Copy>(&mut self, a: &[T]) -> T {
        a[self.below(a.len() as u64) as usize]
    }
}

// ---------------------------------------------------------------- constants
pub const SPECIAL_LIMBS: [u64; 6] = [0, 1, 1 << 63, u64::MAX, 1 << 32, (1 << 32) - 1];

pub const SPECIAL_TOPS: [u64; 11] = [
    1,
    2,
    3,
    1 << 62,
    (1 << 62) + 1,
    0x5555_5555_5555_5554,
    0x5555_5555_5555_5555,
    0x5555_5555_5555_5556,
    (1 << 63) - 1,
    1 << 63,
    u64::MAX,
];

pub const SPECIAL_BASES: [u64; 16] = [
    0,
    1,
    2,
    3,
    5,
    17,
    18,
    565,
    566,
    2_642_245,
    2_642_246,
    (1 << 32) - 1,
    1 << 32,
    (1 << 63) - 1,
    1 << 63,
    u64::MAX,
];

// ---------------------------------------------------------------- limb helpers
pub fn hex(l: &[u64]) -> String {
    let mut n = l.len();
    while n > 1 && l[n - 1] == 0 {
        n -= 1;
    }
    if n == 0 {
        return "0x0".into();
    }
    let mut s = format!("0x{:x}", l[n - 1]);
    for i in (0..n - 1).rev() {
        s.push_str(&format!("{:016x}", l[i]));
    }
    s
}

/// hex with explicit limb count (keeps leading zero limbs visible as a suffix note)
pub fn hex_exp(e: &[u64]) -> String {
    let mut nz = e.len();
    while nz > 0 && e[nz - 1] == 0 {
        nz -= 1;
    }
    let lead = e.len() - nz;
    if lead > 0 {
        format!("{} (+{} leading zero limbs, {} limbs total)", hex(e), lead, e.len())
    } else {
        hex(e)
    }
}

pub fn parse_hex_limbs(s: &str) -> Vec<u64> {
    let z = Mpz::from_hex(s);
    z.limbs().to_vec()
}

pub fn bitlen(l: &[u64]) -> usize {
    let mut n = l.len();
    while n > 0 && l[n - 1] == 0 {
        n -= 1;
    }
    if n == 0 {
        0
    } else {
        (n - 1) * 64 + 64 - l[n - 1].leading_zeros() as usize
    }
}

pub fn cmp_limbs(a: &[u64], b: &[u64]) -> std::cmp::Ordering {
    // equal-length or different-length, as integers
    let n = a.len().max(b.len());
    for i in (0..n).rev() {
        let x = if i < a.len() { a[i] } else { 0 };
        let y = if i < b.len() { b[i] } else { 0 };
        if x != y {
            return x.cmp(&y);
        }
    }
    std::cmp::Ordering::Equal
}

/// Gray-box classification of the working modulus the kernel will choose
/// (computed from the documented rule only, to report coverage).
pub fn regime(n: &[u64]) -> &'static str {
    let k = n.len();
    if n[k - 1] >= 1 << 63 {
        return "norm";
    }
    let d2 = ((n[k - 1] as u128) << 64) | (n[k - 2] as u128);
    let c = u128::MAX / (d2 + 1);
    if c >= 3 { "scaled" } else { "shift1" }
}

// ---------------------------------------------------------------- independent arithmetic
pub fn mulmod64(a: u64, b: u64, m: u64) -> u64 {
    ((a as u128 * b as u128) % m as u128) as u64
}

/// b^e mod m for a one-limb modulus m >= 1 (independent of GMP and of the kernel)
pub fn powmod64(b: u64, e: &[u64], m: u64) -> u64 {
    if m == 1 {
        return 0;
    }
    let bits = bitlen(e);
    let b = b % m;
    let mut r = 1u64 % m;
    for i in (0..bits).rev() {
        r = mulmod64(r, r, m);
        if (e[i / 64] >> (i % 64)) & 1 == 1 {
            r = mulmod64(r, b, m);
        }
    }
    r
}

/// big (little-endian limbs) mod one limb
pub fn mod_small(n: &[u64], d: u64) -> u64 {
    let mut r: u128 = 0;
    for i in (0..n.len()).rev() {
        r = ((r << 64) | n[i] as u128) % d as u128;
    }
    r as u64
}

/// Jacobi symbol (a/n) for odd n, both one limb (standard binary algorithm).
pub fn jacobi64(mut a: u64, mut n: u64) -> i32 {
    assert!(n & 1 == 1);
    a %= n;
    let mut t = 1i32;
    while a != 0 {
        while a & 1 == 0 {
            a >>= 1;
            let r = n & 7;
            if r == 3 || r == 5 {
                t = -t;
            }
        }
        std::mem::swap(&mut a, &mut n);
        if a & 3 == 3 && n & 3 == 3 {
            t = -t;
        }
        a %= n;
    }
    if n == 1 { t } else { 0 }
}

/// Jacobi symbol (b/N) for one-limb b and odd multi-limb N, via quadratic reciprocity
/// and a one-limb remainder; independent of GMP and of the kernel.
pub fn jacobi_u64_big(b: u64, n: &[u64]) -> i32 {
    assert!(n[0] & 1 == 1);
    if bitlen(n) <= 1 {
        return 1; // N = 1
    }
    if b == 0 {
        return 0;
    }
    let s = b.trailing_zeros();
    let bo = b >> s;
    let n8 = n[0] & 7;
    let mut t = 1i32;
    if s & 1 == 1 && (n8 == 3 || n8 == 5) {
        t = -t;
    }
    if bo == 1 {
        return t;
    }
    // (bo/N) = (N/bo) * (-1)^((bo-1)/2 * (N-1)/2)
    if (bo & 3) == 3 && (n[0] & 3) == 3 {
        t = -t;
    }
    let r = mod_small(n, bo);
    t * jacobi64(r, bo)
}

// ---------------------------------------------------------------- generators
/// Fill `len` limbs with runs drawn from the special limb set or random limbs.
pub fn limb_runs(rng: &mut Rng, len: usize) -> Vec<u64> {
    let mut v = Vec::with_capacity(len);
    while v.len() < len {
        let left = (len - v.len()) as u64;
        let run: usize = if rng.chance(1, 3) { 1 } else { rng.logrange(left) as usize };
        let t = rng.below(9);
        let rep_random = rng.next();
        for _ in 0..run {
            let x = match t {
                0..=5 => SPECIAL_LIMBS[t as usize],
                6 => rng.next(),
                7 => rep_random,
                _ => {
                    // special limb with a small perturbation
                    let base = rng.pick(&SPECIAL_LIMBS);
                    let d = rng.range(1, 3);
                    if rng.chance(1, 2) { base.wrapping_add(d) } else { base.wrapping_sub(d) }
                }
            };
            v.push(x);
        }
    }
    v.truncate(len);
    v
}

/// small odd primes for product moduli
pub fn small_primes(limit: u64) -> Vec<u64> {
    let n = limit as usize;
    let mut sieve = vec![true; n + 1];
    sieve[0] = false;
    if n >= 1 {
        sieve[1] = false;
    }
    let mut i = 2;
    while i * i <= n {
        if sieve[i] {
            let mut j = i * i;
            while j <= n {
                sieve[j] = false;
                j += i;
            }
        }
        i += 1;
    }
    (3..=n).filter(|&x| sieve[x]).map(|x| x as u64).collect()
}

pub struct ModCase {
    pub n: Vec<u64>,
    pub shape: &'static str,
    /// prime factors (with multiplicity) when the modulus was built as a product
    pub factors: Vec<u64>,
}

fn force_odd_top(n: &mut Vec<u64>, rng: &mut Rng) {
    let k = n.len();
    n[0] |= 1;
    if n[k - 1] == 0 {
        n[k - 1] = if rng.chance(1, 2) { rng.pick(&SPECIAL_TOPS) } else { rng.logu64() };
    }
}

/// floor(B^k / c) for a one-limb c >= 2
fn bk_div(k: usize, c: u64) -> Vec<u64> {
    // long division of B^k (1 followed by k zero limbs) by c
    let mut q = vec![0u64; k + 1];
    let mut r: u128 = 0;
    // numerator limbs from top: limb k = 1, limbs k-1..0 = 0
    for i in (0..=k).rev() {
        let limb = if i == k { 1u128 } else { 0u128 };
        let cur = (r << 64) | limb;
        q[i] = (cur / c as u128) as u64;
        r = cur % c as u128;
    }
    assert_eq!(q[k], 0);
    q.truncate(k);
    q
}

/// add a signed small delta (|delta| < 2^63) to a limb vector in place, wrapping
fn add_signed(n: &mut [u64], delta: i64, pos: usize) {
    if delta >= 0 {
        let mut c = delta as u64;
        let mut i = pos;
        while c != 0 && i < n.len() {
            let (s, o) = n[i].overflowing_add(c);
            n[i] = s;
            c = o as u64;
            i += 1;
        }
    } else {
        let mut c = delta.unsigned_abs();
        let mut i = pos;
        while c != 0 && i < n.len() {
            let (s, o) = n[i].overflowing_sub(c);
            n[i] = s;
            c = o as u64;
            i += 1;
        }
    }
}

pub fn gen_modulus(rng: &mut Rng, k: usize, primes: &[u64]) -> ModCase {
    assert!(k >= 2);
    let shape_id = rng.below(100);
    let mut factors = Vec::new();
    let (mut n, shape): (Vec<u64>, &'static str) = if shape_id < 18 {
        (limb_runs(rng, k), "runs")
    } else if shape_id < 34 {
        let mut v = if rng.chance(1, 2) { limb_runs(rng, k) } else { (0..k).map(|_| rng.next()).collect() };
        v[k - 1] = rng.pick(&SPECIAL_TOPS);
        (v, "special_top")
    } else if shape_id < 42 {
        // B^k - c, c small odd
        let c = rng.logu64() | 1;
        let mut v = vec![u64::MAX; k];
        v[0] = 0u64.wrapping_sub(c);
        (v, "bk_minus_c")
    } else if shape_id < 50 {
        // t*B^(k-1) + c with t from small tops, c small odd
        let c = rng.logu64() | 1;
        let mut v = vec![0u64; k];
        v[0] = c;
        v[k - 1] = if rng.chance(2, 3) { 1 } else { rng.pick(&SPECIAL_TOPS) };
        if k == 2 && v[k - 1] == 0 {
            v[k - 1] = 1;
        }
        (v, "bk1_plus_c")
    } else if shape_id < 60 {
        // repeating-limb patterns near B^k/3 and friends, with a small perturbation
        let pat = rng.pick(&[
            0x5555_5555_5555_5555u64,
            0x5555_5555_5555_5555,
            0x5555_5555_5555_5554,
            0x5555_5555_5555_5556,
            0xAAAA_AAAA_AAAA_AAAA,
            0x7FFF_FFFF_FFFF_FFFF,
            0x3333_3333_3333_3333,
        ]);
        let mut v = vec![pat; k];
        let pos = if rng.chance(1, 2) { 0 } else { rng.below(k as u64) as usize };
        let mag = rng.logrange(1 << 20) as i64;
        let delta = if rng.chance(1, 2) { mag } else { -mag };
        if !rng.chance(1, 4) {
            add_signed(&mut v, delta, pos);
        }
        (v, "pattern_third")
    } else if shape_id < 68 {
        // floor(B^k / c) +- small, c small: scale and band boundaries
        let c = rng.range(2, 24);
        let mut v = bk_div(k, c);
        let mag = rng.logrange(1 << 16) as i64;
        let delta = if rng.chance(1, 2) { mag } else { -mag };
        if !rng.chance(1, 4) {
            add_signed(&mut v, delta, 0);
        }
        (v, "bk_div_c")
    } else if shape_id < 78 {
        // product of small primes (with multiplicity), exactly k limbs
        loop {
            let mut z = Mpz::from_u64(1);
            let mut fs = Vec::new();
            let lo_bits = 64 * (k - 1) + 1;
            let mode = rng.below(4);
            let mut tmp = Mpz::new();
            while z.bits() < lo_bits {
                let p = match mode {
                    0 => primes[rng.below(primes.len().min(30) as u64) as usize], // tiny primes, high multiplicity
                    1 => primes[rng.below(primes.len() as u64) as usize],
                    2 => {
                        // a few repeated primes
                        if !fs.is_empty() && rng.chance(1, 2) { rng.pick(&fs) } else { primes[rng.below(primes.len() as u64) as usize] }
                    }
                    _ => {
                        // mix in some larger factors (still < 2^20)
                        primes[(primes.len() - 1 - rng.below(primes.len() as u64 / 2) as usize).min(primes.len() - 1)]
                    }
                };
                crate::gmpref::mul_u64(&mut tmp, &z, p);
                z.set(&tmp);
                fs.push(p);
            }
            if z.bits() <= 64 * k {
                factors = fs;
                break (z.to_limbs(k), "small_prime_product");
            }
        }
    } else if shape_id < 84 {
        // prime power p^a times small cofactor
        loop {
            let p = primes[rng.below(primes.len().min(60) as u64) as usize];
            let mut z = Mpz::from_u64(1);
            let mut fs = Vec::new();
            let mut tmp = Mpz::new();
            let lo_bits = 64 * (k - 1) + 1;
            while z.bits() < lo_bits {
                let f = if rng.chance(7, 8) { p } else { primes[rng.below(primes.len() as u64) as usize] };
                crate::gmpref::mul_u64(&mut tmp, &z, f);
                z.set(&tmp);
                fs.push(f);
            }
            if z.bits() <= 64 * k {
                factors = fs;
                break (z.to_limbs(k), "prime_power");
            }
        }
    } else if shape_id < 92 {
        // random with random top bit length
        let mut v: Vec<u64> = (0..k).map(|_| rng.next()).collect();
        v[k - 1] = rng.logu64();
        (v, "random_toplen")
    } else {
        let v: Vec<u64> = (0..k).map(|_| rng.next()).collect();
        (v, "random")
    };
    // low-limb modifier
    if factors.is_empty() && rng.chance(1, 6) {
        n[0] = if rng.chance(1, 2) { 1 } else { u64::MAX };
    }
    if factors.is_empty() {
        force_odd_top(&mut n, rng);
    }
    debug_assert!(n[0] & 1 == 1 && n[k - 1] != 0);
    ModCase { n, shape, factors }
}

pub fn gen_base(rng: &mut Rng, mc: &ModCase) -> u64 {
    let t = rng.below(100);
    if !mc.factors.is_empty() && t < 25 {
        // multiple of some of the modulus' prime factors (gcd > 1, possibly b^e = 0 mod N)
        let mut b: u64 = 1;
        let cnt = rng.range(1, 6);
        for _ in 0..cnt {
            let f = rng.pick(&mc.factors);
            match b.checked_mul(f) {
                Some(x) => b = x,
                None => break,
            }
        }
        if rng.chance(1, 3) {
            if let Some(x) = b.checked_mul(rng.range(1, 1000)) {
                b = x;
            }
        }
        return b;
    }
    if t < 40 {
        rng.pick(&SPECIAL_BASES)
    } else if t < 50 {
        // neighbours of the special bases
        let s = rng.pick(&SPECIAL_BASES);
        let d = rng.range(1, 3);
        if rng.chance(1, 2) { s.wrapping_add(d) } else { s.wrapping_sub(d) }
    } else if t < 62 {
        // window region
        rng.range(2, 2_642_245)
    } else if t < 72 {
        rng.logu64()
    } else if t < 76 {
        // limb-pattern-like values
        let a = rng.pick(&SPECIAL_LIMBS);
        let b = rng.pick(&SPECIAL_LIMBS);
        (a & 0xFFFF_FFFF_0000_0000) | (b & 0xFFFF_FFFF)
    } else if t < 80 {
        // N mod small stuff: top limb of N, low limb of N, -N^-1 like values
        let k = mc.n.len();
        rng.pick(&[mc.n[0], mc.n[k - 1], mc.n[k - 1].wrapping_add(1), mc.n[0].wrapping_neg()])
    } else {
        rng.next()
    }
}

pub struct ExpCase {
    pub e: Vec<u64>,
    pub shape: &'static str,
}

fn set_bit(v: &mut Vec<u64>, i: usize) {
    let li = i / 64;
    if v.len() <= li {
        v.resize(li + 1, 0);
    }
    v[li] |= 1u64 << (i % 64);
}

/// 2^j (j >= 0)
fn pow2(j: usize) -> Vec<u64> {
    let mut v = vec![0u64; j / 64 + 1];
    v[j / 64] = 1u64 << (j % 64);
    v
}

fn sub_one(v: &mut Vec<u64>) {
    for x in v.iter_mut() {
        let (s, o) = x.overflowing_sub(1);
        *x = s;
        if !o {
            break;
        }
    }
}

fn add_one(v: &mut Vec<u64>) {
    for x in v.iter_mut() {
        let (s, o) = x.overflowing_add(1);
        *x = s;
        if !o {
            return;
        }
    }
    v.push(1);
}

fn trim(v: &mut Vec<u64>) {
    while v.len() > 1 && *v.last().unwrap() == 0 {
        v.pop();
    }
}

fn is_zero(v: &[u64]) -> bool {
    v.iter().all(|&x| x == 0)
}

/// Draw an exponent bit length in [1, maxbits] from a length profile.
/// profile 0: uniform; 1: log-uniform; 2: mostly full
pub fn draw_len(rng: &mut Rng, maxbits: usize, profile: u32) -> usize {
    let m = maxbits as u64;
    let l = match profile {
        0 => rng.range(1, m),
        _ => rng.logrange(m),
    };
    l as usize
}

/// exponent generator. `lenprof` chooses the length distribution of the long shapes.
/// `full_frac` (per mille) is the share of exponents with exactly the modulus length.
pub fn gen_exp(rng: &mut Rng, n: &[u64], lenprof: u32, full_permille: u64) -> ExpCase {
    let k = n.len();
    let maxbits = 64 * k;
    let t = rng.below(1000);
    let (mut e, shape): (Vec<u64>, &'static str) = if t < full_permille {
        // full modulus length, random bits
        let mut v: Vec<u64> = (0..k).map(|_| rng.next()).collect();
        let topbits = bitlen(n) - 64 * (k - 1); // N's top limb bit length
        let tb = topbits.max(1);
        if tb < 64 {
            v[k - 1] &= (1u64 << tb) - 1;
        }
        v[k - 1] |= 1u64 << (tb - 1);
        (v, "full_random")
    } else {
        let u = rng.below(100);
        if u < 8 {
            (vec![rng.range(1, 3)], "tiny123")
        } else if u < 14 {
            (vec![rng.range(1, 300)], "small")
        } else if u < 20 {
            (pow2(draw_len(rng, maxbits, lenprof) - 1), "pow2")
        } else if u < 26 {
            let j = draw_len(rng, maxbits, lenprof);
            let mut v = pow2(j);
            sub_one(&mut v);
            trim(&mut v);
            (v, "pow2_minus1")
        } else if u < 32 {
            let j = draw_len(rng, maxbits, lenprof) - 1;
            let mut v = pow2(j);
            add_one(&mut v);
            (v, "pow2_plus1")
        } else if u < 46 {
            // runs of zeros and ones (bit level)
            let len = draw_len(rng, maxbits, lenprof);
            let mut v = vec![0u64; len / 64 + 1];
            let mut pos = 0usize;
            let mut one = true;
            while pos < len {
                let run = if rng.chance(1, 4) { rng.range(1, 3) as usize } else { rng.logrange((len - pos) as u64) as usize };
                if one {
                    for i in pos..(pos + run).min(len) {
                        v[i / 64] |= 1u64 << (i % 64);
                    }
                }
                pos += run;
                one = !one;
            }
            // make sure the top bit (len-1) is set so the length is as drawn
            set_bit(&mut v, len - 1);
            trim(&mut v);
            (v, "bit_runs")
        } else if u < 58 {
            // limb runs from the special limb set
            let nl = (draw_len(rng, maxbits, lenprof) + 63) / 64;
            let mut v = limb_runs(rng, nl.max(1));
            trim(&mut v);
            (v, "limb_runs")
        } else if u < 78 {
            let len = draw_len(rng, maxbits, lenprof);
            let mut v: Vec<u64> = (0..(len + 63) / 64).map(|_| rng.next()).collect();
            let top = (len - 1) % 64;
            let li = v.len() - 1;
            v[li] &= if top == 63 { u64::MAX } else { (1u64 << (top + 1)) - 1 };
            v[li] |= 1u64 << top;
            (v, "random")
        } else if u < 92 {
            // modulus-related exponents
            let mut z = n.to_vec();
            let which = rng.below(7);
            let shape = match which {
                0 => {
                    sub_one(&mut z);
                    "n_minus_1"
                }
                1 => {
                    sub_one(&mut z);
                    let s = {
                        let mut s = 0usize;
                        while s < 64 * k && (z[s / 64] >> (s % 64)) & 1 == 0 {
                            s += 1;
                        }
                        s
                    };
                    let sh = if s == 0 { 0 } else { rng.range(1, s as u64) as usize };
                    shr_vec(&mut z, sh);
                    "n_minus_1_shifted"
                }
                2 => {
                    sub_one(&mut z);
                    shr_vec(&mut z, 1);
                    "half_n_minus_1"
                }
                3 => {
                    sub_one(&mut z);
                    sub_one(&mut z);
                    "n_minus_2"
                }
                4 => {
                    add_one(&mut z);
                    "n_plus_1"
                }
                5 => {
                    // top part of N-1
                    sub_one(&mut z);
                    let sh = rng.below((64 * k) as u64) as usize;
                    shr_vec(&mut z, sh);
                    "n_minus_1_prefix"
                }
                _ => "n_itself",
            };
            trim(&mut z);
            if is_zero(&z) {
                z = vec![1];
            }
            // cheap profile: keep the full modulus-related exponent only 1 time in 8,
            // otherwise its top bits with a log-uniform length
            if lenprof == 2 && !rng.chance(1, 8) {
                let bl = bitlen(&z);
                let keep = rng.logrange(bl as u64) as usize;
                shr_vec(&mut z, bl - keep);
                trim(&mut z);
            }
            (z, shape)
        } else {
            // full length, all ones / alternating
            let len = draw_len(rng, maxbits, lenprof);
            let pat = rng.pick(&[u64::MAX, 0xAAAA_AAAA_AAAA_AAAA, 0x5555_5555_5555_5555, 0x8000_0000_0000_0001, 0x0000_0001_0000_0001]);
            let mut v = vec![pat; (len + 63) / 64];
            let top = (len - 1) % 64;
            let li = v.len() - 1;
            v[li] &= if top == 63 { u64::MAX } else { (1u64 << (top + 1)) - 1 };
            v[li] |= 1u64 << top;
            (v, "pattern")
        }
    };
    trim(&mut e);
    if is_zero(&e) {
        e = vec![1];
    }
    // leading zero limbs
    if rng.chance(1, 5) {
        let z = rng.range(1, 3) as usize;
        e.extend(std::iter::repeat(0).take(z));
    }
    ExpCase { e, shape }
}

pub fn shr_vec(v: &mut Vec<u64>, sh: usize) {
    let ls = sh / 64;
    let bs = sh % 64;
    let n = v.len();
    let mut out = vec![0u64; n];
    for i in 0..n {
        let src = i + ls;
        if src < n {
            let mut x = v[src] >> bs;
            if bs != 0 && src + 1 < n {
                x |= v[src + 1] << (64 - bs);
            }
            out[i] = x;
        }
    }
    *v = out;
}

/// thread CPU time in seconds
pub fn thread_cpu() -> f64 {
    let mut ts = libc_timespec { tv_sec: 0, tv_nsec: 0 };
    unsafe { clock_gettime(CLOCK_THREAD_CPUTIME_ID, &mut ts) };
    ts.tv_sec as f64 + ts.tv_nsec as f64 * 1e-9
}

#[repr(C)]
struct libc_timespec {
    tv_sec: i64,
    tv_nsec: i64,
}
const CLOCK_THREAD_CPUTIME_ID: i32 = 16; // macOS value
unsafe extern "C" {
    fn clock_gettime(clk: i32, ts: *mut libc_timespec) -> i32;
}
