//! Volume test of the verbatim kernel (public API only) against GMP mpz_powm, k = KMIN..=KMAX.
//! usage: bbpow KMIN KMAX CALLS_PER_K SEED
//! Inputs come from the adversarial generators (moduli in all three classes, extreme limbs,
//! bases on both sides of every window threshold, exponents with leading zero limbs, shorter and
//! longer than the modulus). Every output buffer is poisoned first; the output is also checked to
//! be canonical (< N). Single-threaded.

use bbk::generate::*;
use grhprime::Modulus;
use neon_kernel::gmp::*;
use std::ffi::c_void;

struct Z(mpz_t);
impl Z {
    fn new() -> Z {
        unsafe {
            let mut z: mpz_t = std::mem::zeroed();
            __gmpz_init(z.as_mut_ptr());
            Z(z)
        }
    }
    fn set(&mut self, v: &[u64]) {
        unsafe {
            __gmpz_import(self.0.as_mut_ptr(), v.len(), -1, 8, 0, 0, v.as_ptr() as *const c_void);
        }
    }
    fn get(&self, out: &mut [u64]) {
        out.fill(0);
        let mut cnt = 0usize;
        unsafe {
            let sz = (*self.0.as_ptr())._mp_size.unsigned_abs() as usize;
            assert!(sz <= out.len());
            __gmpz_export(out.as_mut_ptr() as *mut c_void, &mut cnt, -1, 8, 0, 0, self.0.as_ptr());
        }
    }
}
impl Drop for Z {
    fn drop(&mut self) {
        unsafe { __gmpz_clear(self.0.as_mut_ptr()) }
    }
}

fn hex(v: &[u64]) -> String {
    let mut s = String::from("0x");
    let mut started = false;
    for &l in v.iter().rev() {
        if started {
            s.push_str(&format!("{:016x}", l));
        } else if l != 0 {
            s.push_str(&format!("{:x}", l));
            started = true;
        }
    }
    if !started {
        s.push('0');
    }
    s
}

fn lt(a: &[u64], b: &[u64]) -> bool {
    for i in (0..a.len()).rev() {
        if a[i] != b[i] {
            return a[i] < b[i];
        }
    }
    false
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let kmin: usize = a[1].parse().unwrap();
    let kmax: usize = a[2].parse().unwrap();
    let per_k: u64 = a[3].parse().unwrap();
    let seed: u64 = a[4].parse().unwrap();
    let (mut zn, mut ze, mut zb, mut zr) = (Z::new(), Z::new(), Z::new(), Z::new());
    let mut total = 0u64;
    for k in kmin..=kmax {
        let mut rng = Rng::new(seed ^ ((k as u64) << 40) ^ 0xB1AC_B0C5);
        let mut n = vec![0u64; k];
        let mut out = vec![0u64; k];
        let mut want = vec![0u64; k];
        let mut e: Vec<u64> = Vec::new();
        let mut done = 0u64;
        let mut cls = [0u64; 3];
        let mut win = 0u64;
        let mut triv = 0u64;
        let mut long_e = 0u64;
        while done < per_k {
            let class = match rng.below(3) {
                0 => MClass::Norm,
                1 => MClass::Band,
                _ => MClass::Scaled,
            };
            cls[class as usize] += 1;
            gen_modulus(&mut rng, &mut n, class);
            let md = Modulus::new(&n);
            zn.set(&n);
            let nc = (1 + rng.below(32)).min(per_k - done);
            for _ in 0..nc {
                let b = match rng.below(20) {
                    0 => rng.below(2),
                    1 => BASE_SPECIAL[rng.below(BASE_SPECIAL.len() as u64) as usize],
                    2 => 2 + rng.below(2_642_300),
                    _ => gen_base(&mut rng),
                };
                gen_exp(&mut rng, k, &mut e, 3 * k + 1);
                if b <= 2_642_245 {
                    win += 1;
                }
                if b < 2 || (e[0] == 1 && e[1..].iter().all(|&w| w == 0)) {
                    triv += 1;
                }
                if e.len() > k {
                    long_e += 1;
                }
                out.fill(0xDEAD_BEEF_DEAD_BEEF);
                md.pow_limb(b, &e, &mut out);
                ze.set(&e);
                zb.set(&[b]);
                unsafe {
                    __gmpz_powm(zr.0.as_mut_ptr(), zb.0.as_ptr(), ze.0.as_ptr(), zn.0.as_ptr());
                }
                zr.get(&mut want);
                if out != want || !lt(&out, &n) {
                    println!(
                        "FAIL k={} class={:?} N={} b={:#x} e={} got={} want={}",
                        k,
                        class,
                        hex(&n),
                        b,
                        hex(&e),
                        hex(&out),
                        hex(&want)
                    );
                    std::process::exit(1);
                }
            }
            done += nc;
        }
        total += done;
        println!(
            "k={} calls={} moduli(norm,band,scaled)={:?} window_path={} trivial={} e_longer_than_k={} ALL MATCH",
            k, done, cls, win, triv, long_e
        );
    }
    println!("TOTAL {} calls, all equal to mpz_powm and canonical", total);
}
