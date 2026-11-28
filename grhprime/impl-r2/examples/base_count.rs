//! Count the prime bases for screened corpus inputs and optionally time a sample.
use grhprime::bench_units::PowerUnits;
use grhprime::{Integer, is_prime_u64};
use std::{env, error::Error, fs};

unsafe extern "C" {
    fn n_prime_pi(n: u64) -> u64;
    fn grh_thread_ns() -> u64;
}

fn main() -> Result<(), Box<dyn Error>> {
    let mut files = env::args().skip(1).peekable();
    let sample_powers = files.next_if(|flag| flag == "--sample-powers").is_some();
    if files.peek().is_none() {
        return Err("usage: base_count [--sample-powers] CERTIFIED_PRIME_FILE...".into());
    }
    let bases: Vec<_> = if sample_powers {
        (2..).filter(|&a| is_prime_u64(a)).take(128).collect()
    } else {
        Vec::new()
    };
    println!("file,bits,cutoff,base_count,sampled_powers,pow_thread_cpu_ns");
    for file in files {
        let n = Integer::parse(&fs::read_to_string(&file)?)?;
        let cutoff = n
            .grh_prime_base_bound()
            .ok_or("cutoff outside supported range")?;
        let base_count = unsafe { n_prime_pi(cutoff) };
        let mut total = 0;
        let mut samples = 0;
        if sample_powers {
            let mut unit = PowerUnits::new(&n);
            for &base in bases.iter().take_while(|&&a| a <= cutoff) {
                let start = unsafe { grh_thread_ns() };
                unit.run_short(base);
                total += unsafe { grh_thread_ns() } - start;
                if !unit.short_correct(base) {
                    return Err(
                        format!("unexpected half-power residue for {file} at {base}").into(),
                    );
                }
                samples += 1;
            }
        }
        println!(
            "{file},{},{cutoff},{base_count},{samples},{total}",
            n.bits()
        );
    }
    Ok(())
}
