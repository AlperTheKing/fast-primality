//! Emit measured timing histograms, preserving enough data to recover quantiles.
use grhprime::{Integer, bench_units::sample_costs};
use std::{
    collections::BTreeMap,
    env, fs,
    io::{BufWriter, Write},
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = env::args_os().skip(1).collect();
    let draws: usize = args
        .first()
        .and_then(|s| s.to_str())
        .ok_or("require DRAWS INPUT...")?
        .parse()?;
    if draws < 10_000 || args.len() < 2 {
        return Err("require at least 10000 draws and one certified prime".into());
    }
    let mut out = BufWriter::new(std::io::stdout().lock());
    writeln!(
        out,
        "input,bits,class,law,operation,ns,count,evaluations_per_interval"
    )?;
    for path in &args[1..] {
        let n = Integer::parse(&fs::read_to_string(path)?)?;
        let file = std::path::Path::new(path)
            .file_name()
            .ok_or("missing name")?
            .to_string_lossy();
        let class = match n.limbs()[0] & 7 {
            1 => "phi8",
            5 => "phi4",
            _ => "s7",
        };
        for (law, short) in [("short", true), ("wide", false)] {
            let costs = sample_costs(&n, short, draws);
            for (name, values) in [
                ("retained", costs.retained_ns),
                ("one_symbol", costs.symbol_ns),
                ("clock_pair", costs.clock_pair_ns),
            ] {
                let mut histogram = BTreeMap::<u64, usize>::new();
                for ns in values {
                    *histogram.entry(ns).or_default() += 1;
                }
                for (ns, count) in histogram {
                    writeln!(
                        out,
                        "{file},{},{class},{law},{name},{ns},{count},1",
                        n.bits()
                    )?;
                }
            }
            writeln!(
                out,
                "{file},{},{class},{law},batch_symbol,{},1,{draws}",
                n.bits(),
                costs.symbol_batch_ns
            )?;
        }
        out.flush()?;
    }
    Ok(())
}
