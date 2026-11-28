//! In-process campaign runner. Read tab-separated requests, emit one row per configuration.
use grhprime::{Bases, Config, Integer, Kernel, Method, Schedule, Verdict, try_check};
use std::io::{self, BufRead, Write};

fn run(line: &str) -> Result<String, String> {
    let fields: [&str; 10] = line
        .split('\t')
        .collect::<Vec<_>>()
        .try_into()
        .map_err(|_| "expected ten tab-separated fields")?;
    let [
        key,
        id,
        hex,
        kind,
        name,
        law,
        kernel,
        threads,
        schedule,
        count,
    ] = fields;
    let n = Integer::parse(hex)?;
    let cfg = Config {
        method: match name {
            "ours" => Method::Ours,
            "mr7" => Method::Mr7,
            "mr7-neon" => Method::Mr7Neon,
            "gmp24" => Method::Gmp24,
            "gmp31" => Method::Gmp31,
            "flint" => Method::Flint,
            "miller" => Method::Deterministic,
            _ => return Err("unknown method".into()),
        },
        bases: match law {
            "short" => Bases::Short,
            "wide" => Bases::Wide,
            _ => return Err("unknown base law".into()),
        },
        kernel: match kernel {
            "neon" => Kernel::Neon,
            "ref" => Kernel::Ref,
            _ => return Err("unknown kernel".into()),
        },
        threads: threads.parse().map_err(|_| "bad worker count")?,
        schedule: match schedule {
            "eager" => Schedule::Eager,
            "gated" => Schedule::Gated,
            _ => return Err("unknown schedule".into()),
        },
    };
    let count: usize = count.parse().map_err(|_| "bad decision count")?;
    let mut rejected = 0;
    let mut prime = 0;
    let mut passed_stage = [0; 7];
    let mut work = 0u64;
    let mut branch = None;
    let mut rounds = (usize::MAX, 0);
    for _ in 0..count {
        let out = try_check(&n, &cfg)?;
        if branch.replace(out.branch).is_some_and(|v| v != out.branch) {
            return Err(format!("branch changed within configuration {key}"));
        }
        rejected += usize::from(out.verdict == Verdict::Composite);
        prime += usize::from(out.verdict == Verdict::Prime);
        rounds.0 = rounds.0.min(out.rounds_run);
        rounds.1 = rounds.1.max(out.rounds_run);
        work += out.cpu_ns;
        if kind == "extremal" {
            let expected = match out.branch {
                "S7" => 7,
                "Phi4" => 4,
                "Phi8" => 3,
                _ => return Err("expected unscreened extremal composite".into()),
            };
            if cfg.threads != 1
                || !(1..=expected).contains(&out.rounds_run)
                || (out.verdict != Verdict::Composite && expected != out.rounds_run)
            {
                return Err("inconsistent serial stage count".into());
            }
            let passed = out.rounds_run - usize::from(out.verdict == Verdict::Composite);
            for stage in &mut passed_stage[..passed] {
                *stage += 1u64;
            }
        }
    }
    let stages = passed_stage.map(|n| n.to_string()).join(",");
    Ok(format!(
        "{key}\t{id}\t{}\t{kind}\t{name}\t{law}\t{kernel}\t{threads}\t{schedule}\t{count}\t{}\t{rejected}\t{prime}\t{}\t{}\t{}\t{work}\t{stages}",
        n.bits(),
        branch.ok_or("empty run")?,
        count - rejected - prime,
        rounds.0,
        rounds.1
    ))
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut out = io::stdout().lock();
    for line in io::stdin().lock().lines() {
        writeln!(out, "{}", run(&line?)?)?;
        out.flush()?;
    }
    Ok(())
}
