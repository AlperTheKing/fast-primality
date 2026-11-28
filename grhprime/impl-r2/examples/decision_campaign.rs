//! In-process campaign runner. Read tab-separated requests, emit one row per configuration.
use grhprime::{Bases, Config, Integer, Kernel, Method, Schedule, Verdict, try_check};
use std::io::{self, BufRead, Write};

fn run(line: &str, details: bool) -> Result<String, String> {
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
        method: name.parse::<Method>()?,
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
    let mut mixed = false;
    let mut selected = None;
    let mut branches = std::collections::BTreeMap::new();
    let mut rounds = (usize::MAX, 0);
    for _ in 0..count {
        let out = try_check(&n, &cfg)?;
        if details {
            let route = out.selected_method.unwrap_or(name);
            if selected.replace(route).is_some_and(|prev| prev != route) {
                return Err(format!("method changed within configuration {key}"));
            }
            *branches.entry(out.branch).or_insert(0usize) += 1;
        }
        if branch.replace(out.branch).is_some_and(|v| v != out.branch) {
            mixed = true;
        }
        rejected += usize::from(out.verdict == Verdict::Composite);
        prime += usize::from(out.verdict == Verdict::Prime);
        rounds.0 = rounds.0.min(out.rounds_run);
        rounds.1 = rounds.1.max(out.rounds_run);
        work += out.cpu_ns;
        if kind == "extremal" {
            let expected = match out.selected_method.unwrap_or(out.branch) {
                "S7" => 7,
                "Phi4" => 4,
                "Phi8" => 3,
                "sqft3" => 2,
                _ => return Err(format!("unexpected extremal screen {}", out.branch)),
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
    let extra = if details {
        let counts = branches
            .iter()
            .map(|(b, n)| format!("{b}={n}"))
            .collect::<Vec<_>>()
            .join(",");
        format!("\t{}\t{}", selected.ok_or("empty run")?, counts)
    } else {
        String::new()
    };
    Ok(format!(
        "{key}\t{id}\t{}\t{kind}\t{name}\t{law}\t{kernel}\t{threads}\t{schedule}\t{count}\t{}\t{rejected}\t{prime}\t{}\t{}\t{}\t{work}\t{stages}{extra}",
        n.bits(),
        if mixed {
            "mixed"
        } else {
            branch.ok_or("empty run")?
        },
        count - rejected - prime,
        rounds.0,
        rounds.1
    ))
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let details = std::env::args().nth(1).as_deref() == Some("--details");
    let mut out = io::stdout().lock();
    for line in io::stdin().lock().lines() {
        writeln!(out, "{}", run(&line?, details)?)?;
        out.flush()?;
    }
    Ok(())
}
