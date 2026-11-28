//! Wall and whole-process CPU clocks for one complete primality decision.
use crate::bench::Order;
use grhprime::{Config, Integer, Method, Schedule, Verdict, check};
use std::{
    fs,
    io::{self, Write},
    time::Instant,
};

const COUNTS: [usize; 5] = [1, 2, 3, 4, 7];
const USAGE: &str = "grhprime thread-bench --file PATH --expect prime|composite [--threads 1,2,3,4,7] [--reps N] [--seed U64]\nDefaults to one thread and one shuffled block. Writes one CSV row per decision.";

unsafe extern "C" {
    fn grh_process_ns() -> u64;
    fn getloadavg(values: *mut f64, count: i32) -> i32;
}

fn load_one() -> Result<f64, String> {
    let mut value = 0.0;
    if unsafe { getloadavg(&mut value, 1) } == 1 {
        Ok(value)
    } else {
        Err("could not read the one-minute load average".into())
    }
}

fn thread_counts(spec: &str) -> Result<Vec<usize>, String> {
    let mut counts = Vec::new();
    for item in spec.split(',') {
        let k = item.parse().map_err(|_| USAGE)?;
        if !COUNTS.contains(&k) || counts.contains(&k) {
            return Err("choose distinct thread counts from 1,2,3,4,7".into());
        }
        counts.push(k);
    }
    Ok(counts)
}

pub(super) fn run(args: &[String]) -> Result<(), String> {
    if args == ["--help"] || args == ["-h"] {
        println!("{USAGE}");
        return Ok(());
    }
    let mut file = None;
    let mut expected = None;
    let mut counts = vec![1];
    let mut seed = 20261127u64;
    let mut reps = 1usize;
    let mut pairs = args.chunks_exact(2);
    for pair in &mut pairs {
        let value = pair[1].as_str();
        match pair[0].as_str() {
            "--file" => file = Some(value),
            "--expect" if matches!(value, "prime" | "composite") => expected = Some(value),
            "--threads" => counts = thread_counts(value)?,
            "--reps" => reps = value.parse().map_err(|_| USAGE)?,
            "--seed" => seed = value.parse().map_err(|_| USAGE)?,
            _ => return Err(USAGE.into()),
        }
    }
    if !pairs.remainder().is_empty() || reps == 0 {
        return Err(USAGE.into());
    }
    let path = file.ok_or(USAGE)?;
    let expected = expected.ok_or(USAGE)?;
    let n = Integer::parse(&fs::read_to_string(path).map_err(|e| format!("{path}: {e}"))?)?;
    let file_csv = path.replace('"', "\"\"");
    let bits = n.bits();

    let mut jobs = Vec::new();
    for threads in counts {
        for (name, method, schedule) in [
            ("ours-gated", Method::Ours, Schedule::Gated),
            ("ours-eager", Method::Ours, Schedule::Eager),
            ("mr7", Method::Mr7, Schedule::Eager),
        ] {
            jobs.push((
                name,
                Config {
                    method,
                    threads,
                    schedule,
                    ..Config::default()
                },
            ));
        }
    }
    let mut out = io::stdout().lock();
    writeln!(out, "file,bits,expected,seed,block,position,method,k,bases,verdict,rounds,wall_ns,total_cpu_ns,load_1m_before,load_1m_after")
        .map_err(|e| e.to_string())?;
    let mut order = Order(seed);
    for block in 1..=reps {
        order.shuffle(&mut jobs);
        for (index, (name, cfg)) in jobs.iter().enumerate() {
            let before = load_one()?;
            let started = Instant::now();
            let cpu_start = unsafe { grh_process_ns() };
            let result = check(&n, cfg);
            let cpu_ns = unsafe { grh_process_ns() } - cpu_start;
            let wall_ns = started.elapsed().as_nanos();
            let after = load_one()?;
            let verdict = result.verdict.as_str();
            if (result.verdict == Verdict::Composite) != (expected == "composite") {
                return Err(format!(
                    "{path}: {name} returned {verdict}, expected {expected}"
                ));
            }
            let position = index + 1;
            writeln!(out, "\"{file_csv}\",{bits},{expected},{seed},{block},{position},{name},{},{},{verdict},{},{wall_ns},{cpu_ns},{before:.6},{after:.6}",
                     cfg.threads, result.bases, result.rounds_run).map_err(|e| e.to_string())?;
        }
        out.flush().map_err(|e| e.to_string())?;
    }
    Ok(())
}
