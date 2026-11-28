//! Wall and whole-process CPU clocks for one complete primality decision.
use crate::bench::Order;
use grhprime::{Bases, Config, Integer, Method, Schedule, Verdict, check};
use std::{
    ffi::OsString,
    fs,
    io::{self, Write},
    path::Path,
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

pub(super) fn run(args: &[OsString]) -> Result<(), String> {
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
        let text = || pair[1].to_str().ok_or(USAGE);
        match pair[0].to_str().ok_or(USAGE)? {
            "--file" => file = Some(Path::new(&pair[1])),
            "--expect" if matches!(text()?, "prime" | "composite") => expected = Some(text()?),
            "--threads" => counts = thread_counts(text()?)?,
            "--reps" => reps = text()?.parse().map_err(|_| USAGE)?,
            "--seed" => seed = text()?.parse().map_err(|_| USAGE)?,
            _ => return Err(USAGE.into()),
        }
    }
    if !pairs.remainder().is_empty() || reps == 0 {
        return Err(USAGE.into());
    }
    let path = file.ok_or(USAGE)?;
    let expected = expected.ok_or(USAGE)?;
    let n =
        Integer::parse(&fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?)?;
    let file_csv = path.to_string_lossy().replace('"', "\"\"");
    let bits = n.bits();

    let mut jobs = Vec::new();
    for threads in counts {
        for (name, method, schedule) in [
            ("ours-gated", Method::Ours, Schedule::Gated),
            ("ours-eager", Method::Ours, Schedule::Eager),
            ("mr7-neon", Method::Mr7Neon, Schedule::Eager),
        ] {
            jobs.push((
                name,
                Config {
                    method,
                    bases: if method == Method::Ours {
                        Bases::Short
                    } else {
                        Bases::Wide
                    },
                    threads,
                    schedule,
                    ..Config::default()
                },
            ));
        }
    }
    let mut out = io::stdout().lock();
    writeln!(out, "file,bits,expected,seed,block,position,method,k,bases,verdict,rounds,wall_ns,total_cpu_ns,worker_cpu_ns,serial_cpu_ns,critical_path_ns,load_1m_before,load_1m_after")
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
                    "{}: {name} returned {verdict}, expected {expected}",
                    path.display()
                ));
            }
            let position = index + 1;
            let lanes = result
                .worker_cpu_ns
                .iter()
                .map(u64::to_string)
                .collect::<Vec<_>>()
                .join(" ");
            let ideal =
                result.serial_cpu_ns + result.worker_cpu_ns.iter().max().copied().unwrap_or(0);
            if ideal != result.critical_path_ns || result.worker_cpu_ns.len() > cfg.threads {
                return Err(format!("inconsistent CPU accounting for {name}"));
            }
            writeln!(out, "\"{file_csv}\",{bits},{expected},{seed},{block},{position},{name},{},{},{verdict},{},{wall_ns},{cpu_ns},{lanes},{},{},{before:.6},{after:.6}",
                     cfg.threads, result.bases, result.rounds_run, result.serial_cpu_ns, ideal).map_err(|e| e.to_string())?;
        }
        out.flush().map_err(|e| e.to_string())?;
    }
    Ok(())
}
