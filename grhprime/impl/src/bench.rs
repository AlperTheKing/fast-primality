//! Block-interleaved, single-thread measurements through the normal library entry point.
use grhprime::{Bases, Config, Integer, Method, Schedule, Verdict, check};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{SystemTime, UNIX_EPOCH};

const ALL_BITS: [usize; 5] = [1024, 2048, 4096, 8192, 16384];
const CLASSES: [&str; 4] = ["phi8", "phi4", "s7", "semiprime"];
const MODES: [(&str, Method, Bases); 6] = [
    ("ours-short", Method::Ours, Bases::Short),
    ("ours-wide", Method::Ours, Bases::Wide),
    ("mr7", Method::Mr7, Bases::Wide),
    ("gmp24", Method::Gmp24, Bases::Auto),
    ("gmp31", Method::Gmp31, Bases::Auto),
    ("flint", Method::Flint, Bases::Auto),
];

const USAGE: &str =
    "grhprime bench [--out DIR] [--reps R>=9] [--bits 1024,2048,4096,8192,16384] [--seed U64]";

struct Options {
    out: PathBuf,
    reps: usize,
    bits: Vec<usize>,
    seed: u64,
}

impl Options {
    fn parse(args: &[String]) -> Result<Self, String> {
        let now = SystemTime::now()
            .duration_since(UNIX_EPOCH)
            .unwrap_or_default();
        let mut opt = Self {
            out: PathBuf::from(format!("bench/run-{}", now.as_nanos())),
            reps: 9,
            bits: ALL_BITS.to_vec(),
            seed: 20261127,
        };
        let mut args = args.iter();
        while let Some(flag) = args.next() {
            let value = args.next().ok_or_else(|| USAGE.to_string())?;
            match flag.as_str() {
                "--out" => opt.out = PathBuf::from(value),
                "--reps" => opt.reps = value.parse().map_err(|_| USAGE)?,
                "--seed" => opt.seed = value.parse().map_err(|_| USAGE)?,
                "--bits" => {
                    let mut bits = Vec::new();
                    for v in value.split(',') {
                        let size = v.parse().map_err(|_| USAGE)?;
                        if !ALL_BITS.contains(&size) || bits.contains(&size) {
                            return Err(USAGE.into());
                        }
                        bits.push(size);
                    }
                    opt.bits = bits;
                }
                _ => return Err(USAGE.into()),
            }
        }
        if opt.reps < 9 {
            return Err("benchmark requires at least nine repetitions".into());
        }
        Ok(opt)
    }
}

struct Order(u64);

impl Order {
    // Deterministic order only. All witnesses come from the production sampler.
    fn shuffle<T>(&mut self, jobs: &mut [T]) {
        for i in (1..jobs.len()).rev() {
            self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
            let mut x = self.0;
            x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
            x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
            x ^= x >> 31;
            jobs.swap(i, (x % (i as u64 + 1)) as usize);
        }
    }
}

fn archive(script: &Path, args: &[&str]) -> Result<(), String> {
    let status = Command::new("python3")
        .arg("-B")
        .arg(script)
        .args(args)
        .status()
        .map_err(|e| e.to_string())?;
    if !status.success() {
        return Err(format!("benchmark archive failed with {status}"));
    }
    Ok(())
}

fn output(path: PathBuf) -> Result<BufWriter<File>, String> {
    File::create(path)
        .map(BufWriter::new)
        .map_err(|e| e.to_string())
}

fn measure(opt: &Options, source: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let mut samples = output(opt.out.join("samples.csv"))?;
    let mut rounds = output(opt.out.join("rounds.csv"))?;
    writeln!(
        samples,
        "bits,class,block,position,method,verdict,branch,rounds_run,cpu_ns"
    )?;
    writeln!(
        rounds,
        "bits,class,block,position,method,round,sample_cpu_ns,pow_cpu_ns,round_cpu_ns"
    )?;
    let mut order = Order(opt.seed);
    for &bits in &opt.bits {
        let mut inputs = Vec::new();
        for label in CLASSES {
            let path = source.join(format!("fixtures/{bits}-{label}.txt"));
            let input = fs::read_to_string(path)?;
            inputs.push(Integer::parse(input.trim())?);
        }
        for block in 1..=opt.reps {
            let mut jobs: Vec<_> = (0..CLASSES.len())
                .flat_map(|c| (0..MODES.len()).map(move |m| (c, m)))
                .collect();
            order.shuffle(&mut jobs);
            for (offset, (c, m)) in jobs.into_iter().enumerate() {
                let position = offset + 1;
                let class = CLASSES[c];
                let (name, method, bases) = &MODES[m];
                let cfg = Config {
                    method: *method,
                    bases: *bases,
                    schedule: Schedule::Gated,
                    threads: 1,
                };
                let result = check(&inputs[c], &cfg);
                let verdict = match result.verdict {
                    Verdict::Prime => "prime",
                    Verdict::ProbablePrime => "probable_prime",
                    Verdict::Composite => "composite",
                };
                writeln!(
                    samples,
                    "{bits},{class},{block},{position},{name},{verdict},{},{},{}",
                    result.branch, result.rounds_run, result.cpu_ns
                )?;
                for r in &result.rounds {
                    writeln!(
                        rounds,
                        "{bits},{class},{block},{position},{name},{},{},{},{}",
                        r.index, r.sample_ns, r.pow_ns, r.cpu_ns
                    )?;
                }
                if (result.verdict == Verdict::Composite) != (class == "semiprime") {
                    return Err(format!(
                        "unexpected {verdict} on certified {bits}-{class} with {name}"
                    )
                    .into());
                }
                if class != "semiprime" && (m < 3) {
                    let expected = if m == 2 { 7 } else { [3, 4, 7][c] };
                    if result.rounds_run != expected {
                        return Err(format!(
                            "{bits}-{class} {name} completed {} of {expected} rounds",
                            result.rounds_run
                        )
                        .into());
                    }
                }
            }
            samples.flush()?;
            rounds.flush()?;
        }
        eprintln!(
            "bench: completed {bits} bits ({} interleaved blocks)",
            opt.reps
        );
    }
    Ok(())
}

pub fn run(args: &[String]) -> Result<(), String> {
    if args == ["--help"] || args == ["-h"] {
        println!("{USAGE}");
        return Ok(());
    }
    let opt = Options::parse(args)?;
    let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("bench");
    if let Some(parent) = opt.out.parent().filter(|p| !p.as_os_str().is_empty()) {
        fs::create_dir_all(parent).map_err(|e| e.to_string())?;
    }
    fs::create_dir(&opt.out).map_err(|e| format!("creating {}: {e}", opt.out.display()))?;
    let script = source.join("archive.py");
    let dest = opt.out.to_str().ok_or("output directory must be UTF-8")?;
    let bits = opt
        .bits
        .iter()
        .map(usize::to_string)
        .collect::<Vec<_>>()
        .join(",");
    let exe = std::env::current_exe().map_err(|e| e.to_string())?;
    let exe = exe.to_str().ok_or("executable path must be UTF-8")?;
    archive(
        &script,
        &[
            "start",
            dest,
            &bits,
            &opt.reps.to_string(),
            &opt.seed.to_string(),
            exe,
            option_env!("GRH_BUILD_PROFILE").unwrap_or("unspecified"),
            option_env!("GRH_BUILD_OPT_LEVEL").unwrap_or("unspecified"),
            option_env!("GRH_BUILD_RUSTFLAGS").unwrap_or("unspecified"),
            option_env!("GRH_BUILD_RUSTC").unwrap_or("unspecified"),
            option_env!("GRH_BUILD_DEBUG").unwrap_or("unspecified"),
            option_env!("GRH_CFLAGS").unwrap_or("unspecified"),
            option_env!("GRH_GMP_VERSION").unwrap_or("unspecified"),
            option_env!("GRH_FLINT_VERSION").unwrap_or("unspecified"),
        ],
    )?;
    measure(&opt, &source).map_err(|e| e.to_string())?;
    archive(&script, &["finish", dest])?;
    println!("{}", opt.out.display());
    Ok(())
}
