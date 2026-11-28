mod bench;
use grhprime::{Bases, Config, Integer, Method, Schedule, check};
use std::{env, fs, process::ExitCode};

const USAGE: &str = "grhprime [--threads K] [--schedule gated|eager] [--bases short|wide] [--method ours|mr7|gmp24|gmp31|flint] (N | --file PATH)\ngrhprime bench [--help]";
fn run() -> Result<(), String> {
    let args: Vec<_> = env::args().skip(1).collect();
    if args.first().is_some_and(|v| v == "bench") {
        return bench::run(&args[1..]);
    }
    if args == ["--help"] || args == ["-h"] {
        println!("{USAGE}");
        return Ok(());
    }
    let mut cfg = Config::default();
    let mut input = None;
    let mut iter = args.iter();
    while let Some(arg) = iter.next() {
        let mut next = || {
            iter.next()
                .map(String::as_str)
                .ok_or_else(|| format!("missing value for {arg}"))
        };
        match arg.as_str() {
            "--threads" => {
                cfg.threads = next()?.parse().map_err(|_| "invalid thread count")?;
                if cfg.threads == 0 {
                    return Err("thread count must be positive".into());
                }
            }
            "--schedule" => {
                cfg.schedule = match next()? {
                    "gated" => Schedule::Gated,
                    "eager" => Schedule::Eager,
                    _ => return Err("unknown schedule".into()),
                }
            }
            "--bases" => {
                cfg.bases = match next()? {
                    "short" => Bases::Short,
                    "wide" => Bases::Wide,
                    _ => return Err("unknown base law".into()),
                }
            }
            "--method" => {
                cfg.method = match next()? {
                    "ours" => Method::Ours,
                    "mr7" => Method::Mr7,
                    "gmp24" => Method::Gmp24,
                    "gmp31" => Method::Gmp31,
                    "flint" => Method::Flint,
                    _ => return Err("unknown method".into()),
                }
            }
            _ => {
                if input.is_some() {
                    return Err("expected exactly one input".into());
                }
                let text = match arg.as_str() {
                    "--file" => {
                        fs::read_to_string(next()?).map_err(|e| format!("input file: {e}"))?
                    }
                    opt if opt.starts_with("--") => return Err(format!("unknown option {opt}")),
                    n => n.to_owned(),
                };
                input = Some(Integer::parse(&text)?);
            }
        }
    }
    println!("{}", check(&input.ok_or(USAGE)?, &cfg).json());
    Ok(())
}
fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            eprintln!("{e}");
            ExitCode::from(2)
        }
    }
}
