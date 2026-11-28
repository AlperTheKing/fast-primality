mod bench;
mod thread_bench;
use grhprime::{Bases, Config, Integer, Kernel, Method, Schedule, try_check};
use std::{
    env,
    ffi::{OsStr, OsString},
    fs,
    io::{self, Write},
    path::PathBuf,
    process::ExitCode,
};

const USAGE: &str = "grhprime [--threads K] [--schedule gated|eager] [--bases short|wide] [--kernel neon|ref] [--method ours|mr7|mr7-neon|gmp24|gmp31|flint|miller] (N | --file PATH)\ngrhprime bench [--help]\ngrhprime thread-bench [--help]";

struct OutputFd;

impl Write for OutputFd {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        unsafe extern "C" {
            fn write(fd: i32, bytes: *const u8, len: usize) -> isize;
        }
        let n = unsafe { write(1, bytes.as_ptr(), bytes.len()) };
        usize::try_from(n).map_err(|_| io::Error::last_os_error())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(()) // The descriptor has no userspace buffer.
    }
}

fn write_line(text: &str) -> Result<(), String> {
    unsafe extern "C" {
        fn grh_stdout_was_open() -> i32;
    }
    if unsafe { grh_stdout_was_open() } == 0 {
        return Err("stdout was closed at startup".into());
    }
    let mut line = String::with_capacity(text.len() + 1);
    line.push_str(text);
    line.push('\n');
    let mut out = OutputFd;
    out.write_all(line.as_bytes())
        .and_then(|()| out.flush())
        .map_err(|e| format!("stdout: {e}"))
}

fn utf8(value: &OsStr) -> Result<&str, String> {
    value
        .to_str()
        .ok_or_else(|| "expected a UTF-8 argument".into())
}

fn run() -> Result<(), String> {
    let args: Vec<OsString> = env::args_os().skip(1).collect();
    if args.first().is_some_and(|v| v == "bench") {
        return bench::run(&args[1..]);
    }
    if args.first().is_some_and(|v| v == "thread-bench") {
        return thread_bench::run(&args[1..]);
    }
    if args == ["--help"] || args == ["-h"] {
        return write_line(USAGE);
    }
    let mut cfg = Config::default();
    let mut input = None;
    let mut iter = args.iter();
    while let Some(raw) = iter.next() {
        let arg = utf8(raw)?;
        let mut next = || {
            iter.next()
                .ok_or_else(|| format!("missing value for {arg}"))
        };
        match arg {
            "--threads" => {
                cfg.threads = utf8(next()?)?.parse().map_err(|_| "invalid thread count")?;
                if cfg.threads == 0 {
                    return Err("thread count must be positive".into());
                }
            }
            "--schedule" => {
                cfg.schedule = match utf8(next()?)? {
                    "gated" => Schedule::Gated,
                    "eager" => Schedule::Eager,
                    _ => return Err("unknown schedule".into()),
                }
            }
            "--bases" => {
                cfg.bases = match utf8(next()?)? {
                    "short" => Bases::Short,
                    "wide" => Bases::Wide,
                    _ => return Err("unknown base law".into()),
                }
            }
            "--kernel" => {
                cfg.kernel = match utf8(next()?)? {
                    "neon" => Kernel::Neon,
                    "ref" => Kernel::Ref,
                    _ => return Err("unknown kernel".into()),
                }
            }
            "--method" => {
                cfg.method = match utf8(next()?)? {
                    "ours" => Method::Ours,
                    "mr7" => Method::Mr7,
                    "mr7-neon" => Method::Mr7Neon,
                    "gmp24" => Method::Gmp24,
                    "gmp31" => Method::Gmp31,
                    "flint" => Method::Flint,
                    "miller" => Method::Deterministic,
                    _ => return Err("unknown method".into()),
                }
            }
            _ => {
                if input.is_some() {
                    return Err("expected exactly one input".into());
                }
                let text = match arg {
                    "--file" => fs::read_to_string(PathBuf::from(next()?))
                        .map_err(|e| format!("input file: {e}"))?,
                    opt if opt.starts_with("--") => return Err(format!("unknown option {opt}")),
                    n => n.to_owned(),
                };
                input = Some(Integer::parse(&text)?);
            }
        }
    }
    write_line(&try_check(&input.ok_or(USAGE)?, &cfg)?.json())
}

fn main() -> ExitCode {
    match run() {
        Ok(()) => ExitCode::SUCCESS,
        Err(e) => {
            let _ = writeln!(io::stderr().lock(), "{e}");
            ExitCode::from(2)
        }
    }
}
