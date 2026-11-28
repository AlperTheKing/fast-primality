//! Single-thread, block-interleaved timing on the verified corpus.
use grhprime::bench_units::{PowerUnit, PowerUnits};
use grhprime::{Bases, Config, Integer, Kernel, Method, Outcome, Schedule, Verdict, check};
use std::error::Error;
use std::ffi::{OsStr, OsString, c_int, c_void};
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::{Path, PathBuf};
use std::process::Command;
use std::time::{SystemTime, UNIX_EPOCH};

type BenchResult<T> = Result<T, Box<dyn Error>>;

const ALL_BITS: [usize; 9] = [512, 768, 1024, 1536, 2048, 3072, 4096, 8192, 16384];
const OFFSETS: [usize; 16] = [
    0, 1088, 2176, 3264, 4352, 5440, 6528, 7616, 8704, 9792, 10880, 11968, 13056, 14144, 15232,
    16384,
];
type Column = (&'static str, Method, Bases, Kernel);
const LEGACY: [Column; 8] = [
    ("ours-short", Method::Ours, Bases::Short, Kernel::Neon),
    ("ours-wide", Method::Ours, Bases::Wide, Kernel::Neon),
    ("ours-short-ref", Method::Ours, Bases::Short, Kernel::Ref),
    ("mr7", Method::Mr7, Bases::Wide, Kernel::Neon),
    ("mr7-neon", Method::Mr7Neon, Bases::Wide, Kernel::Neon),
    ("gmp24", Method::Gmp24, Bases::Auto, Kernel::Neon),
    ("gmp31", Method::Gmp31, Bases::Auto, Kernel::Neon),
    ("flint", Method::Flint, Bases::Auto, Kernel::Neon),
];
const SQFT3: Column = ("sqft3", Method::Sqft3, Bases::Auto, Kernel::Neon);
const FINAL: [Column; 10] = [
    LEGACY[0],
    LEGACY[1],
    SQFT3,
    ("rqft", Method::Rqft, Bases::Auto, Kernel::Neon),
    ("best", Method::Best, Bases::Short, Kernel::Neon),
    LEGACY[3],
    LEGACY[4],
    LEGACY[5],
    LEGACY[6],
    LEGACY[7],
];
const CALIBRATION: [Column; 2] = [LEGACY[0], SQFT3];
const COUNTER_HEADER: &str = "cpu_ns_before,cpu_ns_after,cycles_before,cycles_after,instructions_before,instructions_after,cpu_ns,cycles,instructions";
const USAGE: &str = "grhprime bench [--bits 512,768,1024,1536,2048,3072,4096,8192,16384] [--series final|calibration|legacy] [--out NEW_DIR] [--reps R] [--seed U64]\n\
     grhprime bench --probe-stack PRIME_FILE [--out NEW_DIR] [--reps VISITS_PER_OFFSET] [--seed U64]\n\
     Campaign defaults to 32 blocks through 2048 bits and 16 above. The 4096-bit fixed-operand probe defaults to 16 visits per offset.";

struct Options {
    series: &'static str,
    out: PathBuf,
    reps: Option<usize>,
    bits: Vec<usize>,
    seed: u64,
    probe: Option<PathBuf>,
}

fn minimum_blocks(bits: usize) -> usize {
    if bits <= 2048 { 32 } else { OFFSETS.len() }
}

impl Options {
    fn parse(args: &[OsString]) -> BenchResult<Self> {
        let now = SystemTime::now().duration_since(UNIX_EPOCH)?.as_nanos();
        let mut opt = Self {
            series: "final",
            out: PathBuf::from(format!("bench/run-{now}")),
            reps: None,
            bits: ALL_BITS.to_vec(),
            seed: 20261127,
            probe: None,
        };
        let mut selected_bits = false;
        let mut args = args.iter();
        while let Some(flag) = args.next() {
            let value = args.next().ok_or(USAGE)?;
            match flag.to_str().ok_or(USAGE)? {
                "--series" => {
                    opt.series = match value.to_str() {
                        Some("final") => "final",
                        Some("legacy") => "legacy",
                        Some("calibration") => "calibration",
                        _ => return Err(USAGE.into()),
                    }
                }
                "--out" => opt.out = PathBuf::from(value),
                "--reps" => opt.reps = Some(value.to_str().ok_or(USAGE)?.parse()?),
                "--seed" => opt.seed = value.to_str().ok_or(USAGE)?.parse()?,
                "--probe-stack" => opt.probe = Some(PathBuf::from(value)),
                "--bits" => {
                    selected_bits = true;
                    let mut bits = Vec::new();
                    for v in value.to_str().ok_or(USAGE)?.split(',') {
                        let size = v.parse()?;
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
        if opt.probe.is_some() {
            if selected_bits || opt.reps.is_some_and(|r| r < 4) {
                return Err(
                    "stack probe takes a 4096-bit prime file and at least four visits per offset"
                        .into(),
                );
            }
        } else if let Some(r) = opt.reps {
            let minimum = opt.bits.iter().map(|&b| minimum_blocks(b)).max().unwrap();
            if r < minimum {
                return Err(format!("selected sizes require at least {minimum} blocks").into());
            }
        }
        Ok(opt)
    }
}

pub(super) struct Order(pub(super) u64);

impl Order {
    // Only the order is reproducible. Witnesses use the production sampler.
    pub(super) fn shuffle<T>(&mut self, jobs: &mut [T]) {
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

#[repr(C)]
#[derive(Default)]
struct Counters {
    cpu_ns: u64,
    cycles: u64,
    instructions: u64,
}

unsafe extern "C" {
    fn grh_measure(
        offset: usize,
        call: extern "C" fn(*mut c_void),
        ctx: *mut c_void,
        before: *mut Counters,
        after: *mut Counters,
    ) -> c_int;
}

struct Reading {
    before: Counters,
    after: Counters,
}

impl Reading {
    fn write_csv(&self, stream: &mut BufWriter<File>) -> std::io::Result<()> {
        let (a, b) = (&self.before, &self.after);
        writeln!(
            stream,
            "{},{},{},{},{},{},{},{},{}",
            a.cpu_ns,
            b.cpu_ns,
            a.cycles,
            b.cycles,
            a.instructions,
            b.instructions,
            b.cpu_ns - a.cpu_ns,
            b.cycles - a.cycles,
            b.instructions - a.instructions
        )
    }
}

struct Job<F, T> {
    call: Option<F>,
    result: Option<T>,
}

extern "C" fn invoke<F: FnOnce() -> T, T>(context: *mut c_void) {
    // grh_measure calls back once, synchronously, with this exact Job type.
    let job = unsafe { &mut *context.cast::<Job<F, T>>() };
    job.result = Some(job.call.take().unwrap()());
}

fn timed<F: FnOnce() -> T, T>(offset: usize, call: F) -> BenchResult<(T, Reading)> {
    let mut job = Job {
        call: Some(call),
        result: None,
    };
    let mut before = Counters::default();
    let mut after = Counters::default();
    let rc = unsafe {
        grh_measure(
            offset,
            invoke::<F, T>,
            (&raw mut job).cast(),
            &mut before,
            &mut after,
        )
    };
    if rc != 0 {
        return Err(format!(
            "reading process performance counters: {}",
            std::io::Error::last_os_error()
        )
        .into());
    }
    if before.cpu_ns >= after.cpu_ns
        || before.cycles >= after.cycles
        || before.instructions >= after.instructions
    {
        return Err("a required CPU counter failed to advance".into());
    }
    Ok((job.result.unwrap(), Reading { before, after }))
}

struct Input {
    file: String,
    class: String,
    symbol5: i32,
    prime: bool,
    n: Integer,
}

fn load_inputs(source: &Path, list: &Path, bits: usize) -> BenchResult<Vec<Input>> {
    let content = fs::read_to_string(list)?;
    let mut lines = content.lines();
    if lines.next() != Some("file\tbits\tclass\tsymbol5\tkind") {
        return Err("invalid verified input list header".into());
    }
    let mut inputs = Vec::new();
    for row in lines {
        let fields: Vec<_> = row.split('\t').collect();
        let [file, size, class, symbol, kind] = fields.as_slice() else {
            return Err("invalid verified input list".into());
        };
        if size.parse::<usize>()? != bits {
            continue;
        }
        if file.contains([',', '"']) || class.contains([',', '"']) {
            return Err("invalid corpus CSV identifier".into());
        }
        let n = Integer::parse(&fs::read_to_string(source.join(file))?)?;
        if n.bits() != bits {
            return Err(format!("input length disagrees with list: {file}").into());
        }
        let prime = match *kind {
            "prime" => true,
            "composite" => false,
            _ => return Err(format!("unknown input kind {kind}").into()),
        };
        inputs.push(Input {
            file: file.to_string(),
            class: class.to_string(),
            symbol5: symbol.parse()?,
            prime,
            n,
        });
    }
    if inputs.is_empty() {
        return Err(format!("no verified inputs for {bits} bits").into());
    }
    Ok(inputs)
}

fn validate_decision(input: &Input, method: Method, result: &Outcome) -> BenchResult<()> {
    if (result.verdict == Verdict::Composite) == input.prime {
        return Err(format!(
            "wrong {:?} verdict on {}: {:?}",
            method, input.file, result.verdict
        )
        .into());
    }
    let expected = match method {
        Method::Mr7 | Method::Mr7Neon | Method::Ours if !input.prime => 1,
        Method::Mr7 | Method::Mr7Neon => 7,
        Method::Ours => match input.n.limbs()[0] & 7 {
            1 => 3,
            5 => 4,
            _ => 7,
        },
        _ => return Ok(()),
    };
    if result.rounds_run != expected || result.rounds.iter().any(|r| r.pow_ns == 0) {
        return Err(format!(
            "unexpected number of long powers on {} with {:?}, expected {expected}, saw {} rounds",
            input.file, method, result.rounds_run
        )
        .into());
    }
    Ok(())
}

fn measure(opt: &Options, source: &Path) -> BenchResult<()> {
    let mut samples = BufWriter::new(File::create(opt.out.join("samples.csv"))?);
    let mut rounds = BufWriter::new(File::create(opt.out.join("rounds.csv"))?);
    writeln!(
        samples,
        "file,bits,class,symbol5,kind,block,position,offset_bytes,method,verdict,branch,rounds_run,selected_method,false_pass_bound,{COUNTER_HEADER}"
    )?;
    writeln!(
        rounds,
        "file,bits,class,block,position,offset_bytes,method,round,sample_cpu_ns,pow_cpu_ns,round_cpu_ns"
    )?;
    let methods = match opt.series {
        "legacy" => &LEGACY[..],
        "calibration" => &CALIBRATION[..],
        _ => &FINAL[..],
    };
    let mut order = Order(opt.seed);
    for &bits in &opt.bits {
        let mut inputs = load_inputs(&source.join("corpus"), &opt.out.join("inputs.tsv"), bits)?;
        if opt.series == "calibration" {
            inputs.retain(|input| input.prime);
        }
        let mut units: Vec<_> = inputs
            .iter()
            .map(|input| PowerUnits::new(&input.n))
            .collect();
        let blocks = opt.reps.unwrap_or_else(|| minimum_blocks(bits));
        let mut offsets = OFFSETS;
        for block in 1..=blocks {
            let slot = (block - 1) % offsets.len();
            if slot == 0 {
                order.shuffle(&mut offsets);
            }
            let offset = offsets[slot];
            let mut jobs = Vec::new();
            for i in 0..inputs.len() {
                // The reference decision series stops at 4096 bits. Its unit spans all sizes.
                for (m, &(_, _, _, kernel)) in methods.iter().enumerate() {
                    if kernel != Kernel::Ref || bits <= 4096 {
                        jobs.push((i, m));
                    }
                }
                if opt.series != "calibration" {
                    jobs.extend((0..PowerUnit::ALL.len()).map(|u| (i, methods.len() + u)));
                }
            }
            order.shuffle(&mut jobs);
            for (j, (i, m)) in jobs.into_iter().enumerate() {
                let position = j + 1;
                let input = &inputs[i];
                let file = &input.file;
                let class = &input.class;
                let kind = if input.prime { "prime" } else { "composite" };
                let (name, verdict, branch, count, selected, bound, reading) = if m < methods.len()
                {
                    let (name, method, bases, kernel) = methods[m];
                    let cfg = Config {
                        method,
                        bases,
                        kernel,
                        schedule: Schedule::Gated,
                        threads: 1,
                    };
                    let (result, reading) = timed(offset, || check(&input.n, &cfg))?;
                    validate_decision(input, method, &result)?;
                    for r in &result.rounds {
                        writeln!(
                            rounds,
                            "{file},{bits},{class},{block},{position},{offset},{name},{},{},{},{}",
                            r.index, r.sample_ns, r.pow_ns, r.cpu_ns
                        )?;
                    }
                    (
                        name,
                        result.verdict.as_str(),
                        result.branch,
                        result.rounds_run,
                        result.selected_method.unwrap_or(""),
                        result
                            .false_pass_bound
                            .map_or_else(String::new, |b| b.to_string()),
                        reading,
                    )
                } else {
                    let unit = PowerUnit::ALL[m - methods.len()];
                    let runner = &mut units[i];
                    let operand = runner.prepare(unit, input.prime);
                    let ((), reading) = timed(offset, || runner.run(unit, &operand))?;
                    let name = unit.name();
                    if !runner.correct(unit, &operand) {
                        return Err(format!("incorrect {name} residue on {file}").into());
                    }
                    (name, "residue_ok", "unit", 0, "", String::new(), reading)
                };
                write!(
                    samples,
                    "{file},{bits},{class},{},{kind},{block},{position},{offset},{name},{verdict},{branch},{count},{selected},{bound},",
                    input.symbol5
                )?;
                reading.write_csv(&mut samples)?;
            }
            samples.flush()?;
            rounds.flush()?;
        }
        eprintln!("bench: completed {bits} bits ({blocks} blocks)");
    }
    Ok(())
}

fn hex(n: &Integer) -> String {
    use std::fmt::Write as _;
    let mut limbs = n.limbs().iter().rev();
    let mut output = format!("0x{:x}", limbs.next().unwrap());
    for limb in limbs {
        write!(output, "{limb:016x}").unwrap();
    }
    output
}

fn probe(opt: &Options, file: &Path) -> BenchResult<()> {
    let n = Integer::parse(&fs::read_to_string(file)?)?;
    if n.bits() != 4096 || n.limbs()[0] & 1 == 0 {
        return Err("stack probe requires an odd 4096-bit prime".into());
    }
    let visits = opt.reps.unwrap_or(16);
    let mut unit = PowerUnits::new(&n);
    let base = unit.wide_base();
    fs::write(
        opt.out.join("probe_operands.txt"),
        format!(
            "n={}\nbase={}\nexponent=(n-1)/2\nseed={}\nvisits={}\n",
            hex(&n),
            hex(&base),
            opt.seed,
            visits
        ),
    )?;
    let mut samples = BufWriter::new(File::create(opt.out.join("probe_samples.csv"))?);
    writeln!(samples, "visit,position,offset_bytes,{COUNTER_HEADER}")?;
    let mut results: [Vec<(u64, u64)>; OFFSETS.len()] = Default::default();
    let mut order = Order(opt.seed);
    let mut slots: Vec<_> = (0..OFFSETS.len()).collect();
    for visit in 1..=visits {
        order.shuffle(&mut slots);
        for (position, &slot) in slots.iter().enumerate() {
            let offset = OFFSETS[slot];
            let ((), reading) = timed(offset, || unit.run_wide(&base))?;
            if !unit.wide_correct(&base) {
                return Err("incorrect stack probe power".into());
            }
            results[slot].push((
                reading.after.cycles - reading.before.cycles,
                reading.after.instructions - reading.before.instructions,
            ));
            write!(samples, "{visit},{},{offset},", position + 1)?;
            reading.write_csv(&mut samples)?;
        }
        samples.flush()?;
    }
    let mut summary = BufWriter::new(File::create(opt.out.join("probe_summary.csv"))?);
    writeln!(
        summary,
        "offset_bytes,samples,minimum_cycles,second_cycles,third_cycles,first_half_min_cycles,second_half_min_cycles,minimum_instructions,maximum_instructions"
    )?;
    for (offset, rows) in OFFSETS.iter().zip(results) {
        let mut cycles: Vec<_> = rows.iter().map(|v| v.0).collect();
        let (a, b) = cycles.split_at(visits / 2);
        let first_half = *a.iter().min().unwrap();
        let second_half = *b.iter().min().unwrap();
        cycles.sort_unstable();
        let ins = rows.iter().map(|v| v.1);
        writeln!(
            summary,
            "{offset},{visits},{},{},{},{first_half},{second_half},{},{}",
            cycles[0],
            cycles[1],
            cycles[2],
            ins.clone().min().unwrap(),
            ins.max().unwrap()
        )?;
    }
    summary.flush()?;
    Ok(())
}

fn archive(script: &Path, action: &str, output: &Path, args: &[&OsStr]) -> BenchResult<()> {
    let status = Command::new("python3")
        .arg("-B")
        .arg(script)
        .arg(action)
        .arg(output)
        .args(args)
        .status()?;
    if !status.success() {
        return Err(format!("benchmark archive failed with {status}").into());
    }
    Ok(())
}

fn run_inner(args: &[OsString]) -> BenchResult<()> {
    if args == ["--help"] || args == ["-h"] {
        println!("{USAGE}");
        return Ok(());
    }
    let opt = Options::parse(args)?;
    if let Some(parent) = opt.out.parent().filter(|p| !p.as_os_str().is_empty()) {
        fs::create_dir_all(parent)?;
    }
    fs::create_dir(&opt.out).map_err(|e| format!("creating {}: {e}", opt.out.display()))?;
    if let Some(path) = &opt.probe {
        probe(&opt, path)?;
    } else {
        let source = Path::new(env!("CARGO_MANIFEST_DIR")).join("bench");
        let script = source.join("archive_v2.py");
        let bits = opt
            .bits
            .iter()
            .map(usize::to_string)
            .collect::<Vec<_>>()
            .join(",");
        let exe = std::env::current_exe()?;
        archive(
            &script,
            "start",
            &opt.out,
            &[
                OsStr::new(&bits),
                OsStr::new(&opt.reps.unwrap_or(0).to_string()),
                OsStr::new(&opt.seed.to_string()),
                exe.as_os_str(),
                OsStr::new(option_env!("GRH_BUILD_PROFILE").unwrap_or("unspecified")),
                OsStr::new(option_env!("GRH_BUILD_OPT_LEVEL").unwrap_or("unspecified")),
                OsStr::new(option_env!("GRH_BUILD_RUSTFLAGS").unwrap_or("unspecified")),
                OsStr::new(option_env!("GRH_BUILD_RUSTC").unwrap_or("unspecified")),
                OsStr::new(option_env!("GRH_BUILD_DEBUG").unwrap_or("unspecified")),
                OsStr::new(option_env!("GRH_CFLAGS").unwrap_or("unspecified")),
                OsStr::new(option_env!("GRH_GMP_VERSION").unwrap_or("unspecified")),
                OsStr::new(option_env!("GRH_FLINT_VERSION").unwrap_or("unspecified")),
                OsStr::new(opt.series),
            ],
        )?;
        measure(&opt, &source)?;
        archive(&script, "finish", &opt.out, &[])?;
    }
    println!("{}", opt.out.display());
    Ok(())
}

pub fn run(args: &[OsString]) -> Result<(), String> {
    run_inner(args).map_err(|e| e.to_string())
}
