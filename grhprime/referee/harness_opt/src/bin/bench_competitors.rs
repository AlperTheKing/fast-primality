use grhprime::bench_units::{PowerUnit, PowerUnits};
use grhprime::{Bases, Config, Kernel, Method, Schedule, Verdict, check};
use referee_harness_opt::{
    OFFSETS, Rng, load_average, load_corpus, median_f64, run_at_offset, verify_stack_offsets,
};
use std::collections::BTreeMap;
use std::env;
use std::fs::{self, File};
use std::io::{BufWriter, Write};
use std::path::Path;
use std::time::Instant;

#[derive(Clone, Copy)]
enum Col {
    OursShort,
    Sqft3,
    Rqft,
    Sqft3T2,
    RqftT2Eager,
    RqftT2Gated,
    UnitMpzWide,
    UnitMpzTwo,
    UnitNeonWide,
    UnitNeonShort,
}

impl Col {
    fn name(self) -> &'static str {
        match self {
            Col::OursShort => "ours-short",
            Col::Sqft3 => "sqft3",
            Col::Rqft => "rqft",
            Col::Sqft3T2 => "sqft3-2t",
            Col::RqftT2Eager => "rqft-2t-eager",
            Col::RqftT2Gated => "rqft-2t-gated",
            Col::UnitMpzWide => "unit-mpz-wide",
            Col::UnitMpzTwo => "unit-mpz-base2",
            Col::UnitNeonWide => "unit-neon-wide",
            Col::UnitNeonShort => "unit-neon-short",
        }
    }
}

fn main() {
    let args: Vec<String> = env::args().collect();
    let label = args.get(1).map(|s| s.as_str()).unwrap_or("orig");
    let bits_arg = args
        .get(2)
        .map(|s| s.as_str())
        .unwrap_or("512,768,1024,1536,2048,4096");
    let out_dir = args
        .get(3)
        .map(|s| s.as_str())
        .unwrap_or("../results/competitors");
    let bits_list: Vec<usize> = bits_arg
        .split(',')
        .map(|s| s.parse().unwrap())
        .collect();

    fs::create_dir_all(out_dir).unwrap();
    let deltas = verify_stack_offsets();
    let load0 = load_average();
    eprintln!("[{label}] load_start={load0:?} deltas_ok={}", deltas.len());

    let corpus = Path::new("../crate/bench/corpus");
    let mut sum_out = BufWriter::new(
        File::create(Path::new(out_dir).join(format!("{label}_summary.csv"))).unwrap(),
    );
    writeln!(
        sum_out,
        "label,bits,class,method,inputs,blocks,mean_min_cyc,mean_med_offset_cyc,mean_min_wall_ns,mean_min_units,mean_min_cpu_ns"
    )
    .unwrap();

    let cols = [
        Col::OursShort,
        Col::Sqft3,
        Col::Rqft,
        Col::Sqft3T2,
        Col::RqftT2Eager,
        Col::RqftT2Gated,
        Col::UnitMpzWide,
        Col::UnitMpzTwo,
        Col::UnitNeonWide,
        Col::UnitNeonShort,
    ];

    let mut rng = Rng(0xc0de_2026);
    for &bits in &bits_list {
        let inputs = load_corpus(corpus, bits);
        let blocks = if bits <= 1536 { 16 } else { 16 };
        let mut units: Vec<PowerUnits> = inputs.iter().map(|i| PowerUnits::new(&i.n)).collect();

        // Key: (input_idx, col_idx) -> Vec<(slot, cycles, cpu_ns, wall_ns)>
        let mut raw: BTreeMap<(usize, usize), Vec<(usize, u64, u64, u64)>> = BTreeMap::new();
        let mut offsets: Vec<usize> = (0..OFFSETS.len()).collect();

        for block in 0..blocks {
            let slot_idx = block % OFFSETS.len();
            if slot_idx == 0 {
                rng.shuffle(&mut offsets);
            }
            let slot = offsets[slot_idx];
            let mut jobs: Vec<(usize, usize)> = Vec::new();
            for i in 0..inputs.len() {
                for c in 0..cols.len() {
                    jobs.push((i, c));
                }
            }
            rng.shuffle(&mut jobs);
            for (i, c) in jobs {
                let inp = &inputs[i];
                let col = cols[c];
                let (cyc, cpu_ns, wall_ns) = match col {
                    Col::OursShort | Col::Sqft3 | Col::Rqft | Col::Sqft3T2 | Col::RqftT2Eager | Col::RqftT2Gated => {
                        let cfg = match col {
                            Col::OursShort => Config {
                                method: Method::Ours,
                                bases: Bases::Short,
                                kernel: Kernel::Neon,
                                threads: 1,
                                schedule: Schedule::Gated,
                            },
                            Col::Sqft3 => Config {
                                method: Method::Sqft3,
                                bases: Bases::Auto,
                                kernel: Kernel::Neon,
                                threads: 1,
                                schedule: Schedule::Gated,
                            },
                            Col::Rqft => Config {
                                method: Method::Rqft,
                                bases: Bases::Auto,
                                kernel: Kernel::Neon,
                                threads: 1,
                                schedule: Schedule::Gated,
                            },
                            Col::Sqft3T2 => Config {
                                method: Method::Sqft3,
                                bases: Bases::Auto,
                                kernel: Kernel::Neon,
                                threads: 2,
                                schedule: Schedule::Eager,
                            },
                            Col::RqftT2Eager => Config {
                                method: Method::Rqft,
                                bases: Bases::Auto,
                                kernel: Kernel::Neon,
                                threads: 2,
                                schedule: Schedule::Eager,
                            },
                            Col::RqftT2Gated => Config {
                                method: Method::Rqft,
                                bases: Bases::Auto,
                                kernel: Kernel::Neon,
                                threads: 2,
                                schedule: Schedule::Gated,
                            },
                            _ => unreachable!(),
                        };
                        let t0 = Instant::now();
                        let (out, d, _) = run_at_offset(slot, || check(&inp.n, &cfg));
                        let wall = t0.elapsed().as_nanos() as u64;
                        assert_eq!(
                            out.verdict != Verdict::Composite,
                            inp.prime,
                            "wrong verdict on {} with {}",
                            inp.file,
                            col.name()
                        );
                        (d.cycles, out.cpu_ns, wall)
                    }
                    Col::UnitMpzWide | Col::UnitMpzTwo | Col::UnitNeonWide | Col::UnitNeonShort => {
                        let pu = match col {
                            Col::UnitMpzWide => PowerUnit::GmpWide,
                            Col::UnitMpzTwo => PowerUnit::GmpTwo,
                            Col::UnitNeonWide => PowerUnit::NeonWide,
                            Col::UnitNeonShort => PowerUnit::NeonShort,
                            _ => unreachable!(),
                        };
                        let runner = &mut units[i];
                        let op = runner.prepare(pu, inp.prime);
                        let t0 = Instant::now();
                        let ((), d, _) = run_at_offset(slot, || runner.run(pu, &op));
                        let wall = t0.elapsed().as_nanos() as u64;
                        assert!(runner.correct(pu, &op));
                        (d.cycles, d.cpu_ns, wall)
                    }
                };
                raw.entry((i, c)).or_default().push((slot, cyc, cpu_ns, wall_ns));
            }
        }

        // Compute per-input stats, then average per (class, method)
        let u_idx = cols.iter().position(|c| matches!(c, Col::UnitMpzWide)).unwrap();
        let mut unit_min: Vec<f64> = vec![0.0; inputs.len()];
        for i in 0..inputs.len() {
            let v = &raw[&(i, u_idx)];
            unit_min[i] = v.iter().map(|x| x.1).min().unwrap() as f64;
        }

        let mut by_class: BTreeMap<(&str, usize), Vec<(f64, f64, f64, f64, f64)>> = BTreeMap::new();
        for i in 0..inputs.len() {
            for c in 0..cols.len() {
                let v = &raw[&(i, c)];
                let min_c = v.iter().map(|x| x.1).min().unwrap() as f64;
                let min_cpu = v.iter().map(|x| x.2).min().unwrap() as f64;
                let min_wall = v.iter().map(|x| x.3).min().unwrap() as f64;
                // Median of per-offset minima
                let mut by_slot: BTreeMap<usize, u64> = BTreeMap::new();
                for &(s, cyc, _, _) in v {
                    by_slot.entry(s).and_modify(|m| *m = (*m).min(cyc)).or_insert(cyc);
                }
                let mut slot_mins: Vec<f64> = by_slot.values().map(|&x| x as f64).collect();
                let med_off = median_f64(&mut slot_mins);
                let units_ratio = min_c / unit_min[i];
                let cls = if inputs[i].prime {
                    inputs[i].class.as_str()
                } else {
                    "composite"
                };
                by_class
                    .entry((cls, c))
                    .or_default()
                    .push((min_c, med_off, min_wall, units_ratio, min_cpu));
            }
        }

        for ((class, c), vals) in &by_class {
            let n = vals.len() as f64;
            let mc = vals.iter().map(|x| x.0).sum::<f64>() / n;
            let mm = vals.iter().map(|x| x.1).sum::<f64>() / n;
            let mw = vals.iter().map(|x| x.2).sum::<f64>() / n;
            let mu = vals.iter().map(|x| x.3).sum::<f64>() / n;
            let mcpu = vals.iter().map(|x| x.4).sum::<f64>() / n;
            writeln!(
                sum_out,
                "{label},{bits},{class},{},{},{blocks},{mc:.1},{mm:.1},{mw:.1},{mu:.4},{mcpu:.1}",
                cols[*c].name(),
                vals.len()
            )
            .unwrap();
        }
        sum_out.flush().unwrap();
        eprintln!("[{label}] finished bits={bits}");
    }
    let load1 = load_average();
    eprintln!("[{label}] load_end={load1:?}");
}
