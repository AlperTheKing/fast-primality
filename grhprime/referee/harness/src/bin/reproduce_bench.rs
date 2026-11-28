use grhprime::bench_units::{PowerUnit, PowerUnits};
use grhprime::{Bases, Config, Kernel, Method, Schedule, Verdict, check};
use neon_kernel::Modulus as NkModulus;
use referee_harness::{
    OFFSETS, Rng, load_average, load_corpus, median_f64, run_at_offset, verify_stack_offsets,
};
use std::collections::BTreeMap;
use std::fs::{self, File};
use std::hint::black_box;
use std::io::{BufWriter, Write};
use std::path::Path;

#[derive(Clone, Copy)]
enum JobKind {
    Decision(&'static str, Method, Bases, Kernel),
    Unit(PowerUnit),
    DirectNeonWide,
    DirectNeonShort,
}

impl JobKind {
    fn name(self) -> &'static str {
        match self {
            Self::Decision(s, _, _, _) => s,
            Self::Unit(u) => u.name(),
            Self::DirectNeonWide => "direct-neon-wide",
            Self::DirectNeonShort => "direct-neon-short",
        }
    }
}

const JOBS: [JobKind; 14] = [
    JobKind::Decision("best", Method::Best, Bases::Short, Kernel::Neon),
    JobKind::Decision("ours-short", Method::Ours, Bases::Short, Kernel::Neon),
    JobKind::Decision("ours-wide", Method::Ours, Bases::Wide, Kernel::Neon),
    JobKind::Decision("sqft3", Method::Sqft3, Bases::Auto, Kernel::Neon),
    JobKind::Decision("rqft", Method::Rqft, Bases::Auto, Kernel::Neon),
    JobKind::Decision("mr7-neon", Method::Mr7Neon, Bases::Wide, Kernel::Neon),
    JobKind::Decision("gmp24", Method::Gmp24, Bases::Auto, Kernel::Neon),
    JobKind::Decision("flint", Method::Flint, Bases::Auto, Kernel::Neon),
    JobKind::Unit(PowerUnit::GmpWide),
    JobKind::Unit(PowerUnit::GmpTwo),
    JobKind::Unit(PowerUnit::NeonWide),
    JobKind::Unit(PowerUnit::NeonShort),
    JobKind::DirectNeonWide,
    JobKind::DirectNeonShort,
];

fn main() {
    let args: Vec<String> = std::env::args().collect();
    let sizes: Vec<usize> = if args.len() > 1 {
        args[1]
            .split(',')
            .map(|s| s.parse().unwrap())
            .collect()
    } else {
        vec![1024, 2048, 4096]
    };
    let out_dir = Path::new("../results/reproduce");
    fs::create_dir_all(out_dir).unwrap();

    let sp_deltas = verify_stack_offsets();
    let load_start = load_average();
    println!("load_start={:.3},{:.3},{:.3}", load_start[0], load_start[1], load_start[2]);
    println!("verified_sp_deltas={sp_deltas:?}");

    let corpus = Path::new("../crate/bench/corpus");
    let mut raw = BufWriter::new(File::create(out_dir.join("samples.csv")).unwrap());
    writeln!(
        raw,
        "file,bits,class,symbol5,kind,block,slot,offset_bytes,method,cpu_ns,cycles,instructions"
    )
    .unwrap();

    let mut summary = BufWriter::new(File::create(out_dir.join("summary.csv")).unwrap());
    writeln!(
        summary,
        "file,bits,class,symbol5,kind,method,min_cpu_ns,med_off_cpu_ns,min_cycles,med_off_cycles,med_instructions"
    )
    .unwrap();

    let mut class_table = BufWriter::new(File::create(out_dir.join("class_means.csv")).unwrap());
    writeln!(
        class_table,
        "bits,class,inputs,method,mean_min_ms,mean_med_off_ms,mean_min_mcycles,mean_med_off_mcycles,ratio_min_cycles,ratio_med_off_cycles"
    )
    .unwrap();

    let mut rng = Rng(20261127_001);

    for &bits in &sizes {
        let inputs = load_corpus(corpus, bits);
        let blocks = if bits <= 2048 { 32usize } else { 16usize };
        let mut units: Vec<PowerUnits<'_>> = inputs.iter().map(|i| PowerUnits::new(&i.n)).collect();
        let nk_mods: Vec<NkModulus> = inputs.iter().map(|i| NkModulus::new(i.n.limbs())).collect();
        let exps: Vec<Vec<u64>> = inputs
            .iter()
            .map(|i| {
                let mut e = i.n.limbs().to_vec();
                e[0] -= 1;
                let mut carry = 0u64;
                for l in e.iter_mut().rev() {
                    let c = *l & 1;
                    *l = (*l >> 1) | (carry << 63);
                    carry = c;
                }
                e
            })
            .collect();
        let mut direct_out: Vec<Vec<u64>> =
            inputs.iter().map(|i| vec![0u64; i.n.limbs().len()]).collect();
        // Prepare fixed random wide/short bases per input for direct-neon-*
        let mut direct_wide_bases: Vec<Vec<u64>> = Vec::new();
        let mut direct_short_bases: Vec<u64> = Vec::new();
        for inp in &inputs {
            let k = inp.n.limbs().len();
            let mut wb = vec![0u64; k];
            for w in &mut wb {
                *w = rng.next_u64();
            }
            wb[k - 1] &= inp.n.limbs()[k - 1] >> 1;
            if wb.iter().all(|&x| x == 0) {
                wb[0] = 3;
            }
            direct_wide_bases.push(wb);
            direct_short_bases.push(rng.next_u64() | (1u64 << 63) | 1);
        }

        // Per (input_idx, job_idx, slot) -> Vec<(cpu_ns, cycles, insns)>
        let mut data: Vec<Vec<[Vec<(u64, u64, u64)>; 16]>> = (0..inputs.len())
            .map(|_| {
                (0..JOBS.len())
                    .map(|_| std::array::from_fn(|_| Vec::new()))
                    .collect()
            })
            .collect();

        let mut slots: [usize; 16] = std::array::from_fn(|i| i);
        for block in 1..=blocks {
            let pos_in_16 = (block - 1) % 16;
            if pos_in_16 == 0 {
                rng.shuffle(&mut slots);
            }
            let slot = slots[pos_in_16];
            let offset_bytes = OFFSETS[slot];

            let mut pairs: Vec<(usize, usize)> = Vec::with_capacity(inputs.len() * JOBS.len());
            for i in 0..inputs.len() {
                for j in 0..JOBS.len() {
                    pairs.push((i, j));
                }
            }
            rng.shuffle(&mut pairs);

            for (i, j) in pairs {
                let inp = &inputs[i];
                let job = JOBS[j];
                let d = match job {
                    JobKind::Decision(_, method, bases, kernel) => {
                        let cfg = Config {
                            method,
                            bases,
                            kernel,
                            threads: 1,
                            schedule: Schedule::Gated,
                        };
                        let (res, d, _) = run_at_offset(slot, || check(&inp.n, &cfg));
                        assert_eq!(
                            res.verdict != Verdict::Composite,
                            inp.prime,
                            "WRONG VERDICT on {} with {}: {:?}",
                            inp.file,
                            job.name(),
                            res.verdict
                        );
                        d
                    }
                    JobKind::Unit(u) => {
                        let op = units[i].prepare(u, inp.prime);
                        let (_, d, _) = run_at_offset(slot, || units[i].run(u, &op));
                        assert!(
                            units[i].correct(u, &op),
                            "incorrect unit {} on {}",
                            u.name(),
                            inp.file
                        );
                        d
                    }
                    JobKind::DirectNeonWide => {
                        let nk = &nk_mods[i];
                        let wb = &direct_wide_bases[i];
                        let e = &exps[i];
                        let out = &mut direct_out[i];
                        let (_, d, _) = run_at_offset(slot, || {
                            nk.pow_wide(wb, e, out);
                            black_box(out[0]);
                        });
                        d
                    }
                    JobKind::DirectNeonShort => {
                        let nk = &nk_mods[i];
                        let sb = direct_short_bases[i];
                        let e = &exps[i];
                        let out = &mut direct_out[i];
                        let (_, d, _) = run_at_offset(slot, || {
                            nk.pow_limb(sb, e, out);
                            black_box(out[0]);
                        });
                        d
                    }
                };
                data[i][j][slot].push((d.cpu_ns, d.cycles, d.instructions));
                let kind_str = if inp.prime { "prime" } else { "composite" };
                writeln!(
                    raw,
                    "{},{},{},{},{},{},{},{},{},{},{},{}",
                    inp.file,
                    bits,
                    inp.class,
                    inp.symbol5,
                    kind_str,
                    block,
                    slot,
                    offset_bytes,
                    job.name(),
                    d.cpu_ns,
                    d.cycles,
                    d.instructions
                )
                .unwrap();
            }
        }
        raw.flush().unwrap();

        // Summarize per input & method
        // Key: (class_or_composite, method_name) -> Vec<(min_cpu, med_off_cpu, min_cyc, med_off_cyc)>
        let mut by_class: BTreeMap<(String, &'static str), Vec<(f64, f64, f64, f64)>> =
            BTreeMap::new();
        for (i, inp) in inputs.iter().enumerate() {
            let cls = if inp.prime {
                inp.class.clone()
            } else {
                "composite".to_string()
            };
            let kind_str = if inp.prime { "prime" } else { "composite" };
            for (j, job) in JOBS.iter().enumerate() {
                let mut off_min_cpu = Vec::with_capacity(16);
                let mut off_min_cyc = Vec::with_capacity(16);
                let mut all_insns = Vec::new();
                for slot in 0..16 {
                    let v = &data[i][j][slot];
                    assert!(!v.is_empty());
                    off_min_cpu.push(v.iter().map(|x| x.0).min().unwrap() as f64);
                    off_min_cyc.push(v.iter().map(|x| x.1).min().unwrap() as f64);
                    for x in v {
                        all_insns.push(x.2 as f64);
                    }
                }
                let min_cpu = off_min_cpu.iter().copied().fold(f64::INFINITY, f64::min);
                let min_cyc = off_min_cyc.iter().copied().fold(f64::INFINITY, f64::min);
                let med_off_cpu = median_f64(&mut off_min_cpu);
                let med_off_cyc = median_f64(&mut off_min_cyc);
                let med_ins = median_f64(&mut all_insns);
                writeln!(
                    summary,
                    "{},{},{},{},{},{},{:.0},{:.1},{:.0},{:.1},{:.1}",
                    inp.file,
                    bits,
                    inp.class,
                    inp.symbol5,
                    kind_str,
                    job.name(),
                    min_cpu,
                    med_off_cpu,
                    min_cyc,
                    med_off_cyc,
                    med_ins
                )
                .unwrap();
                by_class
                    .entry((cls.clone(), job.name()))
                    .or_default()
                    .push((min_cpu, med_off_cpu, min_cyc, med_off_cyc));
            }
        }
        summary.flush().unwrap();

        println!("\n=== REPRODUCED {bits} BITS ({blocks} blocks, 16 stack offsets) ===");
        for cls in ["phi8", "phi4", "s7", "composite"] {
            let unit_rows = &by_class[&(cls.to_string(), "unit-mpz-wide")];
            let unit_min_cyc: f64 =
                unit_rows.iter().map(|x| x.2).sum::<f64>() / unit_rows.len() as f64;
            let unit_med_cyc: f64 =
                unit_rows.iter().map(|x| x.3).sum::<f64>() / unit_rows.len() as f64;
            println!("  class={cls} (n={}):", unit_rows.len());
            for job in JOBS {
                let rows = &by_class[&(cls.to_string(), job.name())];
                let n_in = rows.len() as f64;
                let mean_min_ms = rows.iter().map(|x| x.0).sum::<f64>() / n_in / 1e6;
                let mean_med_ms = rows.iter().map(|x| x.1).sum::<f64>() / n_in / 1e6;
                let mean_min_mc = rows.iter().map(|x| x.2).sum::<f64>() / n_in / 1e6;
                let mean_med_mc = rows.iter().map(|x| x.3).sum::<f64>() / n_in / 1e6;
                let rat_min = (mean_min_mc * 1e6) / unit_min_cyc;
                let rat_med = (mean_med_mc * 1e6) / unit_med_cyc;
                println!(
                    "    {:18} min={:7.4} ms ({:8.4} Mcyc, {:6.4}x) | med_off={:7.4} ms ({:8.4} Mcyc, {:6.4}x)",
                    job.name(),
                    mean_min_ms,
                    mean_min_mc,
                    rat_min,
                    mean_med_ms,
                    mean_med_mc,
                    rat_med
                );
                writeln!(
                    class_table,
                    "{bits},{cls},{},{},{mean_min_ms:.6},{mean_med_ms:.6},{mean_min_mc:.6},{mean_med_mc:.6},{rat_min:.6},{rat_med:.6}",
                    rows.len(),
                    job.name()
                )
                .unwrap();
            }
        }
        class_table.flush().unwrap();
        let l = load_average();
        eprintln!("Completed {bits} bits (load {:.2} {:.2} {:.2})", l[0], l[1], l[2]);
    }

    let load_end = load_average();
    println!("\nload_end={:.3},{:.3},{:.3}", load_end[0], load_end[1], load_end[2]);
}
