use grhprime::bench_units::{PowerUnit, PowerUnits};
use grhprime::{Bases, Config, Kernel, Method, Schedule, check};
use neon_kernel::Modulus as NkModulus;
use referee_harness::{
    Counters, Rng, load_average, load_corpus, read_counters, ref_flint_convert_bench,
    ref_rqft_pairscreen_bench, ref_rqft_prescreen_bench, ref_screen997_bench, run_at_offset,
    verify_stack_offsets,
};
use std::hint::black_box;
use std::path::Path;

fn main() {
    let corpus = Path::new("../crate/bench/corpus");
    let load0 = load_average();
    let deltas = verify_stack_offsets();
    println!("load_start={:.3},{:.3},{:.3}", load0[0], load0[1], load0[2]);
    println!("verified_stack_deltas={deltas:?}");

    // 0. Measure counter overhead itself
    let mut min_ovh = u64::MAX;
    for _ in 0..1000 {
        let b = read_counters();
        let a = read_counters();
        min_ovh = min_ovh.min(a.cycles.saturating_sub(b.cycles));
    }
    println!("\n=== 0. Counter read overhead ===");
    println!("min_counter_pair_cycles={min_ovh}");

    // 1. Diagnose 1536-bit unit-neon-wide +61.9% anomaly (heap address aliasing hypothesis)
    println!("\n=== 1. 1536-bit unit-neon-wide heap-layout test (1536-s7-minus-0) ===");
    {
        let inputs = load_corpus(corpus, 1536);
        let target = inputs
            .iter()
            .find(|x| x.file.contains("1536-s7-minus-0"))
            .unwrap();
        let n = &target.n;
        let e = {
            let mut limbs = n.limbs().to_vec();
            limbs[0] -= 1;
            let mut carry = 0u64;
            for l in limbs.iter_mut().rev() {
                let c = *l & 1;
                *l = (*l >> 1) | (carry << 63);
                carry = c;
            }
            limbs
        };
        let mut rng = Rng(0x1536_beef);
        let mut base = vec![0u64; n.limbs().len()];
        for w in &mut base {
            *w = rng.next_u64();
        }
        *base.last_mut().unwrap() &= n.limbs().last().unwrap() >> 1;

        // Allocate 32 distinct Modulus instances with varying padding between them so n.as_ptr() sweeps mod 4096!
        let mut pads: Vec<Vec<u8>> = Vec::new();
        let mut mods: Vec<NkModulus> = Vec::new();
        for i in 0..32 {
            pads.push(vec![0u8; 64 + i * 192]);
            mods.push(NkModulus::new(n.limbs()));
        }
        let mut out = vec![0u64; n.limbs().len()];
        let mut slow_count = 0usize;
        let mut fast_min = u64::MAX;
        let mut slow_max = 0u64;
        for (idx, m) in mods.iter().enumerate() {
            let ptr = m.modulus_limbs().as_ptr() as usize;
            let mut min_c = u64::MAX;
            let mut med_i = 0u64;
            for rep in 0..8 {
                let (_, d, _) = run_at_offset(rep % 16, || {
                    m.pow_wide(&base, &e, &mut out);
                    black_box(out[0]);
                });
                if d.cycles < min_c {
                    min_c = d.cycles;
                    med_i = d.instructions;
                }
            }
            if min_c > 2_500_000 {
                slow_count += 1;
            }
            fast_min = fast_min.min(min_c);
            slow_max = slow_max.max(min_c);
            println!(
                "  inst={idx:2} n_ptr_mod4096={:4} min_cycles={:9} insns={:10} ipc={:.2}",
                ptr % 4096,
                min_c,
                med_i,
                med_i as f64 / min_c as f64
            );
        }
        println!(
            "  SUMMARY 1536b sweep: fast_min={fast_min} slow_max={slow_max} ratio={:.3}x slow_count={slow_count}/32",
            slow_max as f64 / fast_min as f64
        );
        drop(pads);
    }

    // 2. Compare direct neon_kernel vs grhprime::Modulus vs PowerUnits across 512, 768, 1024, 1536, 2048, 4096 bits
    println!("\n=== 2. Kernel integration parity: neon_kernel direct vs grhprime::Modulus vs PowerUnits ===");
    println!("bits,input,direct_wide_cyc,grh_wide_cyc,pu_wide_cyc,direct_short_cyc,grh_short_cyc,pu_short_cyc,pu_mpz_wide_cyc,pu_mpz_b2_cyc");
    for bits in [512usize, 768, 1024, 1536, 2048, 4096] {
        let inputs = load_corpus(corpus, bits);
        let primes: Vec<_> = inputs.iter().filter(|x| x.prime).take(6).collect();
        let mut sum_dw = 0.0;
        let mut sum_gw = 0.0;
        let mut sum_pw = 0.0;
        let mut sum_ds = 0.0;
        let mut sum_gs = 0.0;
        let mut sum_ps = 0.0;
        let mut sum_mw = 0.0;
        let mut sum_m2 = 0.0;
        for inp in &primes {
            let n = &inp.n;
            let k = n.limbs().len();
            let mut e = n.limbs().to_vec();
            e[0] -= 1;
            let mut carry = 0u64;
            for l in e.iter_mut().rev() {
                let c = *l & 1;
                *l = (*l >> 1) | (carry << 63);
                carry = c;
            }
            let nk = NkModulus::new(n.limbs());
            let gm = grhprime::Modulus::with_kernel(n.limbs(), Kernel::Neon);
            let mut pu = PowerUnits::new(n);
            let op_mw = pu.prepare(PowerUnit::GmpWide, true);
            let op_m2 = pu.prepare(PowerUnit::GmpTwo, true);
            let op_nw = pu.prepare(PowerUnit::NeonWide, true);
            let op_ns = pu.prepare(PowerUnit::NeonShort, true);
            let mut rng = Rng(0x2026 ^ bits as u64);
            let mut wide_base = vec![0u64; k];
            for w in &mut wide_base {
                *w = rng.next_u64();
            }
            wide_base[k - 1] &= n.limbs()[k - 1] >> 1;
            let short_base = rng.next_u64() | (1u64 << 63) | 1;
            let mut out = vec![0u64; k];

            let reps = if bits <= 1024 { 16 } else if bits <= 2048 { 16 } else { 8 };
            let mut mins = [u64::MAX; 8];
            for r in 0..reps {
                let slot = r % 16;
                let (_, d, _) = run_at_offset(slot, || { nk.pow_wide(&wide_base, &e, &mut out); black_box(out[0]); });
                mins[0] = mins[0].min(d.cycles);
                let (_, d, _) = run_at_offset(slot, || { gm.pow_wide(&wide_base, &e, &mut out); black_box(out[0]); });
                mins[1] = mins[1].min(d.cycles);
                let (_, d, _) = run_at_offset(slot, || { pu.run(PowerUnit::NeonWide, &op_nw); });
                mins[2] = mins[2].min(d.cycles);
                let (_, d, _) = run_at_offset(slot, || { nk.pow_limb(short_base, &e, &mut out); black_box(out[0]); });
                mins[3] = mins[3].min(d.cycles);
                let (_, d, _) = run_at_offset(slot, || { gm.pow_limb(short_base, &e, &mut out); black_box(out[0]); });
                mins[4] = mins[4].min(d.cycles);
                let (_, d, _) = run_at_offset(slot, || { pu.run(PowerUnit::NeonShort, &op_ns); });
                mins[5] = mins[5].min(d.cycles);
                let (_, d, _) = run_at_offset(slot, || { pu.run(PowerUnit::GmpWide, &op_mw); });
                mins[6] = mins[6].min(d.cycles);
                let (_, d, _) = run_at_offset(slot, || { pu.run(PowerUnit::GmpTwo, &op_m2); });
                mins[7] = mins[7].min(d.cycles);
            }
            println!(
                "{bits},{},{},{},{},{},{},{},{},{}",
                inp.file, mins[0], mins[1], mins[2], mins[3], mins[4], mins[5], mins[6], mins[7]
            );
            sum_dw += mins[0] as f64;
            sum_gw += mins[1] as f64;
            sum_pw += mins[2] as f64;
            sum_ds += mins[3] as f64;
            sum_gs += mins[4] as f64;
            sum_ps += mins[5] as f64;
            sum_mw += mins[6] as f64;
            sum_m2 += mins[7] as f64;
        }
        let m = primes.len() as f64;
        println!(
            "MEAN,{bits},dw={:.0},gw={:.0},pw={:.0},ds={:.0},gs={:.0},ps={:.0},mw={:.0},m2={:.0} | mpz/dw={:.4} mpz/pw={:.4} dw/ds={:.4} pw/ps={:.4}",
            sum_dw / m, sum_gw / m, sum_pw / m, sum_ds / m, sum_gs / m, sum_ps / m, sum_mw / m, sum_m2 / m,
            sum_mw / sum_dw, sum_mw / sum_pw, sum_dw / sum_ds, sum_pw / sum_ps
        );
    }

    // 3. Per-call overhead audit: Modulus::new, screen997, Flint conversion/BPSW, RQFT prescreen & pair_screen
    println!("\n=== 3. Per-call overhead components (min cycles across 16 reps) ===");
    for bits in [512usize, 768, 1024, 2048, 4096] {
        let inputs = load_corpus(corpus, bits);
        let p = inputs.iter().find(|x| x.prime && x.class == "phi8").unwrap();
        let n = &p.n;
        let limbs = n.limbs();

        // Modulus::new
        let mut min_mod_new = u64::MAX;
        for r in 0..16 {
            let (m, d, _) = run_at_offset(r, || NkModulus::new(limbs));
            black_box(m.limbs());
            min_mod_new = min_mod_new.min(d.cycles);
        }

        // screen 997 without/with poly (8N+1, 16N+9)
        let mut min_scr_nopoly = u64::MAX;
        let mut min_scr_poly = u64::MAX;
        for _ in 0..16 {
            let mut b = Counters::default();
            let mut a = Counters::default();
            let mut res = 0i32;
            unsafe { ref_screen997_bench(limbs.as_ptr(), limbs.len(), 0, &mut res, &mut b, &mut a) };
            assert_eq!(res, 0);
            min_scr_nopoly = min_scr_nopoly.min(a.sub(b).cycles);
            unsafe { ref_screen997_bench(limbs.as_ptr(), limbs.len(), 1, &mut res, &mut b, &mut a) };
            assert_eq!(res, 0);
            min_scr_poly = min_scr_poly.min(a.sub(b).cycles);
        }

        // Flint modes: 0=preconv is_probabprime, 1=grh_flint_probable, 2=conv only, 3=BPSW, 4=gmp24
        let mut flint_mins = [u64::MAX; 5];
        for mode in 0..5 {
            for _ in 0..16 {
                let mut b = Counters::default();
                let mut a = Counters::default();
                let mut v = 0i32;
                unsafe { ref_flint_convert_bench(limbs.as_ptr(), limbs.len(), mode as i32, &mut v, &mut b, &mut a) };
                assert!(v != 0);
                flint_mins[mode] = flint_mins[mode].min(a.sub(b).cycles);
            }
        }

        // RQFT prescreen: 0=gcd(N, P_50k), 1=chunked fdiv_ui
        let mut rqft_pre = [u64::MAX; 2];
        for mode in 0..2 {
            for _ in 0..16 {
                let mut b = Counters::default();
                let mut a = Counters::default();
                let mut res = 0i32;
                unsafe { ref_rqft_prescreen_bench(limbs.as_ptr(), limbs.len(), mode as i32, &mut res, &mut b, &mut a) };
                assert_eq!(res, 0);
                rqft_pre[mode] = rqft_pre[mode].min(a.sub(b).cycles);
            }
        }

        // RQFT pair_screen (1 pair): 0=current (always gcd(b,n)), 1=skip gcd(b,n) when disqualified, 2=two-symbol (-c*b^2/n)
        let mut rng = Rng(0x9999 ^ bits as u64);
        let mut bl = vec![0u64; limbs.len()];
        let mut cl = vec![0u64; limbs.len()];
        for w in &mut bl { *w = rng.next_u64(); }
        for w in &mut cl { *w = rng.next_u64(); }
        bl[limbs.len() - 1] &= limbs[limbs.len() - 1] >> 1;
        cl[limbs.len() - 1] &= limbs[limbs.len() - 1] >> 1;
        let mut rqft_pair = [u64::MAX; 3];
        for mode in 0..3 {
            for _ in 0..32 {
                let mut b = Counters::default();
                let mut a = Counters::default();
                let mut res = 0i32;
                unsafe {
                    ref_rqft_pairscreen_bench(
                        limbs.as_ptr(), limbs.len(),
                        bl.as_ptr(), bl.len(),
                        cl.as_ptr(), cl.len(),
                        mode as i32, &mut res, &mut b, &mut a,
                    );
                }
                rqft_pair[mode] = rqft_pair[mode].min(a.sub(b).cycles);
            }
        }

        // grhprime full calls for context
        let mut grh_flint = u64::MAX;
        let mut grh_gmp24 = u64::MAX;
        let mut grh_rqft = u64::MAX;
        let mut grh_sqft3 = u64::MAX;
        for r in 0..8 {
            let (_, d, _) = run_at_offset(r, || check(n, &Config { method: Method::Flint, ..Default::default() }));
            grh_flint = grh_flint.min(d.cycles);
            let (_, d, _) = run_at_offset(r, || check(n, &Config { method: Method::Gmp24, ..Default::default() }));
            grh_gmp24 = grh_gmp24.min(d.cycles);
            let (_, d, _) = run_at_offset(r, || check(n, &Config { method: Method::Rqft, ..Default::default() }));
            grh_rqft = grh_rqft.min(d.cycles);
            let (_, d, _) = run_at_offset(r, || check(n, &Config { method: Method::Sqft3, ..Default::default() }));
            grh_sqft3 = grh_sqft3.min(d.cycles);
        }

        println!("bits={bits}:");
        println!("  Modulus::new          = {:8} cyc", min_mod_new);
        println!("  screen997(no poly)    = {:8} cyc | screen997(+8N+1,+16N+9) = {:8} cyc (extra poly = {:6} cyc)", min_scr_nopoly, min_scr_poly, min_scr_poly.saturating_sub(min_scr_nopoly));
        println!("  flint preconv         = {:8} cyc | flint+conv = {:8} cyc | conv_only = {:6} cyc | BPSW = {:8} cyc | grh_flint = {:8} cyc", flint_mins[0], flint_mins[1], flint_mins[2], flint_mins[3], grh_flint);
        println!("  gmp24 raw             = {:8} cyc | grh_gmp24  = {:8} cyc", flint_mins[4], grh_gmp24);
        println!("  rqft prescreen gcd50k = {:8} cyc | chunked_ui = {:8} cyc | total rqft = {:9} cyc | total sqft3 = {:9} cyc", rqft_pre[0], rqft_pre[1], grh_rqft, grh_sqft3);
        println!("  rqft pair (1 draw):   always_gcd = {:6} cyc | skip_gcd = {:6} cyc | two_sym = {:6} cyc (4x savings ~ {:6} cyc)", rqft_pair[0], rqft_pair[1], rqft_pair[2], 4 * rqft_pair[0].saturating_sub(rqft_pair[2]));
    }

    // 4. Decision-level vs unit-level overhead for ours-short, ours-wide, mr7-neon
    println!("\n=== 4. Decision-level overhead vs N * unit ===");
    for bits in [512usize, 1024, 2048, 4096] {
        let inputs = load_corpus(corpus, bits);
        for class in ["phi8", "phi4", "s7"] {
            let p = inputs.iter().find(|x| x.prime && x.class == class).unwrap();
            let n = &p.n;
            let rounds = match class { "phi8" => 3, "phi4" => 4, _ => 7 };
            let mut pu = PowerUnits::new(n);
            let op_ns = pu.prepare(PowerUnit::NeonShort, true);
            let op_nw = pu.prepare(PowerUnit::NeonWide, true);
            let mut m_os = u64::MAX;
            let mut m_ow = u64::MAX;
            let mut m_m7 = u64::MAX;
            let mut m_us = u64::MAX;
            let mut m_uw = u64::MAX;
            let reps = if bits <= 2048 { 16 } else { 8 };
            for r in 0..reps {
                let slot = r % 16;
                let (_, d, _) = run_at_offset(slot, || check(n, &Config { method: Method::Ours, bases: Bases::Short, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }));
                m_os = m_os.min(d.cycles);
                let (_, d, _) = run_at_offset(slot, || check(n, &Config { method: Method::Ours, bases: Bases::Wide, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }));
                m_ow = m_ow.min(d.cycles);
                let (_, d, _) = run_at_offset(slot, || check(n, &Config { method: Method::Mr7Neon, bases: Bases::Wide, kernel: Kernel::Neon, threads: 1, schedule: Schedule::Gated }));
                m_m7 = m_m7.min(d.cycles);
                let (_, d, _) = run_at_offset(slot, || pu.run(PowerUnit::NeonShort, &op_ns));
                m_us = m_us.min(d.cycles);
                let (_, d, _) = run_at_offset(slot, || pu.run(PowerUnit::NeonWide, &op_nw));
                m_uw = m_uw.min(d.cycles);
            }
            println!(
                "bits={bits:4} {class:4}: ours-short={:9} ({}x unit={:9}, ovh={:+.2}%) | ours-wide={:9} ({}x unit={:9}, ovh={:+.2}%) | mr7-neon={:9} (7x unit={:9}, ovh={:+.2}%)",
                m_os, rounds, rounds as u64 * m_us, 100.0 * (m_os as f64 / (rounds as f64 * m_us as f64) - 1.0),
                m_ow, rounds, rounds as u64 * m_uw, 100.0 * (m_ow as f64 / (rounds as f64 * m_uw as f64) - 1.0),
                m_m7, 7 * m_uw, 100.0 * (m_m7 as f64 / (7.0 * m_uw as f64) - 1.0),
            );
        }
    }

    let load1 = load_average();
    println!("\nload_end={:.3},{:.3},{:.3}", load1[0], load1[1], load1[2]);
}
