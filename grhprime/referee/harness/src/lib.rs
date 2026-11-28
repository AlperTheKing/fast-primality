use grhprime::Integer;
use std::fs;
use std::hint::black_box;
use std::path::Path;

#[repr(C)]
#[derive(Clone, Copy, Default, Debug)]
pub struct Counters {
    pub cpu_ns: u64,
    pub cycles: u64,
    pub instructions: u64,
}

#[derive(Clone, Copy, Default, Debug)]
pub struct Delta {
    pub cpu_ns: u64,
    pub cycles: u64,
    pub instructions: u64,
}

impl Counters {
    pub fn sub(self, before: Self) -> Delta {
        Delta {
            cpu_ns: self.cpu_ns.saturating_sub(before.cpu_ns),
            cycles: self.cycles.saturating_sub(before.cycles),
            instructions: self.instructions.saturating_sub(before.instructions),
        }
    }
}

unsafe extern "C" {
    pub fn ref_read_counters(out: *mut Counters) -> i32;
    pub fn ref_getloadavg(out: *mut f64) -> i32;
    pub fn ref_run_at_offset(
        offset: usize,
        func: extern "C" fn(*mut std::ffi::c_void),
        ctx: *mut std::ffi::c_void,
        sp_out: *mut usize,
        before: *mut Counters,
        after: *mut Counters,
    );
    pub fn ref_mpz_probab_prime_limbs(limbs: *const u64, count: usize, reps: i32) -> i32;
    pub fn ref_flint_convert_bench(
        limbs: *const u64,
        count: usize,
        mode: i32,
        verdict_out: *mut i32,
        before: *mut Counters,
        after: *mut Counters,
    );
    pub fn ref_rqft_prescreen_bench(
        limbs: *const u64,
        count: usize,
        mode: i32,
        res_out: *mut i32,
        before: *mut Counters,
        after: *mut Counters,
    );
    pub fn ref_screen997_bench(
        limbs: *const u64,
        count: usize,
        do_poly: i32,
        res_out: *mut i32,
        before: *mut Counters,
        after: *mut Counters,
    );
    pub fn ref_rqft_pairscreen_bench(
        n_limbs: *const u64,
        n_len: usize,
        b_limbs: *const u64,
        b_len: usize,
        c_limbs: *const u64,
        c_len: usize,
        mode: i32,
        res_out: *mut i32,
        before: *mut Counters,
        after: *mut Counters,
    );
}

pub fn read_counters() -> Counters {
    let mut c = Counters::default();
    let rc = unsafe { ref_read_counters(&mut c) };
    assert_eq!(rc, 0, "ref_read_counters failed");
    c
}

pub fn load_average() -> [f64; 3] {
    let mut out = [0.0f64; 3];
    let n = unsafe { ref_getloadavg(out.as_mut_ptr()) };
    assert_eq!(n, 3, "getloadavg failed");
    out
}

pub const OFFSETS: [usize; 16] = [
    0, 1088, 2176, 3264, 4352, 5440, 6528, 7616, 8704, 9792, 10880, 11968, 13056, 14144, 15232,
    16320,
];

#[inline(never)]
pub fn run_at_offset<F: FnOnce() -> T, T>(slot: usize, f: F) -> (T, Delta, usize) {
    struct Ctx<F, T> {
        f: Option<F>,
        out: Option<T>,
    }
    extern "C" fn trampoline<F: FnOnce() -> T, T>(ptr: *mut std::ffi::c_void) {
        let ctx = unsafe { &mut *(ptr as *mut Ctx<F, T>) };
        let f = ctx.f.take().unwrap();
        ctx.out = Some(f());
    }
    let mut ctx = Ctx {
        f: Some(f),
        out: None,
    };
    let mut sp = 0usize;
    let mut before = Counters::default();
    let mut after = Counters::default();
    let offset = OFFSETS[slot % OFFSETS.len()];
    unsafe {
        ref_run_at_offset(
            offset,
            trampoline::<F, T>,
            (&mut ctx as *mut Ctx<F, T>).cast(),
            &mut sp,
            &mut before,
            &mut after,
        );
    }
    (ctx.out.unwrap(), after.sub(before), sp)
}

pub fn verify_stack_offsets() -> Vec<usize> {
    let mut sps = Vec::with_capacity(16);
    for slot in 0..16 {
        let (_, _, sp) = run_at_offset(slot, || black_box(1u64));
        sps.push(sp);
    }
    let base = sps[0];
    let mut deltas = Vec::with_capacity(16);
    for (slot, &sp) in sps.iter().enumerate() {
        let diff = base.abs_diff(sp);
        assert_eq!(diff % 64, 0, "slot {slot} sp diff {diff} not multiple of 64");
        deltas.push(diff);
    }
    let mut uniq_mod4096: Vec<usize> = deltas.iter().map(|d| d % 4096).collect();
    uniq_mod4096.sort_unstable();
    uniq_mod4096.dedup();
    assert_eq!(uniq_mod4096.len(), 16, "stack offsets do not cover 16 distinct mod-4096 classes: {deltas:?}");
    deltas
}

pub struct Rng(pub u64);

impl Rng {
    pub fn next_u64(&mut self) -> u64 {
        self.0 = self.0.wrapping_add(0x9e3779b97f4a7c15);
        let mut x = self.0;
        x = (x ^ (x >> 30)).wrapping_mul(0xbf58476d1ce4e5b9);
        x = (x ^ (x >> 27)).wrapping_mul(0x94d049bb133111eb);
        x ^ (x >> 31)
    }

    pub fn shuffle<T>(&mut self, slice: &mut [T]) {
        for i in (1..slice.len()).rev() {
            let j = (self.next_u64() % (i as u64 + 1)) as usize;
            slice.swap(i, j);
        }
    }
}

pub struct CorpusInput {
    pub file: String,
    pub bits: usize,
    pub class: String,
    pub symbol5: i32,
    pub prime: bool,
    pub n: Integer,
}

pub fn load_corpus(corpus_dir: &Path, target_bits: usize) -> Vec<CorpusInput> {
    let manifest = fs::read_to_string(corpus_dir.join("manifest.csv")).expect("read manifest.csv");
    let mut out = Vec::new();
    for (idx, line) in manifest.lines().enumerate() {
        if idx == 0 {
            continue;
        }
        let cols: Vec<&str> = line.split(',').collect();
        let file = cols[0];
        let bits: usize = cols[1].parse().unwrap();
        if bits != target_bits {
            continue;
        }
        let class = cols[2];
        let symbol5: i32 = cols[3].parse().unwrap();
        let kind = cols[4];
        let text = fs::read_to_string(corpus_dir.join(file)).expect("read corpus input");
        let n = Integer::parse(&text).expect("parse corpus input");
        assert_eq!(n.bits(), bits);
        out.push(CorpusInput {
            file: file.to_string(),
            bits,
            class: class.to_string(),
            symbol5,
            prime: kind == "prime",
            n,
        });
    }
    out
}

pub fn median_f64(vals: &mut [f64]) -> f64 {
    vals.sort_by(|a, b| a.total_cmp(b));
    let n = vals.len();
    if n % 2 == 1 {
        vals[n / 2]
    } else {
        0.5 * (vals[n / 2 - 1] + vals[n / 2])
    }
}
