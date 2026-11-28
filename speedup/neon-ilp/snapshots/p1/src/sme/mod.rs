//! Apple Silicon arm64 SME2 runtime detection, precomputed modulus tables,
//! aligned scratch management, and safe Rust wrappers around `kernels.S`.

use crate::gmp::*;
use crate::small::exp_bit_len;
use crate::wide::choose_window_size;
use crate::Modulus;
use std::alloc::{alloc_zeroed, dealloc, Layout};
use std::ptr::NonNull;
use std::sync::OnceLock;

/// 256-byte-aligned, zero-initialized heap buffer (`Send + Sync`).
pub(crate) struct AlignedBytes {
    ptr: NonNull<u8>,
    layout: Layout,
}

unsafe impl Send for AlignedBytes {}
unsafe impl Sync for AlignedBytes {}

impl AlignedBytes {
    pub(crate) fn new(size: usize) -> Self {
        let size = ((size.max(256) + 255) / 256) * 256;
        let layout = Layout::from_size_align(size, 256).expect("valid layout");
        let raw = unsafe { alloc_zeroed(layout) };
        let ptr = NonNull::new(raw).expect("allocation failed");
        Self { ptr, layout }
    }

    #[inline(always)]
    pub(crate) fn as_ptr(&self) -> *const u8 {
        self.ptr.as_ptr()
    }

    #[inline(always)]
    pub(crate) fn as_mut_ptr(&mut self) -> *mut u8 {
        self.ptr.as_ptr()
    }

    #[allow(dead_code)]
    #[inline(always)]
    pub(crate) fn zero_all(&mut self) {
        unsafe {
            std::ptr::write_bytes(self.ptr.as_ptr(), 0, self.layout.size());
        }
    }
}

impl Drop for AlignedBytes {
    fn drop(&mut self) {
        unsafe {
            dealloc(self.ptr.as_ptr(), self.layout);
        }
    }
}

/// Round `bytes` up to an odd multiple of 128 bytes (cache line) so adjacent regions
/// inside one contiguous allocation never alias modulo 4 KiB / 16 KiB.
#[inline(always)]
fn odd_line_bytes(bytes: usize) -> usize {
    let lines = ((bytes + 127) / 128) | 1;
    lines * 128
}

#[cfg(has_sme2_asm)]
#[repr(C)]
pub(crate) struct SmeCtx {
    pub k: usize,
    pub kp: usize,
    pub n_streams: usize,
    pub n_lz: u64,
    pub n_d1: u64,
    pub n_v1: u64,
    pub n_limbs: *const u64,
    pub minv_toep4: *const u16,
    pub m_toep4: *const u16,
    pub minv_toep8: *const u16,
    pub m_toep8: *const u16,
    pub x_soa: *mut u64,
    pub t_soa: *mut u64,
    pub q_soa: *mut u64,
    pub tmp_soa: *mut u64,
    pub aos_a: *mut u64,
    pub aos_b: *mut u64,
    pub aos_stride: usize,
    pub b_toep: *mut u16,
    pub l_aos: *mut u64,
    pub c_aos: *mut u64,
    pub lc_stride: usize,
    pub spill_buf: *mut u64,
    pub sched_ptr: *const u64,
    pub sched_len: usize,
    pub mult_table: *const u64,
    pub y_soa: *mut u64,
    pub z_soa: *mut u64,
    pub aux_ptr: *const u64,
    pub aux_len: usize,
}

#[cfg(has_sme2_asm)]
unsafe extern "C" {
    fn sme_get_svl_bytes() -> usize;
    fn sme_build_toep4(dst: *mut u16, m_padded: *const u64, kp: usize);
    fn sme_build_toep8(dst: *mut u16, m_padded: *const u64, kp: usize);
    fn sme_pow_limb_soa8(ctx: *const SmeCtx);
    fn sme_pow_wide_soa8(ctx: *const SmeCtx);
    fn sme_mont_sqr_soa8(ctx: *const SmeCtx);
    fn sme_mont_mul_soa8(ctx: *const SmeCtx);
    fn sme_pow_limb_b(ctx: *const SmeCtx);
    fn sme_pow_wide_b(ctx: *const SmeCtx);
}

#[cfg(all(target_os = "macos", target_arch = "aarch64", has_sme2_asm))]
unsafe extern "C" {
    fn sysctlbyname(
        name: *const std::ffi::c_char,
        oldp: *mut std::ffi::c_void,
        oldlenp: *mut usize,
        newp: *const std::ffi::c_void,
        newlen: usize,
    ) -> std::ffi::c_int;
}

static SME2_AVAIL: OnceLock<bool> = OnceLock::new();

/// Runtime detection of arm64 SME2 with 64-byte (512-bit) streaming vector length.
/// Never executes SME instructions unless `hw.optional.arm.FEAT_SME2 == 1`.
#[inline]
pub fn sme2_available() -> bool {
    *SME2_AVAIL.get_or_init(|| {
        #[cfg(all(target_os = "macos", target_arch = "aarch64", has_sme2_asm))]
        unsafe {
            let mut val: i32 = 0;
            let mut sz = std::mem::size_of::<i32>();
            let name = b"hw.optional.arm.FEAT_SME2\0";
            let rc = sysctlbyname(
                name.as_ptr() as *const std::ffi::c_char,
                (&mut val as *mut i32) as *mut std::ffi::c_void,
                &mut sz,
                std::ptr::null(),
                0,
            );
            if rc == 0 && val == 1 {
                let svl = sme_get_svl_bytes();
                return svl == 64;
            }
            false
        }
        #[cfg(not(all(target_os = "macos", target_arch = "aarch64", has_sme2_asm)))]
        {
            false
        }
    })
}

/// Precomputed SME2 Toeplitz & Montgomery-radix tables cached lazily per `Modulus`.
pub(crate) struct SmeModData {
    #[allow(dead_code)]
    pub k: usize,
    pub kp4: usize,
    pub kp8: usize,
    buf: AlignedBytes,
    off_n_limbs: usize,
    off_m_toep4_p0: usize,
    off_minv_toep4_p0: usize,
    off_m_toep8: usize,
    off_minv_toep8: usize,
    pub r_mod_n_kp4: Vec<u64>,
    pub r2_mod_n_kp4: Vec<u64>,
    pub r_mod_n_kp8: Vec<u64>,
    pub r2_mod_n_kp8: Vec<u64>,
}

fn neg_binvert_mod_bk(n: &[u64], kp: usize) -> Vec<u64> {
    let mut n_pad = vec![0u64; kp];
    n_pad[..n.len()].copy_from_slice(n);
    let mut ip = vec![0u64; kp];
    unsafe {
        let itch = __gmpn_binvert_itch(kp as mp_size_t) as usize;
        let mut scr = vec![0u64; itch + 2 * kp + 16];
        __gmpn_binvert(ip.as_mut_ptr(), n_pad.as_ptr(), kp as mp_size_t, scr.as_mut_ptr());
    }
    let mut minv = vec![0u64; kp];
    let mut bw = 0u64;
    for i in 0..kp {
        let d = 0u128.wrapping_sub(ip[i] as u128).wrapping_sub(bw as u128);
        minv[i] = d as u64;
        bw = (d >> 127) as u64;
    }
    minv
}

fn compute_b_pow_mod_padded(exp_limbs: usize, n: &[u64], out_len: usize) -> Vec<u64> {
    let k = n.len();
    let mut num = vec![0u64; exp_limbs + 1];
    num[exp_limbs] = 1;
    let mut q_tmp = vec![0u64; exp_limbs - k + 2];
    let mut rem = vec![0u64; out_len];
    unsafe {
        __gmpn_tdiv_qr(
            q_tmp.as_mut_ptr(),
            rem.as_mut_ptr(),
            0,
            num.as_ptr(),
            (exp_limbs + 1) as mp_size_t,
            n.as_ptr(),
            k as mp_size_t,
        );
    }
    rem
}

impl SmeModData {
    #[cfg(has_sme2_asm)]
    pub(crate) fn build(m: &Modulus) -> Box<Self> {
        let k = m.n.len();
        debug_assert!(k >= 8);
        let kp4 = ((k + 3) / 4) * 4;
        let kp8 = ((k + 7) / 8) * 8;

        // Extra +16 zero limbs on n_limbs so Engine B (kp8/8 + 1) AoS vector reads stay in-bounds!
        let n_bytes = odd_line_bytes((kp8 + 16) * 8);
        let toep4_bytes = odd_line_bytes((kp4 + 38) * 64);
        let toep8_bytes = odd_line_bytes((kp8 / 2 + 8) * 64);

        let off_n_limbs = 0;
        let off_m_toep4_base = off_n_limbs + n_bytes;
        let off_minv_toep4_base = off_m_toep4_base + toep4_bytes;
        let off_m_toep8 = off_minv_toep4_base + toep4_bytes;
        let off_minv_toep8 = off_m_toep8 + toep8_bytes;
        let total = off_minv_toep8 + toep8_bytes;

        let mut buf = AlignedBytes::new(total);

        let mut n_pad_tmp = vec![0u64; kp8 + 32];
        n_pad_tmp[8..8 + k].copy_from_slice(&m.n);

        let minv4 = neg_binvert_mod_bk(&m.n, kp4);
        let mut minv4_pad = vec![0u64; kp4 + 32];
        minv4_pad[8..8 + kp4].copy_from_slice(&minv4);

        let minv8 = if kp8 == kp4 {
            minv4
        } else {
            neg_binvert_mod_bk(&m.n, kp8)
        };
        let mut minv8_pad = vec![0u64; kp8 + 32];
        minv8_pad[8..8 + kp8].copy_from_slice(&minv8);

        unsafe {
            let base = buf.as_mut_ptr();
            std::ptr::copy_nonoverlapping(m.n.as_ptr(), base.add(off_n_limbs) as *mut u64, k);

            // toep4: 16 zero vectors before p=-1; p=0 is at vector index 17 (byte offset 17*64).
            let m_t4_dst = base.add(off_m_toep4_base + 16 * 64) as *mut u16;
            let minv_t4_dst = base.add(off_minv_toep4_base + 16 * 64) as *mut u16;
            sme_build_toep4(m_t4_dst, n_pad_tmp.as_ptr().add(8), kp4);
            sme_build_toep4(minv_t4_dst, minv4_pad.as_ptr().add(8), kp4);

            let m_t8_dst = base.add(off_m_toep8) as *mut u16;
            let minv_t8_dst = base.add(off_minv_toep8) as *mut u16;
            sme_build_toep8(m_t8_dst, n_pad_tmp.as_ptr().add(8), kp8);
            sme_build_toep8(minv_t8_dst, minv8_pad.as_ptr().add(8), kp8);
        }

        let r_mod_n_kp4 = if kp4 == k {
            m.mont_one().to_vec()
        } else {
            compute_b_pow_mod_padded(kp4, &m.n, kp4)
        };
        let r2_mod_n_kp4 = if kp4 == k {
            m.r2_mod_n.clone()
        } else {
            compute_b_pow_mod_padded(2 * kp4, &m.n, kp4)
        };
        let (r_mod_n_kp8, r2_mod_n_kp8) = if kp8 == kp4 {
            (r_mod_n_kp4.clone(), r2_mod_n_kp4.clone())
        } else {
            (
                compute_b_pow_mod_padded(kp8, &m.n, kp8),
                compute_b_pow_mod_padded(2 * kp8, &m.n, kp8),
            )
        };

        Box::new(Self {
            k,
            kp4,
            kp8,
            buf,
            off_n_limbs,
            off_m_toep4_p0: off_m_toep4_base + 17 * 64,
            off_minv_toep4_p0: off_minv_toep4_base + 17 * 64,
            off_m_toep8,
            off_minv_toep8,
            r_mod_n_kp4,
            r2_mod_n_kp4,
            r_mod_n_kp8,
            r2_mod_n_kp8,
        })
    }

    #[cfg(not(has_sme2_asm))]
    pub(crate) fn build(_m: &Modulus) -> Box<Self> {
        unreachable!("SME2 assembly not built on this target")
    }

    #[inline(always)]
    pub(crate) fn n_limbs_ptr(&self) -> *const u64 {
        unsafe { self.buf.as_ptr().add(self.off_n_limbs) as *const u64 }
    }
    #[inline(always)]
    pub(crate) fn m_toep4_ptr(&self) -> *const u16 {
        unsafe { self.buf.as_ptr().add(self.off_m_toep4_p0) as *const u16 }
    }
    #[inline(always)]
    pub(crate) fn minv_toep4_ptr(&self) -> *const u16 {
        unsafe { self.buf.as_ptr().add(self.off_minv_toep4_p0) as *const u16 }
    }
    #[inline(always)]
    pub(crate) fn m_toep8_ptr(&self) -> *const u16 {
        unsafe { self.buf.as_ptr().add(self.off_m_toep8) as *const u16 }
    }
    #[inline(always)]
    pub(crate) fn minv_toep8_ptr(&self) -> *const u16 {
        unsafe { self.buf.as_ptr().add(self.off_minv_toep8) as *const u16 }
    }
}

/// Reusable 256-byte-aligned SME2 workspace (embedded in `MontScratch` or created per `pow_*` call).
/// Zero 4 KiB / 16 KiB aliasing: every region starts on an odd 128-byte cache-line boundary.
pub(crate) struct SmeScratch {
    #[allow(dead_code)]
    pub max_kp: usize,
    buf: AlignedBytes,
    off_x_soa: usize,
    off_y_soa: usize,
    off_z_soa: usize,
    off_t_soa: usize,      // points past 48-limb (384B) pre-padding for Engine B!
    off_q_soa: usize,      // points past 48-limb (384B) pre-padding for Engine B!
    off_tmp_soa: usize,
    off_aos_a: usize,      // points to stream 0 a[0] (48 zero limbs = 384B before!)
    off_aos_b: usize,      // points to stream 0 b[0] (48 zero limbs = 384B before!)
    pub aos_stride: usize,
    off_b_toep: usize,
    off_l_aos: usize,
    off_c_aos: usize,
    pub lc_stride: usize,
    off_spill_buf: usize,
    /// Modulus limb count of the last single-call use of this workspace (0 while it is fresh).
    #[allow(dead_code)]
    last_k: usize,
}

impl SmeScratch {
    pub(crate) fn new(max_k: usize) -> Self {
        let max_kp = ((max_k.max(8) + 7) / 8) * 8;
        let pad_bytes = 512usize; // 64 limbs = 512B >= 48 limbs zero padding!
        let soa_k_bytes = odd_line_bytes(max_kp * 64);
        let soa_t_bytes = odd_line_bytes(pad_bytes + 2 * max_kp * 64 + pad_bytes);
        let soa_q_bytes = odd_line_bytes(pad_bytes + max_kp * 64 + pad_bytes);
        let soa_tmp_bytes = odd_line_bytes((max_kp + 6) * 64);
        let aos_stride = odd_line_bytes(pad_bytes + max_kp * 8 + pad_bytes);
        let aos_8_bytes = odd_line_bytes(8 * aos_stride);
        let b_toep_bytes = odd_line_bytes((max_kp / 2 + 8) * 64);
        let lc_stride = odd_line_bytes(2 * max_kp * 8 + 128);
        let lc_8_bytes = odd_line_bytes(8 * lc_stride);
        let spill_bytes = odd_line_bytes((max_kp / 8 + 8) * 128);

        let off_x_soa = 0;
        let off_y_soa = off_x_soa + soa_k_bytes;
        let off_z_soa = off_y_soa + soa_k_bytes;
        let off_t_base = off_z_soa + soa_k_bytes;
        let off_q_base = off_t_base + soa_t_bytes;
        let off_tmp_soa = off_q_base + soa_q_bytes;
        let off_aos_a_base = off_tmp_soa + soa_tmp_bytes;
        let off_aos_b_base = off_aos_a_base + aos_8_bytes;
        let off_b_toep = off_aos_b_base + aos_8_bytes;
        let off_l_aos = off_b_toep + b_toep_bytes;
        let off_c_aos = off_l_aos + lc_8_bytes;
        let off_spill_buf = off_c_aos + lc_8_bytes;
        let total = off_spill_buf + spill_bytes;

        let buf = AlignedBytes::new(total);
        Self {
            max_kp,
            buf,
            off_x_soa,
            off_y_soa,
            off_z_soa,
            off_t_soa: off_t_base + pad_bytes,
            off_q_soa: off_q_base + pad_bytes,
            off_tmp_soa,
            off_aos_a: off_aos_a_base + pad_bytes,
            off_aos_b: off_aos_b_base + pad_bytes,
            aos_stride,
            off_b_toep,
            off_l_aos,
            off_c_aos,
            lc_stride,
            off_spill_buf,
            last_k: 0,
        }
    }

    /// Call before a single-call kernel (`mont_sqr_multi`, `mont_mul_multi`) on a caller-owned workspace.
    ///
    /// The kernels read zero padding around the AoS operands and only rewrite the limbs of the
    /// current modulus. After a use with a larger modulus that padding would hold the earlier
    /// operands, and the products would be wrong. When the limb count changes, the workspace is
    /// therefore returned to its freshly allocated all-zero state; calls with an unchanged limb
    /// count pay nothing.
    #[allow(dead_code)]
    #[inline]
    pub(crate) fn prepare_single_call(&mut self, k: usize) {
        if self.last_k != k {
            if self.last_k != 0 {
                self.buf.zero_all();
            }
            self.last_k = k;
        }
    }

    #[inline(always)]
    pub(crate) fn x_soa_ptr(&mut self) -> *mut u64 {
        unsafe { self.buf.as_mut_ptr().add(self.off_x_soa) as *mut u64 }
    }
    #[inline(always)]
    pub(crate) fn y_soa_ptr(&mut self) -> *mut u64 {
        unsafe { self.buf.as_mut_ptr().add(self.off_y_soa) as *mut u64 }
    }
    #[allow(dead_code)]
    #[inline(always)]
    pub(crate) fn z_soa_ptr(&mut self) -> *mut u64 {
        unsafe { self.buf.as_mut_ptr().add(self.off_z_soa) as *mut u64 }
    }

    /// Zero inactive stream slices in `l_aos` and `c_aos` (and `aos_a`/`aos_b` for Engine B)
    /// when `n_streams < 8` (cheap O(kp) setup once before `smstart`).
    #[inline]
    pub(crate) fn zero_inactive_lc(&mut self, n_streams: usize, kp: usize) {
        if n_streams < 8 {
            let bytes = 2 * kp * 8;
            let base = self.buf.as_mut_ptr();
            unsafe {
                for s in n_streams..8 {
                    std::ptr::write_bytes(base.add(self.off_l_aos + s * self.lc_stride), 0, bytes);
                    std::ptr::write_bytes(base.add(self.off_c_aos + s * self.lc_stride), 0, bytes);
                }
            }
        }
    }

    /// Zero `q_soa` pre/post padding and `t_soa` pre-padding for Engine B.
    #[inline]
    pub(crate) fn zero_engine_b_pads(&mut self, kp8: usize) {
        let base = self.buf.as_mut_ptr();
        unsafe {
            // t_soa pre-padding (512B before off_t_soa)
            std::ptr::write_bytes(base.add(self.off_t_soa - 512), 0, 512);
            // q_soa pre-padding and post-padding (512B before and after kp8*8 bytes)
            std::ptr::write_bytes(base.add(self.off_q_soa - 512), 0, 512);
            std::ptr::write_bytes(base.add(self.off_q_soa + kp8 * 8), 0, 512);
        }
    }

    #[cfg(has_sme2_asm)]
    pub(crate) fn make_ctx(
        &mut self,
        m: &Modulus,
        sme: &SmeModData,
        kp: usize,
        n_streams: usize,
        sched_ptr: *const u64,
        sched_len: usize,
        mult_table: *const u64,
        aux_ptr: *const u64,
        aux_len: usize,
    ) -> SmeCtx {
        let base = self.buf.as_mut_ptr();
        unsafe {
            SmeCtx {
                k: m.n.len(),
                kp,
                n_streams,
                n_lz: m.n_lz as u64,
                n_d1: m.n_d1,
                n_v1: m.n_v1,
                n_limbs: sme.n_limbs_ptr(),
                minv_toep4: sme.minv_toep4_ptr(),
                m_toep4: sme.m_toep4_ptr(),
                minv_toep8: sme.minv_toep8_ptr(),
                m_toep8: sme.m_toep8_ptr(),
                x_soa: base.add(self.off_x_soa) as *mut u64,
                t_soa: base.add(self.off_t_soa) as *mut u64,
                q_soa: base.add(self.off_q_soa) as *mut u64,
                tmp_soa: base.add(self.off_tmp_soa) as *mut u64,
                aos_a: base.add(self.off_aos_a) as *mut u64,
                aos_b: base.add(self.off_aos_b) as *mut u64,
                aos_stride: self.aos_stride,
                b_toep: base.add(self.off_b_toep) as *mut u16,
                l_aos: base.add(self.off_l_aos) as *mut u64,
                c_aos: base.add(self.off_c_aos) as *mut u64,
                lc_stride: self.lc_stride,
                spill_buf: base.add(self.off_spill_buf) as *mut u64,
                sched_ptr,
                sched_len,
                mult_table,
                y_soa: base.add(self.off_y_soa) as *mut u64,
                z_soa: base.add(self.off_z_soa) as *mut u64,
                aux_ptr,
                aux_len,
            }
        }
    }
}

#[inline(always)]
fn get_bit(e: &[u64], idx: usize) -> u64 {
    (e[idx >> 6] >> (idx & 63)) & 1
}

#[inline(always)]
fn get_bits_u64(e: &[u64], hi_bit: usize, count: usize) -> usize {
    let lo_bit = hi_bit + 1 - count;
    let limb = lo_bit >> 6;
    let shift = lo_bit & 63;
    let mask = (1u64 << count) - 1;
    let mut v = e[limb] >> shift;
    if shift + count > 64 {
        v |= e[limb + 1] << (64 - shift);
    }
    (v & mask) as usize
}

#[inline(always)]
fn pack_step(sqrs: u32, mul_idx: u32) -> u64 {
    (sqrs as u64) | ((mul_idx as u64) << 32)
}

/// Build shared sliding-window schedule and 1-limb multiplier table for `pow_limb_multi`.
/// Automatically selects the largest window `w` (`1..=6`) where every `bases[s]^(2^w - 1)` fits in `u64`.
fn build_limb_schedule<const S: usize>(bases: &[u64; S], e: &[u64]) -> (Vec<u64>, Vec<[u64; 8]>) {
    let max_b = bases.iter().copied().max().unwrap_or(0) as u128;
    let ebits = exp_bit_len(e);
    let mut w = 1usize;
    if max_b > 1 && ebits >= 4 {
        for cand in 2..=6usize {
            let max_exp = (1u32 << cand) - 1;
            if let Some(p) = max_b.checked_pow(max_exp) {
                if p <= u64::MAX as u128 {
                    w = cand;
                    continue;
                }
            }
            break;
        }
    }
    let n_odd = 1usize << (w - 1);
    let mut mult_table = vec![[0u64; 8]; n_odd];
    for s in 0..S {
        let b = bases[s] as u128;
        let b2 = b * b;
        let mut cur = b;
        for idx in 0..n_odd {
            mult_table[idx][s] = cur as u64;
            if idx + 1 < n_odd {
                cur = cur.wrapping_mul(b2);
            }
        }
    }

    let mut sched = Vec::with_capacity(ebits / w + 4);
    let mut pos = ebits as isize - 1;
    let mut started = false;
    while pos >= 0 {
        let mut sqrs = 0u32;
        while pos >= 0 && get_bit(e, pos as usize) == 0 {
            sqrs += 1;
            pos -= 1;
        }
        if pos >= 0 {
            let max_len = w.min((pos + 1) as usize);
            let mut v = get_bits_u64(e, pos as usize, max_len);
            let tz = v.trailing_zeros() as usize;
            v >>= tz;
            let len = max_len - tz;
            let mul_idx = (v >> 1) as u32;
            if !started {
                // First window: start from R_sme (Montgomery 1), multiply directly by bases[s]^v (0 sqrs!)
                sched.push(pack_step(0, mul_idx));
                started = true;
            } else {
                sched.push(pack_step(sqrs + len as u32, mul_idx));
            }
            pos -= len as isize;
        } else if sqrs > 0 {
            sched.push(pack_step(sqrs, u32::MAX));
        }
    }
    (sched, mult_table)
}

/// Build sliding-window schedule for `pow_wide_multi`. Returns `(n_odd, sched)`.
fn build_wide_schedule(e: &[u64]) -> (usize, Vec<u64>) {
    let ebits = exp_bit_len(e);
    let w = choose_window_size(ebits);
    let n_odd = 1usize << (w - 1);
    let mut sched = Vec::with_capacity(ebits / w + 4);
    let mut pos = ebits as isize - 1;
    let mut started = false;
    while pos >= 0 {
        let mut sqrs = 0u32;
        while pos >= 0 && get_bit(e, pos as usize) == 0 {
            sqrs += 1;
            pos -= 1;
        }
        if pos >= 0 {
            let max_len = w.min((pos + 1) as usize);
            let mut v = get_bits_u64(e, pos as usize, max_len);
            let tz = v.trailing_zeros() as usize;
            v >>= tz;
            let len = max_len - tz;
            let mul_idx = (v >> 1) as u32;
            if !started {
                sched.push(pack_step(0, mul_idx));
                started = true;
            } else {
                sched.push(pack_step(sqrs + len as u32, mul_idx));
            }
            pos -= len as isize;
        } else if sqrs > 0 {
            sched.push(pack_step(sqrs, u32::MAX));
        }
    }
    (n_odd, sched)
}

/// Decide whether to use Engine B (Mapping-B Short-REDC, zero wasted lanes) vs Engine A (Mapping-A 8-stream REDC)
/// for a given `(k, S)`. Tuned from measured end-to-end crossovers:
/// - `S == 1`: Engine B always wins.
/// - `S == 2`: Engine A wins at `k <= 32`, Engine B wins at `k >= 48`.
/// - `S == 3`: Engine A (with double-buffered RedcA8 + 4-chunk carry) wins at `k <= 192`, Engine B at `k >= 256`.
/// - `S >= 4`: Engine A always wins.
#[inline(always)]
fn use_engine_b(k: usize, s: usize) -> bool {
    match s {
        1 => true,
        2 => k >= 48,
        3 => k >= 256,
        _ => false,
    }
}

#[cfg(has_sme2_asm)]
pub(crate) fn pow_limb_multi_sme<const S: usize>(
    m: &Modulus,
    bases: &[u64; S],
    e: &[u64],
    outs: &mut [&mut [u64]; S],
) {
    let k = m.n.len();
    let sme = m.sme_data();
    let eng_b = use_engine_b(k, S);
    let kp = if eng_b { sme.kp8 } else { sme.kp4 };
    let r_mod = if eng_b {
        &sme.r_mod_n_kp8
    } else {
        &sme.r_mod_n_kp4
    };

    let (sched, mult_table) = build_limb_schedule(bases, e);
    let mut scr = SmeScratch::new(kp);
    if eng_b {
        scr.zero_engine_b_pads(kp);
    } else {
        scr.zero_inactive_lc(S, kp);
    }

    // Initialize x_soa = R_sme mod N in active streams 0..S, 0 in inactive streams S..8
    let x_soa = scr.x_soa_ptr();
    unsafe {
        for i in 0..kp {
            let v = r_mod[i];
            let row = x_soa.add(i * 8);
            for s in 0..S {
                *row.add(s) = v;
            }
            for s in S..8 {
                *row.add(s) = 0;
            }
        }
    }

    // Ensure 64-byte alignment for mult_table (copy into aligned vec of CacheLine / AlignedBytes)
    let mut mt_aligned = AlignedBytes::new(mult_table.len() * 64);
    unsafe {
        std::ptr::copy_nonoverlapping(
            mult_table.as_ptr() as *const u8,
            mt_aligned.as_mut_ptr(),
            mult_table.len() * 64,
        );
    }

    let ctx = scr.make_ctx(
        m,
        sme,
        kp,
        S,
        sched.as_ptr(),
        sched.len(),
        mt_aligned.as_ptr() as *const u64,
        std::ptr::null(),
        0,
    );

    unsafe {
        if eng_b {
            sme_pow_limb_b(&ctx);
        } else {
            sme_pow_limb_soa8(&ctx);
        }
        // Extract plain canonical results from x_soa[0..k]
        let x_out = scr.x_soa_ptr();
        for s in 0..S {
            for i in 0..k {
                outs[s][i] = *x_out.add(i * 8 + s);
            }
        }
    }
}

#[cfg(has_sme2_asm)]
pub(crate) fn pow_wide_multi_sme<const S: usize>(
    m: &Modulus,
    bases: &[&[u64]; S],
    e: &[u64],
    outs: &mut [&mut [u64]; S],
) {
    let k = m.n.len();
    let sme = m.sme_data();
    let eng_b = use_engine_b(k, S);
    let kp = if eng_b { sme.kp8 } else { sme.kp4 };
    let r2_mod = if eng_b {
        &sme.r2_mod_n_kp8
    } else {
        &sme.r2_mod_n_kp4
    };

    let (n_odd, sched) = build_wide_schedule(e);
    let mut scr = SmeScratch::new(kp);
    if eng_b {
        scr.zero_engine_b_pads(kp);
    } else {
        scr.zero_inactive_lc(S, kp);
    }

    // Window table storage: n_odd entries of kp * 64 bytes each (256B aligned)
    let mut tab_buf = AlignedBytes::new(n_odd * kp * 64);

    // Load plain canonical bases into x_soa and r2_mod into y_soa
    let x_soa = scr.x_soa_ptr();
    let y_soa = scr.y_soa_ptr();
    unsafe {
        for i in 0..k {
            let xrow = x_soa.add(i * 8);
            let yrow = y_soa.add(i * 8);
            let r2i = r2_mod[i];
            for s in 0..S {
                *xrow.add(s) = bases[s][i];
                *yrow.add(s) = r2i;
            }
            for s in S..8 {
                *xrow.add(s) = 0;
                *yrow.add(s) = 0;
            }
        }
        for i in k..kp {
            let xrow = x_soa.add(i * 8);
            let yrow = y_soa.add(i * 8);
            let r2i = r2_mod[i];
            for s in 0..S {
                *xrow.add(s) = 0;
                *yrow.add(s) = r2i;
            }
            for s in S..8 {
                *xrow.add(s) = 0;
                *yrow.add(s) = 0;
            }
        }
    }

    let ctx = scr.make_ctx(
        m,
        sme,
        kp,
        S,
        sched.as_ptr(),
        sched.len(),
        tab_buf.as_mut_ptr() as *const u64,
        std::ptr::null(),
        n_odd,
    );

    unsafe {
        if eng_b {
            sme_pow_wide_b(&ctx);
        } else {
            sme_pow_wide_soa8(&ctx);
        }
        let x_out = scr.x_soa_ptr();
        for s in 0..S {
            for i in 0..k {
                outs[s][i] = *x_out.add(i * 8 + s);
            }
        }
    }
}

/// Single-call SME2 `mont_sqr_multi` (requires `k % 4 == 0 && k >= 8` so `R_sme == B^k`).
/// Uses caller's `SmeScratch` with ZERO heap allocation!
#[cfg(has_sme2_asm)]
pub(crate) fn mont_sqr_multi_sme<const S: usize>(
    m: &Modulus,
    x: &mut [&mut [u64]; S],
    scr: &mut SmeScratch,
) {
    let k = m.n.len();
    debug_assert!(k >= 8 && (k & 3) == 0);
    let sme = m.sme_data();
    scr.prepare_single_call(k);
    scr.zero_inactive_lc(S, k);

    let x_soa = scr.x_soa_ptr();
    unsafe {
        for i in 0..k {
            let row = x_soa.add(i * 8);
            for s in 0..S {
                *row.add(s) = x[s][i];
            }
            for s in S..8 {
                *row.add(s) = 0;
            }
        }
    }
    let ctx = scr.make_ctx(
        m,
        sme,
        k,
        S,
        std::ptr::null(),
        0,
        std::ptr::null(),
        std::ptr::null(),
        0,
    );
    unsafe {
        sme_mont_sqr_soa8(&ctx);
        let x_out = scr.x_soa_ptr();
        for s in 0..S {
            for i in 0..k {
                x[s][i] = *x_out.add(i * 8 + s);
            }
        }
    }
}

/// Single-call SME2 `mont_mul_multi` (requires `k % 4 == 0 && k >= 8` so `R_sme == B^k`).
/// Uses caller's `SmeScratch` with ZERO heap allocation!
#[cfg(has_sme2_asm)]
pub(crate) fn mont_mul_multi_sme<const S: usize>(
    m: &Modulus,
    x: &mut [&mut [u64]; S],
    y: &[&[u64]; S],
    scr: &mut SmeScratch,
) {
    let k = m.n.len();
    debug_assert!(k >= 8 && (k & 3) == 0);
    let sme = m.sme_data();
    scr.prepare_single_call(k);
    scr.zero_inactive_lc(S, k);

    let x_soa = scr.x_soa_ptr();
    let y_soa = scr.y_soa_ptr();
    unsafe {
        for i in 0..k {
            let xrow = x_soa.add(i * 8);
            let yrow = y_soa.add(i * 8);
            for s in 0..S {
                *xrow.add(s) = x[s][i];
                *yrow.add(s) = y[s][i];
            }
            for s in S..8 {
                *xrow.add(s) = 0;
                *yrow.add(s) = 0;
            }
        }
    }
    let ctx = scr.make_ctx(
        m,
        sme,
        k,
        S,
        std::ptr::null(),
        0,
        std::ptr::null(),
        std::ptr::null(),
        0,
    );
    unsafe {
        sme_mont_mul_soa8(&ctx);
        let x_out = scr.x_soa_ptr();
        for s in 0..S {
            for i in 0..k {
                x[s][i] = *x_out.add(i * 8 + s);
            }
        }
    }
}
