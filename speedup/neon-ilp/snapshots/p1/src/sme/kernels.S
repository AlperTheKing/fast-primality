// Production SME2 Multi-Precision Montgomery Kernels for neon-kernel-r3 (Apple Silicon arm64 SME2).
//
// IMPORTANT DARWIN ASSEMBLER RULE: Never use `;` as an instruction separator (it starts a comment!).
// One instruction per line throughout this file.
//
// Implemented routines:
//   - _sme_get_svl_bytes:     runtime SVL query (rdsvl, must be 64 bytes)
//   - _sme_build_toep4:       precompute stride-4 u16 Toeplitz table (Mapping-A REDC)
//   - _sme_build_toep8:       precompute stride-8 u16 Toeplitz table (Mapping-B REDC)
//   - _sme_pow_limb_soa8:     Engine A fused 1..8-stream pow_limb (ONE smstart/smstop!)
//   - _sme_pow_wide_soa8:     Engine A fused 1..8-stream pow_wide with in-SME window table!
//   - _sme_mont_sqr_soa8:     Engine A single-call 1..8-stream mont_sqr_multi
//   - _sme_mont_mul_soa8:     Engine A single-call 1..8-stream mont_mul_multi
//   - _sme_pow_limb_b:        Engine B fused 1..3-stream pow_limb (zero wasted lanes via Mapping-B Short-REDC!)
//   - _sme_pow_wide_b:        Engine B fused 1..3-stream pow_wide (zero wasted lanes via Mapping-B Short-REDC!)
//
// SmeCtx struct layout (x19 = const SmeCtx *ctx):
//   0:   k             (usize, exact modulus limbs >= 8)
//   8:   kp            (usize, padded limbs: mult of 4 for Engine A, mult of 8 for Engine B)
//   16:  n_streams     (usize, active streams 1..=8)
//   24:  n_lz          (u64, leading zeros of N[k-1], 0..63)
//   32:  n_d1          (u64, normalized top limb + 1, or 0 if all-ones)
//   40:  n_v1          (u64, 2-by-1 reciprocal limb)
//   48:  n_limbs       (*const u64, kp limbs zero-padded, 64B aligned)
//   56:  minv_toep4    (*const u16, points to p=0, 16 zero vecs before/after)
//   64:  m_toep4       (*const u16, points to p=0, 16 zero vecs before/after)
//   72:  minv_toep8    (*const u16, kp/2 + 1 vecs)
//   80:  m_toep8       (*const u16, kp/2 + 1 vecs)
//   88:  x_soa         (*mut u64, kp vecs)
//   96:  t_soa         (*mut u64, 2*kp vecs)
//   104: q_soa         (*mut u64, kp vecs)
//   112: tmp_soa       (*mut u64, (kp + 2) vecs)
//   120: aos_a         (*mut u64, 8 streams padded AoS, points to stream 0 a[0], >=48 zero limbs before/after)
//   128: aos_b         (*mut u64, 8 streams padded AoS, same layout)
//   136: aos_stride    (usize, byte stride between streams in aos_a / aos_b)
//   144: b_toep        (*mut u16, (kp/2 + 8) vecs)
//   152: l_aos         (*mut u64, 8 streams raw L_out, 2*kp limbs each, stride lc_stride)
//   160: c_aos         (*mut u64, 8 streams raw C_out, 2*kp limbs each, stride lc_stride)
//   168: lc_stride     (usize, byte stride between streams in l_aos / c_aos)
//   176: spill_buf     (*mut u64, 2 * (kp/16 + 4) vecs: [lo_0, hi_0, lo_1, hi_1, ...])
//   184: sched_ptr     (*const u64, packed u64: low 32 = sqrs, high 32 = mul_idx (0xffffffff = none))
//   192: sched_len     (usize)
//   200: mult_table    (*const u64, pow_limb: [mul_idx][8 u64]; pow_wide: [mul_idx][kp vecs SoA])
//   208: y_soa         (*mut u64, kp vecs extra SoA)
//   216: z_soa         (*mut u64, kp vecs extra SoA)
//   224: aux_ptr       (*const u64, extra pointer)
//   232: aux_len       (usize, extra count / n_odd)

.equ CTX_K,           0
.equ CTX_KP,          8
.equ CTX_NSTREAMS,    16
.equ CTX_NLZ,         24
.equ CTX_ND1,         32
.equ CTX_NV1,         40
.equ CTX_NLIMBS,      48
.equ CTX_MINV_TOEP4,  56
.equ CTX_M_TOEP4,     64
.equ CTX_MINV_TOEP8,  72
.equ CTX_M_TOEP8,     80
.equ CTX_X_SOA,       88
.equ CTX_T_SOA,       96
.equ CTX_Q_SOA,       104
.equ CTX_TMP_SOA,     112
.equ CTX_AOS_A,       120
.equ CTX_AOS_B,       128
.equ CTX_AOS_STRIDE,  136
.equ CTX_B_TOEP,      144
.equ CTX_L_AOS,       152
.equ CTX_C_AOS,       160
.equ CTX_LC_STRIDE,   168
.equ CTX_SPILL_BUF,   176
.equ CTX_SCHED_PTR,   184
.equ CTX_SCHED_LEN,   192
.equ CTX_MULT_TABLE,  200
.equ CTX_Y_SOA,       208
.equ CTX_Z_SOA,       216
.equ CTX_AUX_PTR,     224
.equ CTX_AUX_LEN,     232

.text
.p2align 4

// Toeplitz u16 permutation table (64B aligned)
.p2align 6
.Ltbl_b_perm:
    .hword 4, 3, 2, 1
    .hword 5, 4, 3, 2
    .hword 6, 5, 4, 3
    .hword 7, 6, 5, 4
    .hword 8, 7, 6, 5
    .hword 9, 8, 7, 6
    .hword 10, 9, 8, 7
    .hword 11, 10, 9, 8

// =========================================================================
// Runtime SVL query (only called after sysctl FEAT_SME2 == 1)
// =========================================================================
.globl _sme_get_svl_bytes
_sme_get_svl_bytes:
    rdsvl x0, #1
    ret

// =========================================================================
// Precomputation helpers: Toeplitz tables for Modulus
// =========================================================================
// void sme_build_toep4(uint16_t *dst, const uint64_t *m_padded, size_t kp)
// m_padded must have >= 16 zero bytes before m[0] and >= 64 zero bytes after m[kp-1].
// Writes kp + 2 vectors (p = -1 .. kp).
.globl _sme_build_toep4
_sme_build_toep4:
    stp d8, d9, [sp, #-64]!
    stp d10, d11, [sp, #16]
    stp d12, d13, [sp, #32]
    stp d14, d15, [sp, #48]
    adrp x9, .Ltbl_b_perm@PAGE
    add x9, x9, .Ltbl_b_perm@PAGEOFF
    smstart
    ldr z28, [x9]
    add x2, x2, #2
    sub x1, x1, #16
1:
    ldr z0, [x1]
    tbl z1.h, {z0.h}, z28.h
    str z1, [x0]
    add x1, x1, #8
    add x0, x0, #64
    subs x2, x2, #1
    b.ne 1b
    smstop
    ldp d14, d15, [sp, #48]
    ldp d12, d13, [sp, #32]
    ldp d10, d11, [sp, #16]
    ldp d8, d9, [sp], #64
    ret

// void sme_build_toep8(uint16_t *dst, const uint64_t *m_padded, size_t kp)
// m_padded must have >= 8 zero bytes before m[0] and >= 64 zero bytes after m[kp-1].
// Writes kp/2 + 1 vectors (j = 0 .. kp/2).
.globl _sme_build_toep8
_sme_build_toep8:
    stp d8, d9, [sp, #-64]!
    stp d10, d11, [sp, #16]
    stp d12, d13, [sp, #32]
    stp d14, d15, [sp, #48]
    adrp x9, .Ltbl_b_perm@PAGE
    add x9, x9, .Ltbl_b_perm@PAGEOFF
    smstart
    ldr z28, [x9]
    lsr x2, x2, #1
    add x2, x2, #1
    sub x1, x1, #8
1:
    ldr z0, [x1]
    tbl z1.h, {z0.h}, z28.h
    str z1, [x0]
    add x1, x1, #16
    add x0, x0, #64
    subs x2, x2, #1
    b.ne 1b
    smstop
    ldp d14, d15, [sp, #48]
    ldp d12, d13, [sp, #32]
    ldp d10, d11, [sp, #16]
    ldp d8, d9, [sp], #64
    ret

// =========================================================================
// Common Streaming Mode Prologue / Epilogue Macros
// =========================================================================
// Preserves x19..x30 and d8..d15. Initializes invariant streaming constants:
//   p0 = ptrue.d, p2 = ptrue.h, w12 = 0, w13 = 4
//   z24 = 0, z25 = -1, z26 = 1, z27 = 0xffffffff, z28 = tbl_b_perm
.macro SME_ENTER
    stp x19, x20, [sp, #-160]!
    stp x21, x22, [sp, #16]
    stp x23, x24, [sp, #32]
    stp x25, x26, [sp, #48]
    stp x27, x28, [sp, #64]
    stp x29, x30, [sp, #80]
    stp d8, d9, [sp, #96]
    stp d10, d11, [sp, #112]
    stp d12, d13, [sp, #128]
    stp d14, d15, [sp, #144]
    mov x19, x0
    adrp x9, .Ltbl_b_perm@PAGE
    add x9, x9, .Ltbl_b_perm@PAGEOFF
    mov x10, #0xffffffff
    smstart
    ptrue p0.d
    ptrue p2.h
    mov w12, #0
    mov w13, #4
    dup z24.d, #0
    dup z25.d, #-1
    dup z26.d, #1
    dup z27.d, x10
    ldr z28, [x9]
.endm

.macro SME_EXIT
    smstop
    ldp d14, d15, [sp, #144]
    ldp d12, d13, [sp, #128]
    ldp d10, d11, [sp, #112]
    ldp d8, d9, [sp, #96]
    ldp x29, x30, [sp, #80]
    ldp x27, x28, [sp, #64]
    ldp x25, x26, [sp, #48]
    ldp x23, x24, [sp, #32]
    ldp x21, x22, [sp, #16]
    ldp x19, x20, [sp], #160
    ret
.endm

// =========================================================================
// Helper Macros (called inside streaming mode with invariant regs intact)
// =========================================================================

// Collapse Mapping-B tile `tile_id` into raw (L, C) stored at [l_reg, #off], [c_reg, #off].
// ZERO Kogge-Stone! Updates spills z16..z19 in-place.
.macro COLLAPSE_RAW_STORE tile_id, l_reg, c_reg, off
    mova {z0.d-z3.d}, za\tile_id\()v.d[w12, 0:3]
    mova {z4.d-z7.d}, za\tile_id\()v.d[w13, 0:3]
    ext z16.b, z16.b, z4.b, #56
    ext z17.b, z17.b, z5.b, #56
    ext z18.b, z18.b, z6.b, #56
    ext z19.b, z19.b, z7.b, #56
    add z0.d, z0.d, z16.d
    add z1.d, z1.d, z17.d
    add z2.d, z2.d, z18.d
    add z3.d, z3.d, z19.d
    mov z16.d, z4.d
    mov z17.d, z5.d
    mov z18.d, z6.d
    mov z19.d, z7.d
    lsl z1.d, z1.d, #16
    lsl z3.d, z3.d, #16
    add z0.d, z0.d, z1.d
    add z2.d, z2.d, z3.d
    lsr z1.d, z0.d, #32
    and z0.d, z0.d, z27.d
    add z2.d, z2.d, z1.d
    lsr z3.d, z2.d, #32
    lsl z2.d, z2.d, #32
    orr z0.d, z0.d, z2.d
    str z0, [\l_reg, #\off, mul vl]
    str z3, [\c_reg, #\off, mul vl]
.endm

// Pack lane 7 of z16..z19 (block-end spill v4[7]..v7[7]) into (slo, shi) in lane 0 (lanes 1..7 = 0),
// and store to [sp_ptr, #0] and [sp_ptr, #1]. Clobbers z0..z3.
.macro PACK_BLOCK_SPILL sp_ptr
    lsl z1.d, z17.d, #16
    lsl z3.d, z19.d, #16
    add z0.d, z16.d, z1.d
    add z2.d, z18.d, z3.d
    lsr z1.d, z0.d, #32
    and z0.d, z0.d, z27.d
    add z2.d, z2.d, z1.d
    lsr z3.d, z2.d, #32
    lsl z2.d, z2.d, #32
    orr z0.d, z0.d, z2.d
    // Move lane 7 to lane 0, zero lanes 1..7 via ext(x, zero, #56)!
    ext z0.b, z0.b, z24.b, #56
    ext z3.b, z3.b, z24.b, #56
    str z0, [\sp_ptr, #0, mul vl]
    str z3, [\sp_ptr, #1, mul vl]
.endm

// Exact branchless Kogge-Stone collapse for Mapping-B tile (for Engine B RedcB1).
.macro COLLAPSE_B_EXACT tile_id, out_reg, out_off
    mova {z0.d-z3.d}, za\tile_id\()v.d[w12, 0:3]
    mova {z4.d-z7.d}, za\tile_id\()v.d[w13, 0:3]
    ext z16.b, z16.b, z4.b, #56
    ext z17.b, z17.b, z5.b, #56
    ext z18.b, z18.b, z6.b, #56
    ext z19.b, z19.b, z7.b, #56
    add z0.d, z0.d, z16.d
    add z1.d, z1.d, z17.d
    add z2.d, z2.d, z18.d
    add z3.d, z3.d, z19.d
    mov z16.d, z4.d
    mov z17.d, z5.d
    mov z18.d, z6.d
    mov z19.d, z7.d
    lsl z1.d, z1.d, #16
    lsl z3.d, z3.d, #16
    add z0.d, z0.d, z1.d
    add z2.d, z2.d, z3.d
    lsr z1.d, z0.d, #32
    and z0.d, z0.d, z27.d
    add z2.d, z2.d, z1.d
    lsr z3.d, z2.d, #32
    lsl z2.d, z2.d, #32
    orr z0.d, z0.d, z2.d
    ext z20.b, z20.b, z3.b, #56
    add z2.d, z0.d, z20.d
    mov z20.d, z3.d
    cmplo p1.d, p0/z, z2.d, z0.d
    cmpeq p3.d, p0/z, z2.d, z25.d
    sel z4.d, p1, z26.d, z24.d
    sel z5.d, p3, z26.d, z24.d
    mov z6.d, z24.d
    mov z7.d, z24.d
    ext z6.b, z6.b, z4.b, #56
    ext z7.b, z7.b, z5.b, #56
    and z6.d, z6.d, z5.d
    orr z4.d, z4.d, z6.d
    and z5.d, z5.d, z7.d
    mov z6.d, z24.d
    mov z7.d, z24.d
    ext z6.b, z6.b, z4.b, #48
    ext z7.b, z7.b, z5.b, #48
    and z6.d, z6.d, z5.d
    orr z4.d, z4.d, z6.d
    and z5.d, z5.d, z7.d
    mov z6.d, z24.d
    ext z6.b, z6.b, z4.b, #32
    and z6.d, z6.d, z5.d
    orr z4.d, z4.d, z6.d
    mov z6.d, z24.d
    ext z6.b, z6.b, z4.b, #56
    add z2.d, z2.d, z6.d
    add z20.d, z20.d, z4.d
    str z2, [\out_reg, #\out_off, mul vl]
.endm

// Exact branchless Kogge-Stone collapse + add T[off] (for Engine B RedcB1 Phase 2).
.macro COLLAPSE_B_ADD_T tile_id, t_reg, out_reg, off
    mova {z0.d-z3.d}, za\tile_id\()v.d[w12, 0:3]
    mova {z4.d-z7.d}, za\tile_id\()v.d[w13, 0:3]
    ldr z8, [\t_reg, #\off, mul vl]
    ext z16.b, z16.b, z4.b, #56
    ext z17.b, z17.b, z5.b, #56
    ext z18.b, z18.b, z6.b, #56
    ext z19.b, z19.b, z7.b, #56
    add z0.d, z0.d, z16.d
    add z1.d, z1.d, z17.d
    add z2.d, z2.d, z18.d
    add z3.d, z3.d, z19.d
    mov z16.d, z4.d
    mov z17.d, z5.d
    mov z18.d, z6.d
    mov z19.d, z7.d
    and z9.d, z8.d, z27.d
    lsr z8.d, z8.d, #32
    lsl z1.d, z1.d, #16
    lsl z3.d, z3.d, #16
    add z0.d, z0.d, z9.d
    add z2.d, z2.d, z8.d
    add z0.d, z0.d, z1.d
    add z2.d, z2.d, z3.d
    lsr z1.d, z0.d, #32
    and z0.d, z0.d, z27.d
    add z2.d, z2.d, z1.d
    lsr z3.d, z2.d, #32
    lsl z2.d, z2.d, #32
    orr z0.d, z0.d, z2.d
    ext z20.b, z20.b, z3.b, #56
    add z2.d, z0.d, z20.d
    mov z20.d, z3.d
    cmplo p1.d, p0/z, z2.d, z0.d
    cmpeq p3.d, p0/z, z2.d, z25.d
    sel z4.d, p1, z26.d, z24.d
    sel z5.d, p3, z26.d, z24.d
    mov z6.d, z24.d
    mov z7.d, z24.d
    ext z6.b, z6.b, z4.b, #56
    ext z7.b, z7.b, z5.b, #56
    and z6.d, z6.d, z5.d
    orr z4.d, z4.d, z6.d
    and z5.d, z5.d, z7.d
    mov z6.d, z24.d
    mov z7.d, z24.d
    ext z6.b, z6.b, z4.b, #48
    ext z7.b, z7.b, z5.b, #48
    and z6.d, z6.d, z5.d
    orr z4.d, z4.d, z6.d
    and z5.d, z5.d, z7.d
    mov z6.d, z24.d
    ext z6.b, z6.b, z4.b, #32
    and z6.d, z6.d, z5.d
    orr z4.d, z4.d, z6.d
    mov z6.d, z24.d
    ext z6.b, z6.b, z4.b, #56
    add z2.d, z2.d, z6.d
    add z20.d, z20.d, z4.d
    str z2, [\out_reg, #\off, mul vl]
.endm

// Mapping-A drain macros (parallel 2-limb pre-combine!)
.macro DRAIN_A_Q_FAST tile_id, q_reg, off0, off1
    mova {z0.d-z3.d}, za\tile_id\()v.d[w12, 0:3]
    mova {z4.d-z7.d}, za\tile_id\()v.d[w13, 0:3]
    lsl z1.d, z1.d, #16
    lsl z3.d, z3.d, #16
    lsl z5.d, z5.d, #16
    lsl z7.d, z7.d, #16
    add z0.d, z0.d, z1.d
    add z2.d, z2.d, z3.d
    add z4.d, z4.d, z5.d
    add z6.d, z6.d, z7.d
    add z0.d, z0.d, z20.d
    lsr z1.d, z0.d, #32
    and z0.d, z0.d, z27.d
    add z2.d, z2.d, z1.d
    lsr z20.d, z2.d, #32
    lsl z2.d, z2.d, #32
    orr z0.d, z0.d, z2.d
    str z0, [\q_reg, #\off0, mul vl]
    add z4.d, z4.d, z20.d
    lsr z5.d, z4.d, #32
    and z4.d, z4.d, z27.d
    add z6.d, z6.d, z5.d
    lsr z20.d, z6.d, #32
    lsl z6.d, z6.d, #32
    orr z4.d, z4.d, z6.d
    str z4, [\q_reg, #\off1, mul vl]
.endm

.macro DRAIN_A_BOUNDARY tile_id, t_reg, t_off
    mova {z4.d-z7.d}, za\tile_id\()v.d[w13, 0:3]
    ldr z9, [\t_reg, #\t_off, mul vl]
    and z10.d, z9.d, z27.d
    lsr z9.d, z9.d, #32
    lsl z5.d, z5.d, #16
    lsl z7.d, z7.d, #16
    add z4.d, z4.d, z5.d
    add z6.d, z6.d, z7.d
    add z4.d, z4.d, z10.d
    add z6.d, z6.d, z9.d
    lsr z5.d, z4.d, #32
    and z4.d, z4.d, z27.d
    add z6.d, z6.d, z5.d
    lsr z20.d, z6.d, #32
    lsl z6.d, z6.d, #32
    orr z4.d, z4.d, z6.d
    cmpne p1.d, p0/z, z4.d, #0
    sel z5.d, p1, z26.d, z24.d
    add z20.d, z20.d, z5.d
.endm

.macro DRAIN_A_HI_FAST tile_id, t_reg, out_reg, t_off0, t_off1, o_off0, o_off1
    mova {z0.d-z3.d}, za\tile_id\()v.d[w12, 0:3]
    mova {z4.d-z7.d}, za\tile_id\()v.d[w13, 0:3]
    ldr z8, [\t_reg, #\t_off0, mul vl]
    ldr z9, [\t_reg, #\t_off1, mul vl]
    and z10.d, z8.d, z27.d
    lsr z8.d, z8.d, #32
    and z11.d, z9.d, z27.d
    lsr z9.d, z9.d, #32
    lsl z1.d, z1.d, #16
    lsl z3.d, z3.d, #16
    lsl z5.d, z5.d, #16
    lsl z7.d, z7.d, #16
    add z0.d, z0.d, z10.d
    add z2.d, z2.d, z8.d
    add z4.d, z4.d, z11.d
    add z6.d, z6.d, z9.d
    add z0.d, z0.d, z1.d
    add z2.d, z2.d, z3.d
    add z4.d, z4.d, z5.d
    add z6.d, z6.d, z7.d
    add z0.d, z0.d, z20.d
    lsr z1.d, z0.d, #32
    and z0.d, z0.d, z27.d
    add z2.d, z2.d, z1.d
    lsr z20.d, z2.d, #32
    lsl z2.d, z2.d, #32
    orr z0.d, z0.d, z2.d
    str z0, [\out_reg, #\o_off0, mul vl]
    add z4.d, z4.d, z20.d
    lsr z5.d, z4.d, #32
    and z4.d, z4.d, z27.d
    add z6.d, z6.d, z5.d
    lsr z20.d, z6.d, #32
    lsl z6.d, z6.d, #32
    orr z4.d, z4.d, z6.d
    str z4, [\out_reg, #\o_off1, mul vl]
.endm

// Fast bitwise SoA carry propagation step across all 8 streams (ZERO cmplo, ZERO sel!)
// Exact because z31 < 2^20 < 2^63, so (L + z31) wraps iff MSB(L)==1 && MSB(L+z31)==0 = bic(L, S) >> 63!
.macro SOA_PROP_STORE Lreg, Creg, out_ptr, off
    add z29.d, \Lreg\().d, z31.d
    bic z30.d, \Lreg\().d, z29.d
    lsr z30.d, z30.d, #63
    add z31.d, \Creg\().d, z30.d
    str z29, [\out_ptr, #\off, mul vl]
.endm

// Helper macro to transpose 1 tile (8 streams x 8 limbs) from AoS into za[za_id]h
.macro TRANSPOSE_TILE_8 base_aos, tile_off, s1, s2, s3, s4, za_id
    add x9, \base_aos, \tile_off
    add x10, x9, \s1
    add x11, x9, \s2
    add x14, x9, \s3
    ldr z0, [x9]
    ldr z1, [x10]
    ldr z2, [x11]
    ldr z3, [x14]
    add x9, x9, \s4
    add x10, x9, \s1
    add x11, x9, \s2
    add x14, x9, \s3
    ldr z4, [x9]
    ldr z5, [x10]
    ldr z6, [x11]
    ldr z7, [x14]
    mova za\za_id\()h.d[w12, 0:3], {z0.d-z3.d}
    mova za\za_id\()h.d[w13, 0:3], {z4.d-z7.d}
.endm

// Double-buffered Mapping-A REDC helper macros (overlap DRAIN_A with UMOPA on za0..3 / za4..7!)
.macro UMOPA_BANK0 t_ptr, m_ptr
    ldr z29, [\t_ptr]
    add \t_ptr, \t_ptr, #64
    ldr z0, [\m_ptr, #0, mul vl]
    ldr z1, [\m_ptr, #2, mul vl]
    ldr z2, [\m_ptr, #4, mul vl]
    ldr z3, [\m_ptr, #6, mul vl]
    umopa za0.d, p2/m, p2/m, z29.h, z0.h
    umopa za1.d, p2/m, p2/m, z29.h, z1.h
    umopa za2.d, p2/m, p2/m, z29.h, z2.h
    umopa za3.d, p2/m, p2/m, z29.h, z3.h
    sub \m_ptr, \m_ptr, #64
.endm

.macro UMOPA_BANK4 t_ptr, m_ptr
    ldr z29, [\t_ptr]
    add \t_ptr, \t_ptr, #64
    ldr z0, [\m_ptr, #0, mul vl]
    ldr z1, [\m_ptr, #2, mul vl]
    ldr z2, [\m_ptr, #4, mul vl]
    ldr z3, [\m_ptr, #6, mul vl]
    umopa za4.d, p2/m, p2/m, z29.h, z0.h
    umopa za5.d, p2/m, p2/m, z29.h, z1.h
    umopa za6.d, p2/m, p2/m, z29.h, z2.h
    umopa za7.d, p2/m, p2/m, z29.h, z3.h
    sub \m_ptr, \m_ptr, #64
.endm

.macro DRAIN_Q_DB tile_id, q_reg, off0, off1
    mova {z8.d-z11.d}, za\tile_id\()v.d[w12, 0:3]
    mova {z12.d-z15.d}, za\tile_id\()v.d[w13, 0:3]
    lsl z9.d, z9.d, #16
    lsl z11.d, z11.d, #16
    lsl z13.d, z13.d, #16
    lsl z15.d, z15.d, #16
    add z8.d, z8.d, z9.d
    add z10.d, z10.d, z11.d
    add z12.d, z12.d, z13.d
    add z14.d, z14.d, z15.d
    add z8.d, z8.d, z20.d
    lsr z9.d, z8.d, #32
    and z8.d, z8.d, z27.d
    add z10.d, z10.d, z9.d
    lsr z20.d, z10.d, #32
    lsl z10.d, z10.d, #32
    orr z8.d, z8.d, z10.d
    str z8, [\q_reg, #\off0, mul vl]
    add z12.d, z12.d, z20.d
    lsr z13.d, z12.d, #32
    and z12.d, z12.d, z27.d
    add z14.d, z14.d, z13.d
    lsr z20.d, z14.d, #32
    lsl z14.d, z14.d, #32
    orr z12.d, z12.d, z14.d
    str z12, [\q_reg, #\off1, mul vl]
.endm

.macro DRAIN_Q_OV_B4 prev_t, q_reg, off0, off1, t_ptr, m_ptr
    mova {z8.d-z11.d}, za\prev_t\()v.d[w12, 0:3]
    UMOPA_BANK4 \t_ptr, \m_ptr
    mova {z12.d-z15.d}, za\prev_t\()v.d[w13, 0:3]
    lsl z9.d, z9.d, #16
    lsl z11.d, z11.d, #16
    lsl z13.d, z13.d, #16
    lsl z15.d, z15.d, #16
    UMOPA_BANK4 \t_ptr, \m_ptr
    add z8.d, z8.d, z9.d
    add z10.d, z10.d, z11.d
    add z12.d, z12.d, z13.d
    add z14.d, z14.d, z15.d
    add z8.d, z8.d, z20.d
    lsr z9.d, z8.d, #32
    UMOPA_BANK4 \t_ptr, \m_ptr
    and z8.d, z8.d, z27.d
    add z10.d, z10.d, z9.d
    lsr z20.d, z10.d, #32
    lsl z10.d, z10.d, #32
    orr z8.d, z8.d, z10.d
    str z8, [\q_reg, #\off0, mul vl]
    add z12.d, z12.d, z20.d
    lsr z13.d, z12.d, #32
    UMOPA_BANK4 \t_ptr, \m_ptr
    and z12.d, z12.d, z27.d
    add z14.d, z14.d, z13.d
    lsr z20.d, z14.d, #32
    lsl z14.d, z14.d, #32
    orr z12.d, z12.d, z14.d
    str z12, [\q_reg, #\off1, mul vl]
.endm

.macro DRAIN_Q_OV_B0 prev_t, q_reg, off0, off1, t_ptr, m_ptr
    mova {z8.d-z11.d}, za\prev_t\()v.d[w12, 0:3]
    UMOPA_BANK0 \t_ptr, \m_ptr
    mova {z12.d-z15.d}, za\prev_t\()v.d[w13, 0:3]
    lsl z9.d, z9.d, #16
    lsl z11.d, z11.d, #16
    lsl z13.d, z13.d, #16
    lsl z15.d, z15.d, #16
    UMOPA_BANK0 \t_ptr, \m_ptr
    add z8.d, z8.d, z9.d
    add z10.d, z10.d, z11.d
    add z12.d, z12.d, z13.d
    add z14.d, z14.d, z15.d
    add z8.d, z8.d, z20.d
    lsr z9.d, z8.d, #32
    UMOPA_BANK0 \t_ptr, \m_ptr
    and z8.d, z8.d, z27.d
    add z10.d, z10.d, z9.d
    lsr z20.d, z10.d, #32
    lsl z10.d, z10.d, #32
    orr z8.d, z8.d, z10.d
    str z8, [\q_reg, #\off0, mul vl]
    add z12.d, z12.d, z20.d
    lsr z13.d, z12.d, #32
    UMOPA_BANK0 \t_ptr, \m_ptr
    and z12.d, z12.d, z27.d
    add z14.d, z14.d, z13.d
    lsr z20.d, z14.d, #32
    lsl z14.d, z14.d, #32
    orr z12.d, z12.d, z14.d
    str z12, [\q_reg, #\off1, mul vl]
.endm

.macro DRAIN_HI_DB tile_id, t_reg, out_reg, t_off0, t_off1, o_off0, o_off1
    mova {z8.d-z11.d}, za\tile_id\()v.d[w12, 0:3]
    mova {z12.d-z15.d}, za\tile_id\()v.d[w13, 0:3]
    ldr z16, [\t_reg, #\t_off0, mul vl]
    ldr z17, [\t_reg, #\t_off1, mul vl]
    and z18.d, z16.d, z27.d
    lsr z16.d, z16.d, #32
    and z19.d, z17.d, z27.d
    lsr z17.d, z17.d, #32
    lsl z9.d, z9.d, #16
    lsl z11.d, z11.d, #16
    lsl z13.d, z13.d, #16
    lsl z15.d, z15.d, #16
    add z8.d, z8.d, z18.d
    add z10.d, z10.d, z16.d
    add z12.d, z12.d, z19.d
    add z14.d, z14.d, z17.d
    add z8.d, z8.d, z9.d
    add z10.d, z10.d, z11.d
    add z12.d, z12.d, z13.d
    add z14.d, z14.d, z15.d
    add z8.d, z8.d, z20.d
    lsr z9.d, z8.d, #32
    and z8.d, z8.d, z27.d
    add z10.d, z10.d, z9.d
    lsr z20.d, z10.d, #32
    lsl z10.d, z10.d, #32
    orr z8.d, z8.d, z10.d
    str z8, [\out_reg, #\o_off0, mul vl]
    add z12.d, z12.d, z20.d
    lsr z13.d, z12.d, #32
    and z12.d, z12.d, z27.d
    add z14.d, z14.d, z13.d
    lsr z20.d, z14.d, #32
    lsl z14.d, z14.d, #32
    orr z12.d, z12.d, z14.d
    str z12, [\out_reg, #\o_off1, mul vl]
.endm

.macro DRAIN_HI_OV_B4 prev_t, t_reg, out_reg, t0, t1, o0, o1, q_ptr, m_ptr
    mova {z8.d-z11.d}, za\prev_t\()v.d[w12, 0:3]
    ldr z16, [\t_reg, #\t0, mul vl]
    ldr z17, [\t_reg, #\t1, mul vl]
    UMOPA_BANK4 \q_ptr, \m_ptr
    mova {z12.d-z15.d}, za\prev_t\()v.d[w13, 0:3]
    and z18.d, z16.d, z27.d
    lsr z16.d, z16.d, #32
    and z19.d, z17.d, z27.d
    lsr z17.d, z17.d, #32
    lsl z9.d, z9.d, #16
    lsl z11.d, z11.d, #16
    UMOPA_BANK4 \q_ptr, \m_ptr
    lsl z13.d, z13.d, #16
    lsl z15.d, z15.d, #16
    add z8.d, z8.d, z18.d
    add z10.d, z10.d, z16.d
    add z12.d, z12.d, z19.d
    add z14.d, z14.d, z17.d
    add z8.d, z8.d, z9.d
    add z10.d, z10.d, z11.d
    UMOPA_BANK4 \q_ptr, \m_ptr
    add z12.d, z12.d, z13.d
    add z14.d, z14.d, z15.d
    add z8.d, z8.d, z20.d
    lsr z9.d, z8.d, #32
    and z8.d, z8.d, z27.d
    add z10.d, z10.d, z9.d
    lsr z20.d, z10.d, #32
    lsl z10.d, z10.d, #32
    orr z8.d, z8.d, z10.d
    str z8, [\out_reg, #\o0, mul vl]
    UMOPA_BANK4 \q_ptr, \m_ptr
    add z12.d, z12.d, z20.d
    lsr z13.d, z12.d, #32
    and z12.d, z12.d, z27.d
    add z14.d, z14.d, z13.d
    lsr z20.d, z14.d, #32
    lsl z14.d, z14.d, #32
    orr z12.d, z12.d, z14.d
    str z12, [\out_reg, #\o1, mul vl]
.endm

.macro DRAIN_HI_OV_B0 prev_t, t_reg, out_reg, t0, t1, o0, o1, q_ptr, m_ptr
    mova {z8.d-z11.d}, za\prev_t\()v.d[w12, 0:3]
    ldr z16, [\t_reg, #\t0, mul vl]
    ldr z17, [\t_reg, #\t1, mul vl]
    UMOPA_BANK0 \q_ptr, \m_ptr
    mova {z12.d-z15.d}, za\prev_t\()v.d[w13, 0:3]
    and z18.d, z16.d, z27.d
    lsr z16.d, z16.d, #32
    and z19.d, z17.d, z27.d
    lsr z17.d, z17.d, #32
    lsl z9.d, z9.d, #16
    lsl z11.d, z11.d, #16
    UMOPA_BANK0 \q_ptr, \m_ptr
    lsl z13.d, z13.d, #16
    lsl z15.d, z15.d, #16
    add z8.d, z8.d, z18.d
    add z10.d, z10.d, z16.d
    add z12.d, z12.d, z19.d
    add z14.d, z14.d, z17.d
    add z8.d, z8.d, z9.d
    add z10.d, z10.d, z11.d
    UMOPA_BANK0 \q_ptr, \m_ptr
    add z12.d, z12.d, z13.d
    add z14.d, z14.d, z15.d
    add z8.d, z8.d, z20.d
    lsr z9.d, z8.d, #32
    and z8.d, z8.d, z27.d
    add z10.d, z10.d, z9.d
    lsr z20.d, z10.d, #32
    lsl z10.d, z10.d, #32
    orr z8.d, z8.d, z10.d
    str z8, [\out_reg, #\o0, mul vl]
    UMOPA_BANK0 \q_ptr, \m_ptr
    add z12.d, z12.d, z20.d
    lsr z13.d, z12.d, #32
    and z12.d, z12.d, z27.d
    add z14.d, z14.d, z13.d
    lsr z20.d, z14.d, #32
    lsl z14.d, z14.d, #32
    orr z12.d, z12.d, z14.d
    str z12, [\out_reg, #\o1, mul vl]
.endm

// =========================================================================
// Internal Sub 1: .Lin_mul_b_raw
//   Computes raw (L_out, C_out) for 1 stream A * B (kp multiple of 4, kp >= 8).
//   Uses complementary 4+4 tile pairing (8 tiles active!) when n_tiles >= 8 && n_tiles % 4 == 0!
//   Inputs: x0 = L_out, x1 = C_out, x2 = a_pad, x3 = b_pad, x19 = ctx
//   Preserves: x19..x28, z24..z28, p0, p2, w12, w13. Clobbers x0..x17, z0..z23, z29..z31, za.
// =========================================================================
.p2align 4
.Lin_mul_b_raw:
    ldr x4, [x19, #CTX_KP]           // kp (multiple of 4, >= 8)
    ldr x5, [x19, #CTX_B_TOEP]       // b_toep
    lsr x6, x4, #1                   // M = kp / 2

    // Build b_toep (M + 1 vectors) 4 vectors at a time via ext + tbl
    add x9, x6, #1
    sub x10, x3, #8                  // b_pad - 8
    mov x11, x5
.L_mbr_toep4:
    cmp x9, #4
    b.lt .L_mbr_toep1
    ldr z0, [x10, #0, mul vl]
    ldr z8, [x10, #1, mul vl]
    mov z1.d, z0.d
    ext z1.b, z1.b, z8.b, #16
    mov z2.d, z0.d
    ext z2.b, z2.b, z8.b, #32
    mov z3.d, z0.d
    ext z3.b, z3.b, z8.b, #48
    tbl z4.h, {z0.h}, z28.h
    tbl z5.h, {z1.h}, z28.h
    tbl z6.h, {z2.h}, z28.h
    tbl z7.h, {z3.h}, z28.h
    str z4, [x11, #0, mul vl]
    str z5, [x11, #1, mul vl]
    str z6, [x11, #2, mul vl]
    str z7, [x11, #3, mul vl]
    add x10, x10, #64
    add x11, x11, #256
    sub x9, x9, #4
    b .L_mbr_toep4
.L_mbr_toep1:
    cbz x9, .L_mbr_toep_done
1:
    ldr z0, [x10]
    tbl z1.h, {z0.h}, z28.h
    str z1, [x11]
    add x10, x10, #16
    add x11, x11, #64
    subs x9, x9, #1
    b.ne 1b
.L_mbr_toep_done:

    lsr x7, x4, #2                   // n_tiles = kp / 4 (>= 2)
    // Check if n_tiles >= 8 && (n_tiles & 3) == 0 -> complementary 4+4 pairing!
    cmp x7, #8
    b.lt .L_mbr_seq
    tst x7, #3
    b.ne .L_mbr_seq

    // ---- Complementary 4+4 Paired 8-Tile Engine (k = 32, 48, 64, 80, 96, 128, 192, 256, 512, 1024!) ----
    // n_blocks = n_tiles / 4 (>= 2), pairs = n_blocks / 2
    lsr x8, x7, #2                   // n_blocks
    ldr x3, [x19, #CTX_SPILL_BUF]    // spill_buf (2 vecs = 128B per block)
    mov x9, #0                       // bL = 0
    sub x10, x8, #1                  // bH = n_blocks - 1

.L_mbr_pair_loop:
    cmp x9, x10
    b.ge .L_mbr_pair_mid

    zero {za}
    // count = 16 * bL + 16
    lsl x11, x9, #4
    add x11, x11, #16                // count
    // D_L = 4 * bL, j_lo_L = 0 -> b_ptrL = b_toep, a_ptrL = a_pad + 64 * D_L = a_pad + 256 * bL
    mov x14, x5                      // b_ptrL
    add x15, x2, x9, lsl #8          // a_ptrL
    // D_H = 4 * bH, j_lo_H = M - 16 * bL - 15 = M - count + 1
    sub x16, x6, x11
    add x16, x16, #1                 // j_lo_H
    add x17, x5, x16, lsl #6         // b_ptrH = b_toep + 64 * j_lo_H
    // a_ptrH = a_pad + 8 * (8*D_H - 2*j_lo_H) = a_pad + 256*bH - 16*j_lo_H
    add x4, x2, x10, lsl #8
    sub x4, x4, x16, lsl #4          // a_ptrH

.L_mbr_p8_jloop:
    ldr z29, [x14]
    add x14, x14, #64
    ldr z0, [x15, #0, mul vl]
    ldr z1, [x15, #1, mul vl]
    ldr z2, [x15, #2, mul vl]
    ldr z3, [x15, #3, mul vl]
    umopa za0.d, p2/m, p2/m, z0.h, z29.h
    umopa za1.d, p2/m, p2/m, z1.h, z29.h
    umopa za2.d, p2/m, p2/m, z2.h, z29.h
    umopa za3.d, p2/m, p2/m, z3.h, z29.h
    ldr z30, [x17]
    add x17, x17, #64
    ldr z4, [x4, #0, mul vl]
    ldr z5, [x4, #1, mul vl]
    ldr z6, [x4, #2, mul vl]
    ldr z7, [x4, #3, mul vl]
    umopa za4.d, p2/m, p2/m, z4.h, z30.h
    umopa za5.d, p2/m, p2/m, z5.h, z30.h
    umopa za6.d, p2/m, p2/m, z6.h, z30.h
    umopa za7.d, p2/m, p2/m, z7.h, z30.h
    sub x15, x15, #16
    sub x4, x4, #16
    subs x11, x11, #1
    b.ne .L_mbr_p8_jloop

    // Collapse D_L (za0..za3) with initial zero spill -> write L_out[D_L..D_L+3], C_out[D_L..D_L+3]
    dup z16.d, #0
    dup z17.d, #0
    dup z18.d, #0
    dup z19.d, #0
    add x14, x0, x9, lsl #8          // &L_out[4 * bL]
    add x15, x1, x9, lsl #8          // &C_out[4 * bL]
    COLLAPSE_RAW_STORE 0, x14, x15, 0
    COLLAPSE_RAW_STORE 1, x14, x15, 1
    COLLAPSE_RAW_STORE 2, x14, x15, 2
    COLLAPSE_RAW_STORE 3, x14, x15, 3
    // Save end-of-block spill into spill_buf[bL + 1] (offset (bL+1)*128)
    add x16, x9, #1
    add x16, x3, x16, lsl #7
    PACK_BLOCK_SPILL x16

    // Collapse D_H (za4..za7) with initial zero spill -> write L_out[D_H..D_H+3], C_out[D_H..D_H+3]
    dup z16.d, #0
    dup z17.d, #0
    dup z18.d, #0
    dup z19.d, #0
    add x14, x0, x10, lsl #8         // &L_out[4 * bH]
    add x15, x1, x10, lsl #8         // &C_out[4 * bH]
    COLLAPSE_RAW_STORE 4, x14, x15, 0
    COLLAPSE_RAW_STORE 5, x14, x15, 1
    COLLAPSE_RAW_STORE 6, x14, x15, 2
    COLLAPSE_RAW_STORE 7, x14, x15, 3
    // Save end-of-block spill into spill_buf[bH + 1] if bH + 1 < n_blocks
    add x16, x10, #1
    cmp x16, x8
    b.ge 1f
    add x16, x3, x16, lsl #7
    PACK_BLOCK_SPILL x16
1:
    add x9, x9, #1
    sub x10, x10, #1
    b .L_mbr_pair_loop

.L_mbr_pair_mid:
    // If n_blocks is odd (e.g. k=48 -> bL == bH == 1), process middle 4-tile block!
    cmp x9, x10
    b.ne .L_mbr_fix_spills

    zero {za0.d, za1.d, za2.d, za3.d}
    add x11, x6, #1                  // count = M + 1 (j = 0 .. M)
    mov x14, x5                      // b_toep[0]
    add x15, x2, x9, lsl #8          // a_pad + 256 * bM
1:
    ldr z29, [x14]
    add x14, x14, #64
    ldr z0, [x15, #0, mul vl]
    ldr z1, [x15, #1, mul vl]
    ldr z2, [x15, #2, mul vl]
    ldr z3, [x15, #3, mul vl]
    umopa za0.d, p2/m, p2/m, z0.h, z29.h
    umopa za1.d, p2/m, p2/m, z1.h, z29.h
    umopa za2.d, p2/m, p2/m, z2.h, z29.h
    umopa za3.d, p2/m, p2/m, z3.h, z29.h
    sub x15, x15, #16
    subs x11, x11, #1
    b.ne 1b

    dup z16.d, #0
    dup z17.d, #0
    dup z18.d, #0
    dup z19.d, #0
    add x14, x0, x9, lsl #8
    add x15, x1, x9, lsl #8
    COLLAPSE_RAW_STORE 0, x14, x15, 0
    COLLAPSE_RAW_STORE 1, x14, x15, 1
    COLLAPSE_RAW_STORE 2, x14, x15, 2
    COLLAPSE_RAW_STORE 3, x14, x15, 3
    add x16, x9, #1
    add x16, x3, x16, lsl #7
    PACK_BLOCK_SPILL x16

.L_mbr_fix_spills:
    // Apply block-boundary spills for b = 1 .. n_blocks - 1
    mov x9, #1
1:
    cmp x9, x8
    b.ge 2f
    add x14, x0, x9, lsl #8          // &L_out[4 * b]
    add x15, x1, x9, lsl #8          // &C_out[4 * b]
    add x16, x3, x9, lsl #7          // &spill_buf[b]
    ldr z0, [x14]
    ldr z1, [x15]
    ldr z2, [x16, #0, mul vl]        // slo (only lane 0 nonzero!)
    ldr z3, [x16, #1, mul vl]        // shi (only lane 0 nonzero!)
    add z4.d, z0.d, z2.d
    cmplo p1.d, p0/z, z4.d, z0.d
    sel z5.d, p1, z26.d, z24.d
    add z1.d, z1.d, z3.d
    add z1.d, z1.d, z5.d
    str z4, [x14]
    str z1, [x15]
    add x9, x9, #1
    b 1b
2:
    ret

    // ---- Sequential 4-tile / rem(1..3) Engine (for n_tiles < 8 or n_tiles % 4 != 0: k=8,12,16,20,24,28,36,...) ----
.L_mbr_seq:
    dup z16.d, #0
    dup z17.d, #0
    dup z18.d, #0
    dup z19.d, #0
    mov x8, #0                       // D_base = 0
    mov x9, x0                       // cur_L
    mov x10, x1                      // cur_C

.L_mbr_seq4:
    sub x11, x7, x8
    cmp x11, #4
    b.lt .L_mbr_seq_rem
    zero {za0.d, za1.d, za2.d, za3.d}
    lsl x14, x8, #2
    sub x14, x14, x6
    add x14, x14, #1
    cmp x14, #0
    csel x14, xzr, x14, lt           // j_lo
    lsl x15, x8, #2
    add x15, x15, #15
    cmp x15, x6
    csel x15, x6, x15, gt            // j_hi
    sub x16, x15, x14
    add x16, x16, #1                 // count
    add x17, x5, x14, lsl #6         // b_ptr
    lsl x4, x8, #3
    sub x4, x4, x14, lsl #1
    add x4, x2, x4, lsl #3           // a_ptr
1:
    ldr z29, [x17]
    add x17, x17, #64
    ldr z0, [x4, #0, mul vl]
    ldr z1, [x4, #1, mul vl]
    ldr z2, [x4, #2, mul vl]
    ldr z3, [x4, #3, mul vl]
    umopa za0.d, p2/m, p2/m, z0.h, z29.h
    umopa za1.d, p2/m, p2/m, z1.h, z29.h
    umopa za2.d, p2/m, p2/m, z2.h, z29.h
    umopa za3.d, p2/m, p2/m, z3.h, z29.h
    sub x4, x4, #16
    subs x16, x16, #1
    b.ne 1b

    COLLAPSE_RAW_STORE 0, x9, x10, 0
    COLLAPSE_RAW_STORE 1, x9, x10, 1
    COLLAPSE_RAW_STORE 2, x9, x10, 2
    COLLAPSE_RAW_STORE 3, x9, x10, 3
    add x9, x9, #256
    add x10, x10, #256
    add x8, x8, #4
    b .L_mbr_seq4

.L_mbr_seq_rem:
    cbz x11, .L_mbr_seq_done
    zero {za0.d, za1.d, za2.d}
    lsl x14, x8, #2
    sub x14, x14, x6
    add x14, x14, #1
    cmp x14, #0
    csel x14, xzr, x14, lt
    sub x16, x6, x14
    add x16, x16, #1                 // j_hi = M (since remaining tiles reach n_tiles - 1!)
    add x17, x5, x14, lsl #6
    lsl x4, x8, #3
    sub x4, x4, x14, lsl #1
    add x4, x2, x4, lsl #3
    cmp x11, #2
    b.lt .L_mbr_sr1
    b.eq .L_mbr_sr2
    // 3 tiles (e.g., k = 12!)
1:
    ldr z29, [x17]
    add x17, x17, #64
    ldr z0, [x4, #0, mul vl]
    ldr z1, [x4, #1, mul vl]
    ldr z2, [x4, #2, mul vl]
    umopa za0.d, p2/m, p2/m, z0.h, z29.h
    umopa za1.d, p2/m, p2/m, z1.h, z29.h
    umopa za2.d, p2/m, p2/m, z2.h, z29.h
    sub x4, x4, #16
    subs x16, x16, #1
    b.ne 1b
    COLLAPSE_RAW_STORE 0, x9, x10, 0
    COLLAPSE_RAW_STORE 1, x9, x10, 1
    COLLAPSE_RAW_STORE 2, x9, x10, 2
    ret
.L_mbr_sr2:
1:
    ldr z29, [x17]
    add x17, x17, #64
    ldr z0, [x4, #0, mul vl]
    ldr z1, [x4, #1, mul vl]
    umopa za0.d, p2/m, p2/m, z0.h, z29.h
    umopa za1.d, p2/m, p2/m, z1.h, z29.h
    sub x4, x4, #16
    subs x16, x16, #1
    b.ne 1b
    COLLAPSE_RAW_STORE 0, x9, x10, 0
    COLLAPSE_RAW_STORE 1, x9, x10, 1
    ret
.L_mbr_sr1:
1:
    ldr z29, [x17]
    add x17, x17, #64
    ldr z0, [x4, #0, mul vl]
    umopa za0.d, p2/m, p2/m, z0.h, z29.h
    sub x4, x4, #16
    subs x16, x16, #1
    b.ne 1b
    COLLAPSE_RAW_STORE 0, x9, x10, 0
.L_mbr_seq_done:
    ret

// =========================================================================
// Internal Sub 2: .Lin_lc_to_tsoa
//   Transposes 8 streams of (L_aos, C_aos) -> T_soa (2*kp vecs) with exact SoA carry prop!
//   - When kp >= 16 && kp % 16 == 0: 4-chunk ILP bitwise (bic+lsr63) (~2.05x faster!)
//   - Otherwise (kp = 8, 12, 24, ...): fast 1-chunk bitwise (bic+lsr63) (~1.6x faster!)
//   Inputs: x19 = ctx. Clobbers x0..x17, z0..z23, z29..z31, za0..za7.
// =========================================================================
.p2align 4
.Lin_lc_to_tsoa:
    ldr x0, [x19, #CTX_T_SOA]
    ldr x1, [x19, #CTX_L_AOS]
    ldr x2, [x19, #CTX_C_AOS]
    ldr x3, [x19, #CTX_LC_STRIDE]
    ldr x4, [x19, #CTX_KP]
    lsl x5, x3, #1                   // 2 * stride
    add x6, x5, x3                   // 3 * stride
    lsl x7, x3, #2                   // 4 * stride

    cmp x4, #16
    b.lt .L_lct_1ch
    tst x4, #15
    b.ne .L_lct_1ch

    // ---- Fast 4-Chunk ILP Bitwise Carry Prop (kp mult of 16, >= 16) ----
    stp x20, x21, [sp, #-64]!
    stp x22, x23, [sp, #16]
    stp x24, x25, [sp, #32]
    stp x26, x27, [sp, #48]

    mov x20, x1                      // L_aos
    mov x21, x2                      // C_aos
    mov x22, x3                      // lc_stride
    mov x23, x4                      // kp
    mov x25, x5                      // 2*s
    mov x26, x6                      // 3*s
    mov x27, x7                      // 4*s
    lsr x24, x23, #4                 // chunk_tiles = kp / 16 (>= 1)
    lsl x8, x24, #9                  // chunk_bytes_t = 512 * chunk_tiles
    mov x4, x0                       // T chunk 0
    add x5, x4, x8                   // T chunk 1
    add x6, x5, x8                   // T chunk 2
    add x7, x6, x8                   // T chunk 3

    dup z20.d, #0
    dup z21.d, #0
    dup z22.d, #0
    dup z23.d, #0
    dup z16.d, #-1                   // all1_1_tail
    dup z17.d, #-1                   // all1_2_tail
    mov x15, #0                      // t = 0 .. chunk_tiles - 1
    lsl x16, x24, #6                 // chunk_bytes_lc = 64 * chunk_tiles

.L_lct4_tile:
    lsl x17, x15, #6
    TRANSPOSE_TILE_8 x20, x17, x22, x25, x26, x27, 0
    TRANSPOSE_TILE_8 x21, x17, x22, x25, x26, x27, 4
    add x17, x17, x16
    TRANSPOSE_TILE_8 x20, x17, x22, x25, x26, x27, 1
    TRANSPOSE_TILE_8 x21, x17, x22, x25, x26, x27, 5
    add x17, x17, x16
    TRANSPOSE_TILE_8 x20, x17, x22, x25, x26, x27, 2
    TRANSPOSE_TILE_8 x21, x17, x22, x25, x26, x27, 6
    add x17, x17, x16
    TRANSPOSE_TILE_8 x20, x17, x22, x25, x26, x27, 3
    TRANSPOSE_TILE_8 x21, x17, x22, x25, x26, x27, 7

    mov w14, #0
.L_lct4_m:
    mova z0.d, p0/m, za0v.d[w14, 0]
    mova z1.d, p0/m, za1v.d[w14, 0]
    mova z2.d, p0/m, za2v.d[w14, 0]
    mova z3.d, p0/m, za3v.d[w14, 0]
    mova z4.d, p0/m, za4v.d[w14, 0]
    mova z5.d, p0/m, za5v.d[w14, 0]
    mova z6.d, p0/m, za6v.d[w14, 0]
    mova z7.d, p0/m, za7v.d[w14, 0]

    add z8.d, z0.d, z20.d
    add z9.d, z1.d, z21.d
    add z10.d, z2.d, z22.d
    add z11.d, z3.d, z23.d
    bic z12.d, z0.d, z8.d
    bic z13.d, z1.d, z9.d
    bic z14.d, z2.d, z10.d
    bic z15.d, z3.d, z11.d
    lsr z12.d, z12.d, #63
    lsr z13.d, z13.d, #63
    lsr z14.d, z14.d, #63
    lsr z15.d, z15.d, #63
    add z20.d, z4.d, z12.d
    add z21.d, z5.d, z13.d
    add z22.d, z6.d, z14.d
    add z23.d, z7.d, z15.d

    orr x9, x15, x14
    cbz x9, 1f
    and z16.d, z16.d, z9.d
    and z17.d, z17.d, z10.d
1:
    str z8, [x4]
    str z9, [x5]
    str z10, [x6]
    str z11, [x7]
    add x4, x4, #64
    add x5, x5, #64
    add x6, x6, #64
    add x7, x7, #64
    add w14, w14, #1
    cmp w14, #8
    b.lt .L_lct4_m

    add x15, x15, #1
    cmp x15, x24
    b.lt .L_lct4_tile

    // Boundary carries: x4 = &T[chunk1], x5 = &T[chunk2], x6 = &T[chunk3]
    ldr z0, [x4]
    add z1.d, z0.d, z20.d
    str z1, [x4]
    bic z20.d, z0.d, z1.d
    lsr z20.d, z20.d, #63
    cmpeq p1.d, p0/z, z16.d, #-1
    sel z2.d, p1, z20.d, z24.d
    add z21.d, z21.d, z2.d

    ldr z0, [x5]
    add z1.d, z0.d, z21.d
    str z1, [x5]
    bic z21.d, z0.d, z1.d
    lsr z21.d, z21.d, #63
    cmpeq p1.d, p0/z, z17.d, #-1
    sel z2.d, p1, z21.d, z24.d
    add z22.d, z22.d, z2.d

    ldr z0, [x6]
    add z1.d, z0.d, z22.d
    str z1, [x6]
    bic z22.d, z0.d, z1.d
    lsr z22.d, z22.d, #63

    add x4, x4, #64
    add x5, x5, #64
    add x6, x6, #64
    lsr x9, x23, #1
    sub x9, x9, #1
.L_lct4_p2:
    ldr z0, [x4]
    ldr z1, [x5]
    ldr z2, [x6]
    add z3.d, z0.d, z20.d
    add z4.d, z1.d, z21.d
    add z5.d, z2.d, z22.d
    bic z20.d, z0.d, z3.d
    bic z21.d, z1.d, z4.d
    bic z22.d, z2.d, z5.d
    lsr z20.d, z20.d, #63
    lsr z21.d, z21.d, #63
    lsr z22.d, z22.d, #63
    str z3, [x4]
    str z4, [x5]
    str z5, [x6]
    add x4, x4, #64
    add x5, x5, #64
    add x6, x6, #64
    subs x9, x9, #1
    b.ne .L_lct4_p2

    ldp x26, x27, [sp, #48]
    ldp x24, x25, [sp, #32]
    ldp x22, x23, [sp, #16]
    ldp x20, x21, [sp], #64
    ret

.L_lct_1ch:
    lsr x4, x4, #2                   // n_tiles = kp / 4
    dup z31.d, #0
    mov x8, #0

.L_lct_loop:
    add x9, x1, x8
    add x10, x9, x3
    add x11, x9, x5
    add x14, x9, x6
    ldr z0, [x9]
    ldr z1, [x10]
    ldr z2, [x11]
    ldr z3, [x14]
    add x9, x9, x7
    add x10, x9, x3
    add x11, x9, x5
    add x14, x9, x6
    ldr z4, [x9]
    ldr z5, [x10]
    ldr z6, [x11]
    ldr z7, [x14]
    mova za0h.d[w12, 0:3], {z0.d-z3.d}
    mova za0h.d[w13, 0:3], {z4.d-z7.d}

    add x9, x2, x8
    add x10, x9, x3
    add x11, x9, x5
    add x14, x9, x6
    ldr z0, [x9]
    ldr z1, [x10]
    ldr z2, [x11]
    ldr z3, [x14]
    add x9, x9, x7
    add x10, x9, x3
    add x11, x9, x5
    add x14, x9, x6
    ldr z4, [x9]
    ldr z5, [x10]
    ldr z6, [x11]
    ldr z7, [x14]
    mova za1h.d[w12, 0:3], {z0.d-z3.d}
    mova za1h.d[w13, 0:3], {z4.d-z7.d}

    mova {z0.d-z3.d}, za0v.d[w12, 0:3]
    mova {z4.d-z7.d}, za1v.d[w12, 0:3]
    SOA_PROP_STORE z0, z4, x0, 0
    SOA_PROP_STORE z1, z5, x0, 1
    SOA_PROP_STORE z2, z6, x0, 2
    SOA_PROP_STORE z3, z7, x0, 3

    mova {z0.d-z3.d}, za0v.d[w13, 0:3]
    mova {z4.d-z7.d}, za1v.d[w13, 0:3]
    SOA_PROP_STORE z0, z4, x0, 4
    SOA_PROP_STORE z1, z5, x0, 5
    SOA_PROP_STORE z2, z6, x0, 6
    SOA_PROP_STORE z3, z7, x0, 7

    add x0, x0, #512
    add x8, x8, #64
    subs x4, x4, #1
    b.ne .L_lct_loop
    ret

// =========================================================================
// Internal Sub 3: .Lin_soa_to_aos
//   Transposes `x0 = src_soa` (kp vecs) -> `x1 = dst_aos` (8 streams, stride aos_stride).
//   Handles ANY kp multiple of 4 (kp >= 8). Only writes active streams 0..n_streams-1
//   (inactive streams are left zeroed).
//   Inputs: x0 = src_soa, x1 = dst_aos, x19 = ctx.
// =========================================================================
.p2align 4
.Lin_soa_to_aos:
    ldr x2, [x19, #CTX_KP]
    ldr x3, [x19, #CTX_AOS_STRIDE]
    lsl x4, x3, #1                   // 2*s
    add x5, x4, x3                   // 3*s
    lsl x6, x3, #2                   // 4*s
    mov x7, #0                       // limb_off = 0 (bytes = limb_idx * 8)

.L_sta_loop8:
    cmp x2, #8
    b.lt .L_sta_rem4
    ldr z0, [x0, #0, mul vl]
    ldr z1, [x0, #1, mul vl]
    ldr z2, [x0, #2, mul vl]
    ldr z3, [x0, #3, mul vl]
    ldr z4, [x0, #4, mul vl]
    ldr z5, [x0, #5, mul vl]
    ldr z6, [x0, #6, mul vl]
    ldr z7, [x0, #7, mul vl]
    mova za0v.d[w12, 0:3], {z0.d-z3.d}
    mova za0v.d[w13, 0:3], {z4.d-z7.d}
    mova {z0.d-z3.d}, za0h.d[w12, 0:3]
    mova {z4.d-z7.d}, za0h.d[w13, 0:3]
    add x9, x1, x7
    add x10, x9, x3
    add x11, x9, x4
    add x14, x9, x5
    str z0, [x9]
    str z1, [x10]
    str z2, [x11]
    str z3, [x14]
    add x9, x9, x6
    add x10, x9, x3
    add x11, x9, x4
    add x14, x9, x5
    str z4, [x9]
    str z5, [x10]
    str z6, [x11]
    str z7, [x14]
    add x0, x0, #512
    add x7, x7, #64
    sub x2, x2, #8
    b .L_sta_loop8

.L_sta_rem4:
    cbz x2, .L_sta_done
    // Trailing 4 limbs (kp % 8 == 4): pad top 4 limbs with zeros (which match the AoS post-zero-pad!)
    ldr z0, [x0, #0, mul vl]
    ldr z1, [x0, #1, mul vl]
    ldr z2, [x0, #2, mul vl]
    ldr z3, [x0, #3, mul vl]
    mov z4.d, z24.d
    mov z5.d, z24.d
    mov z6.d, z24.d
    mov z7.d, z24.d
    mova za0v.d[w12, 0:3], {z0.d-z3.d}
    mova za0v.d[w13, 0:3], {z4.d-z7.d}
    mova {z0.d-z3.d}, za0h.d[w12, 0:3]
    mova {z4.d-z7.d}, za0h.d[w13, 0:3]
    add x9, x1, x7
    add x10, x9, x3
    add x11, x9, x4
    add x14, x9, x5
    str z0, [x9]
    str z1, [x10]
    str z2, [x11]
    str z3, [x14]
    add x9, x9, x6
    add x10, x9, x3
    add x11, x9, x4
    add x14, x9, x5
    str z4, [x9]
    str z5, [x10]
    str z6, [x11]
    str z7, [x14]
.L_sta_done:
    ret

// =========================================================================
// Internal Sub 4: .Lin_redc_a8_short
//   Exact Short-Product Mapping-A 8-stream REDC for ANY kp multiple of 4 (>= 8)!
//   Reduces ctx->t_soa (2*kp vecs) -> `x0 = dst_soa` (kp vecs), returning carry vec in z20!
//   Inputs: x0 = dst_soa, x19 = ctx. Output: z20 = carry (0 or 1 per stream).
// =========================================================================
.p2align 4
.Lin_redc_a8_short:
    ldr x1, [x19, #CTX_T_SOA]        // t_soa
    ldr x2, [x19, #CTX_Q_SOA]        // q_soa
    ldr x3, [x19, #CTX_MINV_TOEP4]   // minv_toep4 (p=0)
    ldr x4, [x19, #CTX_M_TOEP4]      // m_toep4 (p=0)
    ldr x5, [x19, #CTX_KP]           // kp (multiple of 4, >= 8)

    // Dispatch to double-buffered RedcA8 (13%-18% faster!) whenever kp >= 16 && kp % 8 == 0!
    cmp x5, #16
    b.lt .L_ra_simple
    tst x5, #7
    b.eq .L_ra_db

.L_ra_simple:
    // ---- Phase 1: Q_soa = (T_lo * M_inv) mod B^kp ----
    dup z20.d, #0
    lsr x6, x5, #1                   // half_tiles = kp / 2 (even, >= 4)
    mov x7, #0                       // b_base = 0
    mov x15, x2                      // q_cur

.L_ra_p1_chunk:
    sub x8, x6, x7
    cmp x8, #4
    b.lt .L_ra_p1_rem2
    zero {za0.d, za1.d, za2.d, za3.d}
    lsl x9, x7, #1
    add x10, x9, #7
    sub x11, x5, #1
    cmp x10, x11
    csel x10, x11, x10, gt
    add x10, x10, #1
    mov x11, x1
    add x14, x3, x9, lsl #6
1:
    ldr z29, [x11]
    add x11, x11, #64
    ldr z0, [x14, #0, mul vl]
    ldr z1, [x14, #2, mul vl]
    ldr z2, [x14, #4, mul vl]
    ldr z3, [x14, #6, mul vl]
    umopa za0.d, p2/m, p2/m, z29.h, z0.h
    umopa za1.d, p2/m, p2/m, z29.h, z1.h
    umopa za2.d, p2/m, p2/m, z29.h, z2.h
    umopa za3.d, p2/m, p2/m, z29.h, z3.h
    sub x14, x14, #64
    subs x10, x10, #1
    b.ne 1b

    DRAIN_A_Q_FAST 0, x15, 0, 1
    DRAIN_A_Q_FAST 1, x15, 2, 3
    DRAIN_A_Q_FAST 2, x15, 4, 5
    DRAIN_A_Q_FAST 3, x15, 6, 7
    add x15, x15, #512
    add x7, x7, #4
    b .L_ra_p1_chunk

.L_ra_p1_rem2:
    cbz x8, .L_ra_p2
    // 2 tiles remaining (kp % 8 == 4): b = half_tiles - 2, half_tiles - 1; i = 0 .. kp - 1!
    zero {za0.d, za1.d}
    mov x10, x5                      // count = kp
    mov x11, x1                      // t_soa[0]
    lsl x9, x7, #1
    add x14, x3, x9, lsl #6
1:
    ldr z29, [x11]
    add x11, x11, #64
    ldr z0, [x14, #0, mul vl]
    ldr z1, [x14, #2, mul vl]
    umopa za0.d, p2/m, p2/m, z29.h, z0.h
    umopa za1.d, p2/m, p2/m, z29.h, z1.h
    sub x14, x14, #64
    subs x10, x10, #1
    b.ne 1b
    DRAIN_A_Q_FAST 0, x15, 0, 1
    DRAIN_A_Q_FAST 1, x15, 2, 3

    // ---- Phase 2 (Short-Product!): b = half_tiles - 1 (boundary!) .. kp - 1 ----
.L_ra_p2:
    zero {za0.d, za1.d, za2.d, za3.d}
    mov x10, x5                      // count = kp
    mov x11, x2                      // q_soa[0]
    sub x9, x5, #2
    add x14, x4, x9, lsl #6          // m_toep4[kp - 2]
1:
    ldr z29, [x11]
    add x11, x11, #64
    ldr z0, [x14, #0, mul vl]
    ldr z1, [x14, #2, mul vl]
    ldr z2, [x14, #4, mul vl]
    ldr z3, [x14, #6, mul vl]
    umopa za0.d, p2/m, p2/m, z29.h, z0.h
    umopa za1.d, p2/m, p2/m, z29.h, z1.h
    umopa za2.d, p2/m, p2/m, z29.h, z2.h
    umopa za3.d, p2/m, p2/m, z29.h, z3.h
    sub x14, x14, #64
    subs x10, x10, #1
    b.ne 1b

    sub x9, x5, #1
    add x15, x1, x9, lsl #6          // &T_soa[kp - 1]
    mov x16, x0                      // dst_cur = dst_soa[0]

    DRAIN_A_BOUNDARY 0, x15, 0
    DRAIN_A_HI_FAST 1, x15, x16, 1, 2, 0, 1
    DRAIN_A_HI_FAST 2, x15, x16, 3, 4, 2, 3
    DRAIN_A_HI_FAST 3, x15, x16, 5, 6, 4, 5

    add x15, x15, #448
    add x16, x16, #384
    add x7, x6, #3                   // b_base = kp/2 + 3

.L_ra_p2_chunk:
    sub x8, x5, x7
    cmp x8, #4
    b.lt .L_ra_p2_tail
    zero {za0.d, za1.d, za2.d, za3.d}
    lsl x9, x7, #1
    sub x10, x9, x5                  // i_lo = 2*b_base - kp
    sub x11, x5, x10                 // count = kp - i_lo
    add x17, x2, x10, lsl #6
    add x14, x4, x5, lsl #6          // m_toep4[kp]
1:
    ldr z29, [x17]
    add x17, x17, #64
    ldr z0, [x14, #0, mul vl]
    ldr z1, [x14, #2, mul vl]
    ldr z2, [x14, #4, mul vl]
    ldr z3, [x14, #6, mul vl]
    umopa za0.d, p2/m, p2/m, z29.h, z0.h
    umopa za1.d, p2/m, p2/m, z29.h, z1.h
    umopa za2.d, p2/m, p2/m, z29.h, z2.h
    umopa za3.d, p2/m, p2/m, z29.h, z3.h
    sub x14, x14, #64
    subs x11, x11, #1
    b.ne 1b

    DRAIN_A_HI_FAST 0, x15, x16, 0, 1, 0, 1
    DRAIN_A_HI_FAST 1, x15, x16, 2, 3, 2, 3
    DRAIN_A_HI_FAST 2, x15, x16, 4, 5, 4, 5
    DRAIN_A_HI_FAST 3, x15, x16, 6, 7, 6, 7
    add x15, x15, #512
    add x16, x16, #512
    add x7, x7, #4
    b .L_ra_p2_chunk

.L_ra_p2_tail:
    // Remaining is EITHER 1 tile (kp%8==0: b=kp-1, 2 iters) OR 3 tiles (kp%8==4: b=kp-3..kp-1, 6 iters)!
    cmp x8, #3
    b.eq .L_ra_p2_last3
    // 1 tile: b = kp - 1 (i = kp-2, kp-1)
    zero {za0.d}
    sub x10, x5, #2
    add x17, x2, x10, lsl #6
    add x14, x4, x5, lsl #6
    ldr z29, [x17]
    ldr z0, [x14]
    umopa za0.d, p2/m, p2/m, z29.h, z0.h
    ldr z29, [x17, #1, mul vl]
    ldr z0, [x14, #-1, mul vl]
    umopa za0.d, p2/m, p2/m, z29.h, z0.h
    DRAIN_A_HI_FAST 0, x15, x16, 0, 1, 0, 1
    ret

.L_ra_p2_last3:
    // 3 tiles: b = kp-3, kp-2, kp-1 (i = kp-6 .. kp-1, count = 6)
    zero {za0.d, za1.d, za2.d}
    sub x10, x5, #6
    add x17, x2, x10, lsl #6
    add x14, x4, x5, lsl #6
    mov x11, #6
1:
    ldr z29, [x17]
    add x17, x17, #64
    ldr z0, [x14, #0, mul vl]
    ldr z1, [x14, #2, mul vl]
    ldr z2, [x14, #4, mul vl]
    umopa za0.d, p2/m, p2/m, z29.h, z0.h
    umopa za1.d, p2/m, p2/m, z29.h, z1.h
    umopa za2.d, p2/m, p2/m, z29.h, z2.h
    sub x14, x14, #64
    subs x11, x11, #1
    b.ne 1b
    DRAIN_A_HI_FAST 0, x15, x16, 0, 1, 0, 1
    DRAIN_A_HI_FAST 1, x15, x16, 2, 3, 2, 3
    DRAIN_A_HI_FAST 2, x15, x16, 4, 5, 4, 5
    ret

    // ---- Double-Buffered Short-Product Mapping-A REDC (kp mult of 8, >= 16) ----
    // Overlaps DRAIN_A of previous 4-tile chunk with UMOPAs of current chunk using za0..3 / za4..7!
    // Inputs: x0 = dst_soa, x1 = t_soa, x2 = q_soa, x3 = minv_toep4, x4 = m_toep4, x5 = kp
.L_ra_db:
    dup z20.d, #0
    lsr x6, x5, #1                   // half_tiles = kp / 2 (mult of 4, >= 8)
    mov x15, x2                      // q_cur

    // Phase 1, Chunk 0 (b_base = 0, count = 8 -> bank0)
    zero {za0.d, za1.d, za2.d, za3.d}
    mov x11, x1
    mov x14, x3
    mov x10, #8
1:
    UMOPA_BANK0 x11, x14
    subs x10, x10, #1
    b.ne 1b

    mov x7, #4
    mov x8, #1                       // next_bank = 1 (compute in bank4, drain bank0)
.L_radb_p1:
    cmp x7, x6
    b.ge .L_radb_p1_fin
    lsl x9, x7, #1
    add x10, x9, #8
    mov x11, x1
    add x14, x3, x9, lsl #6
    sub x10, x10, #16
    cbz x8, .L_radb_p1_b0
    zero {za4.d, za5.d, za6.d, za7.d}
    DRAIN_Q_OV_B4 0, x15, 0, 1, x11, x14
    DRAIN_Q_OV_B4 1, x15, 2, 3, x11, x14
    DRAIN_Q_OV_B4 2, x15, 4, 5, x11, x14
    DRAIN_Q_OV_B4 3, x15, 6, 7, x11, x14
    add x15, x15, #512
    cbz x10, 2f
1:
    UMOPA_BANK4 x11, x14
    subs x10, x10, #1
    b.ne 1b
2:
    mov x8, #0
    add x7, x7, #4
    b .L_radb_p1

.L_radb_p1_b0:
    zero {za0.d, za1.d, za2.d, za3.d}
    DRAIN_Q_OV_B0 4, x15, 0, 1, x11, x14
    DRAIN_Q_OV_B0 5, x15, 2, 3, x11, x14
    DRAIN_Q_OV_B0 6, x15, 4, 5, x11, x14
    DRAIN_Q_OV_B0 7, x15, 6, 7, x11, x14
    add x15, x15, #512
    cbz x10, 2f
1:
    UMOPA_BANK0 x11, x14
    subs x10, x10, #1
    b.ne 1b
2:
    mov x8, #1
    add x7, x7, #4
    b .L_radb_p1

.L_radb_p1_fin:
    cbz x8, 1f
    DRAIN_Q_DB 0, x15, 0, 1
    DRAIN_Q_DB 1, x15, 2, 3
    DRAIN_Q_DB 2, x15, 4, 5
    DRAIN_Q_DB 3, x15, 6, 7
    b .L_radb_p2
1:
    DRAIN_Q_DB 4, x15, 0, 1
    DRAIN_Q_DB 5, x15, 2, 3
    DRAIN_Q_DB 6, x15, 4, 5
    DRAIN_Q_DB 7, x15, 6, 7

.L_radb_p2:
    // Phase 2 Chunk 0 (b = kp/2 - 1 .. kp/2 + 2, count = kp) -> bank0
    zero {za0.d, za1.d, za2.d, za3.d}
    mov x10, x5
    mov x11, x2
    sub x9, x5, #2
    add x14, x4, x9, lsl #6
1:
    UMOPA_BANK0 x11, x14
    subs x10, x10, #1
    b.ne 1b

    sub x9, x5, #1
    add x15, x1, x9, lsl #6          // &T_soa[kp - 1]
    mov x16, x0                      // dst_cur = dst_soa[0]

    // Boundary tile 0 (za0 upper half) -> exact z20!
    mova {z12.d-z15.d}, za0v.d[w13, 0:3]
    ldr z16, [x15, #0, mul vl]
    and z18.d, z16.d, z27.d
    lsr z16.d, z16.d, #32
    lsl z13.d, z13.d, #16
    lsl z15.d, z15.d, #16
    add z12.d, z12.d, z13.d
    add z14.d, z14.d, z15.d
    add z12.d, z12.d, z18.d
    add z14.d, z14.d, z16.d
    lsr z13.d, z12.d, #32
    and z12.d, z12.d, z27.d
    add z14.d, z14.d, z13.d
    lsr z20.d, z14.d, #32
    lsl z14.d, z14.d, #32
    orr z12.d, z12.d, z14.d
    cmpne p1.d, p0/z, z12.d, #0
    sel z13.d, p1, z26.d, z24.d
    add z20.d, z20.d, z13.d

    add x15, x15, #64                // &T_soa[kp]
    add x7, x6, #3                   // b_base = kp/2 + 3
    sub x10, x5, #6                  // count = kp - 6
    cmp x10, #12
    b.lt .L_radb_p2_small

    zero {za4.d, za5.d, za6.d, za7.d}
    add x11, x2, #6*64
    add x14, x4, x5, lsl #6
    DRAIN_HI_OV_B4 1, x15, x16, 0, 1, 0, 1, x11, x14
    DRAIN_HI_OV_B4 2, x15, x16, 2, 3, 2, 3, x11, x14
    DRAIN_HI_OV_B4 3, x15, x16, 4, 5, 4, 5, x11, x14
    add x15, x15, #384
    add x16, x16, #384
    sub x10, x10, #12
    cbz x10, 2f
1:
    UMOPA_BANK4 x11, x14
    subs x10, x10, #1
    b.ne 1b
2:
    add x7, x7, #4
    mov x8, #0

.L_radb_p2_loop:
    sub x9, x5, x7
    cmp x9, #4
    b.lt .L_radb_p2_tail
    lsl x10, x7, #1
    sub x10, x10, x5                 // i_lo
    sub x17, x5, x10                 // count (don't clobber w12!)
    add x11, x2, x10, lsl #6
    add x14, x4, x5, lsl #6
    cmp x17, #16
    b.lt .L_radb_p2_no_ov

    cbz x8, .L_radb_p2_b0
    zero {za4.d, za5.d, za6.d, za7.d}
    DRAIN_HI_OV_B4 0, x15, x16, 0, 1, 0, 1, x11, x14
    DRAIN_HI_OV_B4 1, x15, x16, 2, 3, 2, 3, x11, x14
    DRAIN_HI_OV_B4 2, x15, x16, 4, 5, 4, 5, x11, x14
    DRAIN_HI_OV_B4 3, x15, x16, 6, 7, 6, 7, x11, x14
    add x15, x15, #512
    add x16, x16, #512
    sub x17, x17, #16
    cbz x17, 2f
1:
    UMOPA_BANK4 x11, x14
    subs x17, x17, #1
    b.ne 1b
2:
    mov x8, #0
    add x7, x7, #4
    b .L_radb_p2_loop

.L_radb_p2_b0:
    zero {za0.d, za1.d, za2.d, za3.d}
    DRAIN_HI_OV_B0 4, x15, x16, 0, 1, 0, 1, x11, x14
    DRAIN_HI_OV_B0 5, x15, x16, 2, 3, 2, 3, x11, x14
    DRAIN_HI_OV_B0 6, x15, x16, 4, 5, 4, 5, x11, x14
    DRAIN_HI_OV_B0 7, x15, x16, 6, 7, 6, 7, x11, x14
    add x15, x15, #512
    add x16, x16, #512
    sub x17, x17, #16
    cbz x17, 2f
1:
    UMOPA_BANK0 x11, x14
    subs x17, x17, #1
    b.ne 1b
2:
    mov x8, #1
    add x7, x7, #4
    b .L_radb_p2_loop

.L_radb_p2_no_ov:
    cbz x8, 1f
    zero {za4.d, za5.d, za6.d, za7.d}
    DRAIN_HI_OV_B4 0, x15, x16, 0, 1, 0, 1, x11, x14
    DRAIN_HI_OV_B4 1, x15, x16, 2, 3, 2, 3, x11, x14
    UMOPA_BANK4 x11, x14
    UMOPA_BANK4 x11, x14
    DRAIN_HI_DB 2, x15, x16, 4, 5, 4, 5
    DRAIN_HI_DB 3, x15, x16, 6, 7, 6, 7
    add x15, x15, #512
    add x16, x16, #512
    mov x8, #0
    add x7, x7, #4
    b .L_radb_p2_tail
1:
    zero {za0.d, za1.d, za2.d, za3.d}
    DRAIN_HI_OV_B0 4, x15, x16, 0, 1, 0, 1, x11, x14
    DRAIN_HI_OV_B0 5, x15, x16, 2, 3, 2, 3, x11, x14
    UMOPA_BANK0 x11, x14
    UMOPA_BANK0 x11, x14
    DRAIN_HI_DB 6, x15, x16, 4, 5, 4, 5
    DRAIN_HI_DB 7, x15, x16, 6, 7, 6, 7
    add x15, x15, #512
    add x16, x16, #512
    mov x8, #1
    add x7, x7, #4
    b .L_radb_p2_tail

.L_radb_p2_small:
    DRAIN_HI_DB 1, x15, x16, 0, 1, 0, 1
    DRAIN_HI_DB 2, x15, x16, 2, 3, 2, 3
    DRAIN_HI_DB 3, x15, x16, 4, 5, 4, 5
    add x15, x15, #384
    add x16, x16, #384
    zero {za4.d, za5.d, za6.d, za7.d}
    add x11, x2, #6*64
    add x14, x4, x5, lsl #6
    mov x10, #10
1:
    UMOPA_BANK4 x11, x14
    subs x10, x10, #1
    b.ne 1b
    mov x8, #0

.L_radb_p2_tail:
    cbz x8, 1f
    zero {za4.d}
    sub x10, x5, #2
    add x11, x2, x10, lsl #6
    add x14, x4, x5, lsl #6
    ldr z29, [x11]
    ldr z0, [x14]
    umopa za4.d, p2/m, p2/m, z29.h, z0.h
    ldr z29, [x11, #1, mul vl]
    ldr z0, [x14, #-1, mul vl]
    umopa za4.d, p2/m, p2/m, z29.h, z0.h
    DRAIN_HI_DB 0, x15, x16, 0, 1, 0, 1
    DRAIN_HI_DB 1, x15, x16, 2, 3, 2, 3
    DRAIN_HI_DB 2, x15, x16, 4, 5, 4, 5
    DRAIN_HI_DB 3, x15, x16, 6, 7, 6, 7
    add x15, x15, #512
    add x16, x16, #512
    DRAIN_HI_DB 4, x15, x16, 0, 1, 0, 1
    ret
1:
    zero {za0.d}
    sub x10, x5, #2
    add x11, x2, x10, lsl #6
    add x14, x4, x5, lsl #6
    ldr z29, [x11]
    ldr z0, [x14]
    umopa za0.d, p2/m, p2/m, z29.h, z0.h
    ldr z29, [x11, #1, mul vl]
    ldr z0, [x14, #-1, mul vl]
    umopa za0.d, p2/m, p2/m, z29.h, z0.h
    DRAIN_HI_DB 4, x15, x16, 0, 1, 0, 1
    DRAIN_HI_DB 5, x15, x16, 2, 3, 2, 3
    DRAIN_HI_DB 6, x15, x16, 4, 5, 4, 5
    DRAIN_HI_DB 7, x15, x16, 6, 7, 6, 7
    add x15, x15, #512
    add x16, x16, #512
    DRAIN_HI_DB 0, x15, x16, 0, 1, 0, 1
    ret

// =========================================================================
// Internal Sub 5a: .Lin_sub_if_carry_soa8 (1-pass 4-chunk ILP lazy-carry!)
//   Maintains 0 <= dst < B^kp: subtracts N in-place ONLY in lanes where z20 != 0!
//   - When kp >= 16 && kp % 16 == 0: 4-chunk ILP bitwise sub (~3x faster than cond_sub8!)
//   - Otherwise: 1-pass bitwise sub (zero cmplo/sel, zero tmp_soa!)
//   Inputs: x0 = dst_soa, z20 = carry (0 or 1 per stream), x19 = ctx.
// =========================================================================
.p2align 4
.Lin_sub_if_carry_soa8:
    ldr x1, [x19, #CTX_NLIMBS]
    ldr x2, [x19, #CTX_KP]
    sub z19.d, z24.d, z20.d          // mask: 0 if z20==0, 0xffff... if z20==1!

    cmp x2, #16
    b.lt .L_sic_1ch
    tst x2, #15
    b.ne .L_sic_1ch

    // ---- 4-Chunk ILP Bitwise Lazy-Carry Subtraction (kp mult of 16, >= 16) ----
    // Each chunk has L = kp / 4 (>= 4) limbs.
    lsr x3, x2, #2                   // L = kp / 4
    lsl x4, x3, #6                   // chunk_bytes_soa = 64 * L
    lsl x5, x3, #3                   // chunk_bytes_n = 8 * L
    mov x6, x0                       // dst0
    add x7, x6, x4                   // dst1
    add x8, x7, x4                   // dst2
    add x9, x8, x4                   // dst3
    mov x10, x1                      // n0
    add x11, x10, x5                 // n1
    add x14, x11, x5                 // n2
    add x15, x14, x5                 // n3

    dup z20.d, #0                    // bw0
    dup z21.d, #0                    // bw1
    dup z22.d, #0                    // bw2
    dup z23.d, #0                    // bw3
    dup z16.d, #0                    // all0_1_tail (OR of limbs 1..L-1 of chunk 1)
    dup z17.d, #0                    // all0_2_tail (OR of limbs 1..L-1 of chunk 2)
    mov x16, #0                      // i = 0 .. L - 1

.L_sic4_p1:
    // Load 4 dst vecs and 4 broadcast masked N limbs
    ldr z0, [x6]
    ldr z1, [x7]
    ldr z2, [x8]
    ldr z3, [x9]
    ld1rd z4.d, p0/z, [x10]
    ld1rd z5.d, p0/z, [x11]
    ld1rd z6.d, p0/z, [x14]
    ld1rd z7.d, p0/z, [x15]
    and z4.d, z4.d, z19.d
    and z5.d, z5.d, z19.d
    and z6.d, z6.d, z19.d
    and z7.d, z7.d, z19.d
    // d1 = x - nm
    sub z8.d, z0.d, z4.d
    sub z9.d, z1.d, z5.d
    sub z10.d, z2.d, z6.d
    sub z11.d, z3.d, z7.d
    // b1 = (bic(nm, x) | bic(d1, eor(x, nm))) >> 63
    eor z12.d, z0.d, z4.d
    eor z13.d, z1.d, z5.d
    eor z14.d, z2.d, z6.d
    eor z15.d, z3.d, z7.d
    bic z4.d, z4.d, z0.d             // bic(nm, x)
    bic z5.d, z5.d, z1.d
    bic z6.d, z6.d, z2.d
    bic z7.d, z7.d, z3.d
    bic z12.d, z8.d, z12.d           // bic(d1, x^nm)
    bic z13.d, z9.d, z13.d
    bic z14.d, z10.d, z14.d
    bic z15.d, z11.d, z15.d
    orr z4.d, z4.d, z12.d
    orr z5.d, z5.d, z13.d
    orr z6.d, z6.d, z14.d
    orr z7.d, z7.d, z15.d
    lsr z4.d, z4.d, #63              // b1_0
    lsr z5.d, z5.d, #63              // b1_1
    lsr z6.d, z6.d, #63              // b1_2
    lsr z7.d, z7.d, #63              // b1_3
    // d2 = d1 - bw, b2 = bic(d2, d1) >> 63, next bw = b1 + b2
    sub z0.d, z8.d, z20.d
    sub z1.d, z9.d, z21.d
    sub z2.d, z10.d, z22.d
    sub z3.d, z11.d, z23.d
    bic z8.d, z0.d, z8.d
    bic z9.d, z1.d, z9.d
    bic z10.d, z2.d, z10.d
    bic z11.d, z3.d, z11.d
    lsr z8.d, z8.d, #63
    lsr z9.d, z9.d, #63
    lsr z10.d, z10.d, #63
    lsr z11.d, z11.d, #63
    add z20.d, z4.d, z8.d
    add z21.d, z5.d, z9.d
    add z22.d, z6.d, z10.d
    add z23.d, z7.d, z11.d

    cbz x16, 1f
    orr z16.d, z16.d, z1.d
    orr z17.d, z17.d, z2.d
1:
    str z0, [x6]
    str z1, [x7]
    str z2, [x8]
    str z3, [x9]
    add x6, x6, #64
    add x7, x7, #64
    add x8, x8, #64
    add x9, x9, #64
    add x10, x10, #8
    add x11, x11, #8
    add x14, x14, #8
    add x15, x15, #8
    add x16, x16, #1
    cmp x16, x3
    b.lt .L_sic4_p1

    // Patch chunk boundaries: x6 = &dst[chunk1], x7 = &dst[chunk2], x8 = &dst[chunk3]
    // 1. dst[chunk1 + 0] -= bw0 (z20 in {0,1}) -> p1_in in z20 (0 or 1)
    ldr z0, [x6]
    sub z1.d, z0.d, z20.d
    str z1, [x6]
    cmplo p1.d, p0/z, z0.d, z20.d
    sel z20.d, p1, z26.d, z24.d      // p1_in
    cmpeq p1.d, p0/z, z16.d, #0      // all0_1_tail == 0?
    sel z2.d, p1, z20.d, z24.d
    add z21.d, z21.d, z2.d           // b1_tot in {0, 1, 2}

    // 2. dst[chunk2 + 0] -= b1_tot -> p2_in in z21 (0 or 1)
    ldr z0, [x7]
    sub z1.d, z0.d, z21.d
    str z1, [x7]
    cmplo p1.d, p0/z, z0.d, z21.d
    sel z21.d, p1, z26.d, z24.d      // p2_in
    cmpeq p1.d, p0/z, z17.d, #0      // all0_2_tail == 0?
    sel z2.d, p1, z21.d, z24.d
    add z22.d, z22.d, z2.d           // b2_tot in {0, 1, 2}

    // 3. dst[chunk3 + 0] -= b2_tot -> p3_in in z22 (0 or 1)
    ldr z0, [x8]
    sub z1.d, z0.d, z22.d
    str z1, [x8]
    cmplo p1.d, p0/z, z0.d, z22.d
    sel z22.d, p1, z26.d, z24.d      // p3_in

    // Pass 2: propagate 3 independent 1-bit borrows over limbs 1 .. L - 1 of chunks 1, 2, 3!
    add x6, x6, #64
    add x7, x7, #64
    add x8, x8, #64
    sub x3, x3, #1                   // L - 1 (>= 3)
.L_sic4_p2:
    ldr z0, [x6]
    ldr z1, [x7]
    ldr z2, [x8]
    sub z3.d, z0.d, z20.d
    sub z4.d, z1.d, z21.d
    sub z5.d, z2.d, z22.d
    bic z20.d, z3.d, z0.d
    bic z21.d, z4.d, z1.d
    bic z22.d, z5.d, z2.d
    lsr z20.d, z20.d, #63
    lsr z21.d, z21.d, #63
    lsr z22.d, z22.d, #63
    str z3, [x6]
    str z4, [x7]
    str z5, [x8]
    add x6, x6, #64
    add x7, x7, #64
    add x8, x8, #64
    subs x3, x3, #1
    b.ne .L_sic4_p2
    ret

.L_sic_1ch:
    dup z10.d, #0
1:
    ldr z0, [x0]
    ld1rd z1.d, p0/z, [x1]
    add x1, x1, #8
    and z1.d, z1.d, z19.d
    sub z2.d, z0.d, z1.d
    bic z3.d, z1.d, z0.d
    eor z4.d, z0.d, z1.d
    bic z5.d, z2.d, z4.d
    orr z3.d, z3.d, z5.d
    lsr z3.d, z3.d, #63
    sub z6.d, z2.d, z10.d
    bic z7.d, z6.d, z2.d
    lsr z7.d, z7.d, #63
    add z10.d, z3.d, z7.d
    str z6, [x0]
    add x0, x0, #64
    subs x2, x2, #1
    b.ne 1b
    ret

// =========================================================================
// Internal Sub 5b: .Lin_cond_sub_soa8
//   Canonicalizes `x0 = dst_soa` (kp vecs) given top carry vector `z20` (0 or 1 per stream),
//   where 0 <= dst + z20 * B^kp < 2 * N. Produces strictly canonical 0 <= dst < N!
//   Uses fast bitwise borrow (zero cmplo/sel in loop!).
// =========================================================================
.p2align 4
.Lin_cond_sub_soa8:
    ldr x1, [x19, #CTX_NLIMBS]
    ldr x2, [x19, #CTX_TMP_SOA]
    ldr x3, [x19, #CTX_KP]
    mov x4, x0
    mov x5, x2
    mov x6, x3
    dup z10.d, #0                    // borrow = 0
1:
    ldr z0, [x4]
    ld1rd z1.d, p0/z, [x1]
    add x1, x1, #8
    sub z2.d, z0.d, z1.d
    bic z3.d, z1.d, z0.d
    eor z4.d, z0.d, z1.d
    bic z5.d, z2.d, z4.d
    orr z3.d, z3.d, z5.d
    lsr z3.d, z3.d, #63              // b1
    sub z6.d, z2.d, z10.d
    bic z7.d, z6.d, z2.d
    lsr z7.d, z7.d, #63              // b2
    add z10.d, z3.d, z7.d
    str z6, [x5]
    add x4, x4, #64
    add x5, x5, #64
    subs x6, x6, #1
    b.ne 1b

    // take_sub = (z20 != 0) | (borrow == 0)
    cmpne p1.d, p0/z, z20.d, #0
    cmpeq p3.d, p0/z, z10.d, #0
    orr p1.b, p0/z, p1.b, p3.b

    mov x4, x0
    mov x5, x2
    mov x6, x3
2:
    ldr z0, [x4]
    ldr z1, [x5]
    sel z0.d, p1, z1.d, z0.d
    str z0, [x4]
    add x4, x4, #64
    add x5, x5, #64
    subs x6, x6, #1
    b.ne 2b
    ret

// =========================================================================
// Internal Sub 6: .Lin_mul1_recip_soa8
//   Canonical x_soa[0..k-1] = (x_soa[0..k-1] * mult_vec) mod N (and zeros x_soa[k..kp-1]).
//   Works for ANY odd N (including unnormalized n_lz = 63, shift1, all-ones n_d1 == 0)!
//   Inputs: x0 = x_soa, z21 = mult_vec (8 u64 multipliers), x19 = ctx.
// =========================================================================
.p2align 4
.Lin_mul1_recip_soa8:
    ldr x1, [x19, #CTX_K]            // exact k (>= 8)
    ldr x2, [x19, #CTX_KP]           // padded kp
    ldr x3, [x19, #CTX_TMP_SOA]      // tmp_soa (k + 1 vecs)
    ldr x4, [x19, #CTX_NLIMBS]       // n_limbs

    // Step 1: tmp[0..k-1] = x[0..k-1] * mult_vec, top in z20
    mov x5, x0
    mov x6, x3
    mov x7, x1
    dup z20.d, #0                    // carry = 0
1:
    ldr z0, [x5]
    mov z1.d, z0.d
    mul z0.d, p0/m, z0.d, z21.d      // lo
    umulh z1.d, p0/m, z1.d, z21.d    // hi
    add z2.d, z0.d, z20.d            // s = lo + carry
    cmplo p1.d, p0/z, z2.d, z0.d
    sel z3.d, p1, z26.d, z24.d
    add z20.d, z1.d, z3.d            // next carry = hi + ov
    str z2, [x6]
    add x5, x5, #64
    add x6, x6, #64
    subs x7, x7, #1
    b.ne 1b

    // Step 2: Estimate quotient q_vec in z22 using (n_lz, n_d1, n_v1)
    // Load tmp[k-1] -> z0, tmp[k-2] -> z1
    sub x8, x1, #1
    add x8, x3, x8, lsl #6
    ldr z0, [x8]                     // tmp[k-1]
    ldr z1, [x8, #-1, mul vl]        // tmp[k-2]
    ldr x9, [x19, #CTX_NLZ]
    cbz x9, .L_m1r_lz0
    // u1 = (top << n_lz) | (tmp[k-1] >> (64 - n_lz))
    // u0 = (tmp[k-1] << n_lz) | (tmp[k-2] >> (64 - n_lz))
    mov x10, #64
    sub x10, x10, x9
    dup z4.d, x9                     // shift left amt
    dup z5.d, x10                    // shift right amt
    mov z2.d, z20.d
    lsl z2.d, p0/m, z2.d, z4.d       // top << n_lz
    mov z3.d, z0.d
    lsr z3.d, p0/m, z3.d, z5.d       // tmp[k-1] >> rsh
    orr z2.d, z2.d, z3.d             // u1 in z2
    lsl z0.d, p0/m, z0.d, z4.d       // tmp[k-1] << n_lz
    lsr z1.d, p0/m, z1.d, z5.d       // tmp[k-2] >> rsh
    orr z3.d, z0.d, z1.d             // u0 in z3
    b .L_m1r_qest
.L_m1r_lz0:
    mov z2.d, z20.d                  // u1 = top
    mov z3.d, z0.d                   // u0 = tmp[k-1]
.L_m1r_qest:
    ldr x9, [x19, #CTX_ND1]
    cbz x9, .L_m1r_d1_zero
    ldr x10, [x19, #CTX_NV1]
    dup z6.d, x10                    // v1
    mov z4.d, z2.d
    mov z5.d, z2.d
    mul z4.d, p0/m, z4.d, z6.d       // p_lo = u1 * v1
    umulh z5.d, p0/m, z5.d, z6.d     // p_hi
    add z7.d, z4.d, z3.d             // p_lo + u0
    cmplo p1.d, p0/z, z7.d, z4.d
    sel z8.d, p1, z26.d, z24.d       // c0
    add z22.d, z5.d, z2.d            // p_hi + u1
    add z22.d, z22.d, z8.d           // q_vec = p_hi + u1 + c0
    b .L_m1r_submul
.L_m1r_d1_zero:
    mov z22.d, z2.d                  // q_vec = u1

    // Step 3: Subtract q_vec * N from (top=z20, tmp[0..k-1])
.L_m1r_submul:
    mov x5, x3                       // tmp
    mov x6, x4                       // n_limbs
    mov x7, x1                       // k
    dup z10.d, #0                    // bw = 0
1:
    ldr z0, [x5]                     // tmp[i]
    ld1rd z1.d, p0/z, [x6]           // N[i]
    add x6, x6, #8
    mov z2.d, z22.d
    mov z3.d, z22.d
    mul z2.d, p0/m, z2.d, z1.d       // p_lo
    umulh z3.d, p0/m, z3.d, z1.d     // p_hi
    add z4.d, z2.d, z10.d            // s_lo = p_lo + bw
    cmplo p1.d, p0/z, z4.d, z2.d
    sel z5.d, p1, z26.d, z24.d
    add z6.d, z3.d, z5.d             // s_hi = p_hi + c1
    sub z7.d, z0.d, z4.d             // d = tmp[i] - s_lo
    cmplo p3.d, p0/z, z0.d, z4.d
    sel z8.d, p3, z26.d, z24.d       // b2
    add z10.d, z6.d, z8.d            // next bw = s_hi + b2 (<= B - 1 always!)
    str z7, [x5]
    add x5, x5, #64
    subs x7, x7, #1
    b.ne 1b
    sub z20.d, z20.d, z10.d          // top -= bw (now 0 <= rem < 4 * N!)

    // Step 4: 3 branchless conditional subtractions of N (fast bitwise borrow!), writing final result to x_soa!
    mov x11, #3
.L_m1r_csub_loop:
    mov x5, x3
    mov x6, x0
    mov x8, x4
    mov x7, x1
    dup z10.d, #0
1:
    ldr z0, [x5]
    ld1rd z1.d, p0/z, [x8]
    add x8, x8, #8
    sub z2.d, z0.d, z1.d
    bic z3.d, z1.d, z0.d
    eor z4.d, z0.d, z1.d
    bic z5.d, z2.d, z4.d
    orr z3.d, z3.d, z5.d
    lsr z3.d, z3.d, #63
    sub z6.d, z2.d, z10.d
    bic z7.d, z6.d, z2.d
    lsr z7.d, z7.d, #63
    add z10.d, z3.d, z7.d
    str z6, [x6]
    add x5, x5, #64
    add x6, x6, #64
    subs x7, x7, #1
    b.ne 1b

    // take_sub = (top != 0) | (borrow == 0)
    cmpne p1.d, p0/z, z20.d, #0
    cmpeq p3.d, p0/z, z10.d, #0
    orr p1.b, p0/z, p1.b, p3.b
    sub z9.d, z20.d, z10.d
    sel z20.d, p1, z9.d, z20.d

    mov x5, x3
    mov x6, x0
    mov x7, x1
    cmp x11, #1
    b.eq .L_m1r_csub_final
2:
    ldr z0, [x5]
    ldr z1, [x6]
    sel z0.d, p1, z1.d, z0.d
    str z0, [x5]
    add x5, x5, #64
    add x6, x6, #64
    subs x7, x7, #1
    b.ne 2b
    sub x11, x11, #1
    b .L_m1r_csub_loop

.L_m1r_csub_final:
    // On final pass, write selected canonical limbs directly to x_soa (x6)!
3:
    ldr z0, [x5]
    ldr z1, [x6]
    sel z0.d, p1, z1.d, z0.d
    str z0, [x6]
    add x5, x5, #64
    add x6, x6, #64
    subs x7, x7, #1
    b.ne 3b

    // Zero any padding limbs x_soa[k .. kp - 1]
    sub x7, x2, x1
    cbz x7, 5f
4:
    str z24, [x6]
    add x6, x6, #64
    subs x7, x7, #1
    b.ne 4b
5:
    ret

// =========================================================================
// Internal Sub 7: .Lin_mont_sqr_soa8 / .Lin_mont_sqr_soa8_lazy
//   .Lin_mont_sqr_soa8:      canonical < N (for single-call mont_sqr_multi)
//   .Lin_mont_sqr_soa8_lazy: lazy-carry < B^kp (for exponentiation loops!)
// =========================================================================
.p2align 4
.Lin_mont_sqr_soa8:
    stp x20, x21, [sp, #-48]!
    stp x22, x23, [sp, #16]
    stp x24, x30, [sp, #32]
    mov x20, x0
    mov x0, x1
    ldr x1, [x19, #CTX_AOS_A]
    bl .Lin_soa_to_aos
    ldr x21, [x19, #CTX_NSTREAMS]
    ldr x22, [x19, #CTX_AOS_A]
    ldr x23, [x19, #CTX_L_AOS]
    ldr x24, [x19, #CTX_C_AOS]
1:
    mov x0, x23
    mov x1, x24
    mov x2, x22
    mov x3, x22
    bl .Lin_mul_b_raw
    ldr x9, [x19, #CTX_AOS_STRIDE]
    ldr x10, [x19, #CTX_LC_STRIDE]
    add x22, x22, x9
    add x23, x23, x10
    add x24, x24, x10
    subs x21, x21, #1
    b.ne 1b
    bl .Lin_lc_to_tsoa
    mov x0, x20
    bl .Lin_redc_a8_short
    mov x0, x20
    bl .Lin_cond_sub_soa8
    ldp x24, x30, [sp, #32]
    ldp x22, x23, [sp, #16]
    ldp x20, x21, [sp], #48
    ret

.p2align 4
.Lin_mont_sqr_soa8_lazy:
    stp x20, x21, [sp, #-48]!
    stp x22, x23, [sp, #16]
    stp x24, x30, [sp, #32]
    mov x20, x0
    mov x0, x1
    ldr x1, [x19, #CTX_AOS_A]
    bl .Lin_soa_to_aos
    ldr x21, [x19, #CTX_NSTREAMS]
    ldr x22, [x19, #CTX_AOS_A]
    ldr x23, [x19, #CTX_L_AOS]
    ldr x24, [x19, #CTX_C_AOS]
1:
    mov x0, x23
    mov x1, x24
    mov x2, x22
    mov x3, x22
    bl .Lin_mul_b_raw
    ldr x9, [x19, #CTX_AOS_STRIDE]
    ldr x10, [x19, #CTX_LC_STRIDE]
    add x22, x22, x9
    add x23, x23, x10
    add x24, x24, x10
    subs x21, x21, #1
    b.ne 1b
    bl .Lin_lc_to_tsoa
    mov x0, x20
    bl .Lin_redc_a8_short
    mov x0, x20
    bl .Lin_sub_if_carry_soa8
    ldp x24, x30, [sp, #32]
    ldp x22, x23, [sp, #16]
    ldp x20, x21, [sp], #48
    ret

// =========================================================================
// Internal Sub 8: .Lin_mont_mul_soa8 / .Lin_mont_mul_soa8_lazy
// =========================================================================
.p2align 4
.Lin_mont_mul_soa8:
    stp x20, x21, [sp, #-64]!
    stp x22, x23, [sp, #16]
    stp x24, x25, [sp, #32]
    stp x26, x30, [sp, #48]
    mov x20, x0
    mov x25, x2
    mov x0, x1
    ldr x1, [x19, #CTX_AOS_A]
    bl .Lin_soa_to_aos
    mov x0, x25
    ldr x1, [x19, #CTX_AOS_B]
    bl .Lin_soa_to_aos
    ldr x21, [x19, #CTX_NSTREAMS]
    ldr x22, [x19, #CTX_AOS_A]
    ldr x26, [x19, #CTX_AOS_B]
    ldr x23, [x19, #CTX_L_AOS]
    ldr x24, [x19, #CTX_C_AOS]
1:
    mov x0, x23
    mov x1, x24
    mov x2, x22
    mov x3, x26
    bl .Lin_mul_b_raw
    ldr x9, [x19, #CTX_AOS_STRIDE]
    ldr x10, [x19, #CTX_LC_STRIDE]
    add x22, x22, x9
    add x26, x26, x9
    add x23, x23, x10
    add x24, x24, x10
    subs x21, x21, #1
    b.ne 1b
    bl .Lin_lc_to_tsoa
    mov x0, x20
    bl .Lin_redc_a8_short
    mov x0, x20
    bl .Lin_cond_sub_soa8
    ldp x26, x30, [sp, #48]
    ldp x24, x25, [sp, #32]
    ldp x22, x23, [sp, #16]
    ldp x20, x21, [sp], #64
    ret

.p2align 4
.Lin_mont_mul_soa8_lazy:
    stp x20, x21, [sp, #-64]!
    stp x22, x23, [sp, #16]
    stp x24, x25, [sp, #32]
    stp x26, x30, [sp, #48]
    mov x20, x0
    mov x25, x2
    mov x0, x1
    ldr x1, [x19, #CTX_AOS_A]
    bl .Lin_soa_to_aos
    mov x0, x25
    ldr x1, [x19, #CTX_AOS_B]
    bl .Lin_soa_to_aos
    ldr x21, [x19, #CTX_NSTREAMS]
    ldr x22, [x19, #CTX_AOS_A]
    ldr x26, [x19, #CTX_AOS_B]
    ldr x23, [x19, #CTX_L_AOS]
    ldr x24, [x19, #CTX_C_AOS]
1:
    mov x0, x23
    mov x1, x24
    mov x2, x22
    mov x3, x26
    bl .Lin_mul_b_raw
    ldr x9, [x19, #CTX_AOS_STRIDE]
    ldr x10, [x19, #CTX_LC_STRIDE]
    add x22, x22, x9
    add x26, x26, x9
    add x23, x23, x10
    add x24, x24, x10
    subs x21, x21, #1
    b.ne 1b
    bl .Lin_lc_to_tsoa
    mov x0, x20
    bl .Lin_redc_a8_short
    mov x0, x20
    bl .Lin_sub_if_carry_soa8
    ldp x26, x30, [sp, #48]
    ldp x24, x25, [sp, #32]
    ldp x22, x23, [sp, #16]
    ldp x20, x21, [sp], #64
    ret

// =========================================================================
// Internal Sub 9: .Lin_from_mont_soa8
//   Exit Montgomery form: x_soa = (x_soa * R^-1) mod N (canonical < N)!
// =========================================================================
.p2align 4
.Lin_from_mont_soa8:
    stp x20, x30, [sp, #-16]!
    mov x20, x0                      // x_soa
    ldr x1, [x19, #CTX_T_SOA]
    ldr x2, [x19, #CTX_KP]
    mov x3, x20
    mov x4, x1
    mov x5, x2
1:
    ldr z0, [x3]
    str z0, [x4]
    add x3, x3, #64
    add x4, x4, #64
    subs x5, x5, #1
    b.ne 1b
    mov x5, x2
2:
    str z24, [x4]
    add x4, x4, #64
    subs x5, x5, #1
    b.ne 2b
    mov x0, x20
    bl .Lin_redc_a8_short
    mov x0, x20
    bl .Lin_cond_sub_soa8
    ldp x20, x30, [sp], #16
    ret

// =========================================================================
// PUBLIC ENTRY 1: _sme_pow_limb_soa8(const SmeCtx *ctx)
//   Engine A fused 1..8-stream pow_limb_multi inside ONE smstart/smstop!
//   Preconditions:
//     - ctx->x_soa holds initial R_sme mod N (broadcast across active streams 0..S-1, 0 in inactive)
//     - ctx->sched_ptr holds packed (sqrs: u32, mul_idx: u32) steps
//     - ctx->mult_table[mul_idx] is a 64B vector of 8 u64 multipliers (0 in inactive lanes)
//     - ctx->l_aos and ctx->c_aos have inactive streams (S..7) zeroed!
// =========================================================================
.globl _sme_pow_limb_soa8
_sme_pow_limb_soa8:
    SME_ENTER
    ldr x20, [x19, #CTX_SCHED_PTR]
    ldr x21, [x19, #CTX_SCHED_LEN]
    ldr x22, [x19, #CTX_X_SOA]
    ldr x23, [x19, #CTX_MULT_TABLE]

.L_pl8_step:
    cbz x21, .L_pl8_exit
    ldr x24, [x20], #8               // low 32 = sqrs, high 32 = mul_idx
    uxtw x25, w24                    // sqrs
    lsr x26, x24, #32                // mul_idx (0xffffffff = none)
    mov x27, x25                     // save original sqrs (>0 => needs canonicalize before mul1_recip!)
.L_pl8_sqrs:
    cbz x25, .L_pl8_mul
    mov x0, x22
    mov x1, x22
    bl .Lin_mont_sqr_soa8_lazy
    sub x25, x25, #1
    b .L_pl8_sqrs
.L_pl8_mul:
    mov w9, #0xffffffff
    cmp w26, w9
    b.eq .L_pl8_next
    // Canonicalize x_soa < N before mul1_recip (only needed if squarings ran!)
    cbz x27, .L_pl8_do_m1r
    dup z20.d, #0
    mov x0, x22
    bl .Lin_cond_sub_soa8
    // Edge case: n_lz == 1 && kp == k => B^k <= 4*N, so up to 2 extra cond_subs needed!
    ldr x9, [x19, #CTX_NLZ]
    cmp x9, #1
    b.ne .L_pl8_do_m1r
    ldr x9, [x19, #CTX_K]
    ldr x10, [x19, #CTX_KP]
    cmp x9, x10
    b.ne .L_pl8_do_m1r
    dup z20.d, #0
    mov x0, x22
    bl .Lin_cond_sub_soa8
    dup z20.d, #0
    mov x0, x22
    bl .Lin_cond_sub_soa8
.L_pl8_do_m1r:
    add x9, x23, x26, lsl #6         // &mult_table[mul_idx]
    ldr z21, [x9]
    mov x0, x22
    bl .Lin_mul1_recip_soa8
.L_pl8_next:
    sub x21, x21, #1
    b .L_pl8_step

.L_pl8_exit:
    mov x0, x22
    bl .Lin_from_mont_soa8
    SME_EXIT

// =========================================================================
// PUBLIC ENTRY 2: _sme_pow_wide_soa8(const SmeCtx *ctx)
// =========================================================================
.globl _sme_pow_wide_soa8
_sme_pow_wide_soa8:
    SME_ENTER
    ldr x20, [x19, #CTX_KP]
    lsl x21, x20, #6
    ldr x22, [x19, #CTX_MULT_TABLE]
    ldr x23, [x19, #CTX_X_SOA]
    ldr x24, [x19, #CTX_Y_SOA]
    ldr x25, [x19, #CTX_AUX_LEN]

    // tab[0] = bases * R^2 * R^-1 = bases * R mod N (lazy < B^kp is valid for all wide muls!)
    mov x0, x22
    mov x1, x23
    mov x2, x24
    bl .Lin_mont_mul_soa8_lazy

    cmp x25, #1
    b.le .L_pw8_run
    mov x0, x24
    mov x1, x22
    bl .Lin_mont_sqr_soa8_lazy

    mov x26, #1
    mov x27, x22
.L_pw8_tab:
    cmp x26, x25
    b.ge .L_pw8_run
    add x28, x27, x21
    mov x0, x28
    mov x1, x27
    mov x2, x24
    bl .Lin_mont_mul_soa8_lazy
    mov x27, x28
    add x26, x26, #1
    b .L_pw8_tab

.L_pw8_run:
    ldr x25, [x19, #CTX_SCHED_PTR]
    ldr x26, [x19, #CTX_SCHED_LEN]
    ldr x27, [x25], #8
    lsr x9, x27, #32
    mul x9, x9, x21
    add x9, x22, x9
    mov x10, x23
    mov x11, x20
1:
    ldr z0, [x9]
    str z0, [x10]
    add x9, x9, #64
    add x10, x10, #64
    subs x11, x11, #1
    b.ne 1b
    sub x26, x26, #1

.L_pw8_step:
    cbz x26, .L_pw8_exit
    ldr x27, [x25], #8
    uxtw x28, w27
    lsr x24, x27, #32
.L_pw8_sqrs:
    cbz x28, .L_pw8_mul
    mov x0, x23
    mov x1, x23
    bl .Lin_mont_sqr_soa8_lazy
    sub x28, x28, #1
    b .L_pw8_sqrs
.L_pw8_mul:
    mov w9, #0xffffffff
    cmp w24, w9
    b.eq .L_pw8_next
    mul x9, x24, x21
    add x2, x22, x9
    mov x0, x23
    mov x1, x23
    bl .Lin_mont_mul_soa8_lazy
.L_pw8_next:
    sub x26, x26, #1
    b .L_pw8_step

.L_pw8_exit:
    mov x0, x23
    bl .Lin_from_mont_soa8
    SME_EXIT

// =========================================================================
// PUBLIC ENTRY 3 & 4: Single-call _sme_mont_sqr_soa8 & _sme_mont_mul_soa8
// =========================================================================
.globl _sme_mont_sqr_soa8
_sme_mont_sqr_soa8:
    SME_ENTER
    ldr x0, [x19, #CTX_X_SOA]
    mov x1, x0
    bl .Lin_mont_sqr_soa8
    SME_EXIT

.globl _sme_mont_mul_soa8
_sme_mont_mul_soa8:
    SME_ENTER
    ldr x0, [x19, #CTX_X_SOA]
    mov x1, x0
    ldr x2, [x19, #CTX_Y_SOA]
    bl .Lin_mont_mul_soa8
    SME_EXIT

// =========================================================================
// ENGINE B (S = 1..3, ZERO WASTED LANES!): Mapping-B Short-Product REDC!
//   Requires kp multiple of 8 (kp >= 8).
// =========================================================================

// Internal Sub B1: .Lin_lc_to_t_aos1
//   Exact branchless Kogge-Stone carry propagation converting 1 stream's raw (L_out, C_out)
//   into exact 2*kp-limb T_out (64B aligned)!
//   Inputs: x0 = T_out, x1 = L_out, x2 = C_out, x3 = n_tiles (kp / 4).
.p2align 4
.Lin_lc_to_t_aos1:
    dup z20.d, #0                    // prev tile carry (lane 7)
1:
    ldr z0, [x1]
    ldr z3, [x2]
    ext z20.b, z20.b, z3.b, #56      // [prev_cy[7], C[0..6]]
    add z2.d, z0.d, z20.d
    mov z20.d, z3.d
    cmplo p1.d, p0/z, z2.d, z0.d
    cmpeq p3.d, p0/z, z2.d, z25.d
    sel z4.d, p1, z26.d, z24.d
    sel z5.d, p3, z26.d, z24.d
    mov z6.d, z24.d
    mov z7.d, z24.d
    ext z6.b, z6.b, z4.b, #56
    ext z7.b, z7.b, z5.b, #56
    and z6.d, z6.d, z5.d
    orr z4.d, z4.d, z6.d
    and z5.d, z5.d, z7.d
    mov z6.d, z24.d
    mov z7.d, z24.d
    ext z6.b, z6.b, z4.b, #48
    ext z7.b, z7.b, z5.b, #48
    and z6.d, z6.d, z5.d
    orr z4.d, z4.d, z6.d
    and z5.d, z5.d, z7.d
    mov z6.d, z24.d
    ext z6.b, z6.b, z4.b, #32
    and z6.d, z6.d, z5.d
    orr z4.d, z4.d, z6.d
    mov z6.d, z24.d
    ext z6.b, z6.b, z4.b, #56
    add z2.d, z2.d, z6.d
    add z20.d, z20.d, z4.d
    str z2, [x0]
    add x0, x0, #64
    add x1, x1, #64
    add x2, x2, #64
    subs x3, x3, #1
    b.ne 1b
    ret

// Internal Sub B2: .Lin_redc_b1_short
//   Exact 1-stream Mapping-B Short-Product REDC (kp multiple of 8, >= 8)!
//   Uses aligned-ext in 4-tile Phase 2 loops (eliminates store-forwarding stalls on Q!).
//   Inputs:
//     x0 = out (kp limbs, 64B aligned)
//     x1 = t_padded (points to T[0], >= 48 zero limbs before T[0])
//     x2 = q_padded (points to Q[0], >= 48 zero limbs before Q[0] and >= 48 zero limbs after Q[kp-1])
//     x19 = ctx (reads kp, minv_toep8, m_toep8)
//   Output:
//     z20 lane 0 = exact top carry (0 or 1)!
.p2align 4
.Lin_redc_b1_short:
    stp x20, x21, [sp, #-48]!
    stp x22, x23, [sp, #16]
    stp x24, x25, [sp, #32]

    mov x20, x0                      // out
    mov x21, x1                      // t_padded
    mov x22, x2                      // q_padded
    ldr x23, [x19, #CTX_MINV_TOEP8]
    ldr x24, [x19, #CTX_M_TOEP8]
    ldr x25, [x19, #CTX_KP]          // kp (multiple of 8, >= 8)
    lsr x4, x25, #3                  // K = kp / 8 (>= 1)

    // ======== Phase 1: Q[0..kp-1] = lo_kp(T_lo * M_inv) (D = 0 .. K-1) ========
    dup z16.d, #0
    dup z17.d, #0
    dup z18.d, #0
    dup z19.d, #0
    dup z20.d, #0
    mov x5, #0                       // D_base = 0
    mov x6, x22                      // q_cur

.L_rb_p1_chunk:
    sub x9, x4, x5
    cmp x9, #4
    b.lt .L_rb_p1_rem

    zero {za0.d, za1.d, za2.d, za3.d}
    lsl x11, x5, #2
    add x11, x11, #15
    lsr x10, x25, #1
    cmp x11, x10
    csel x11, x10, x11, gt
    add x7, x11, #1                  // count = j_hi + 1
    mov x14, x23
    add x15, x21, x5, lsl #6         // direct ldr z in Phase 1 (1.05 cyc/UMOPA instead of 2.0!)
.L_rb_p1_j1:
    ldr z29, [x14]
    add x14, x14, #64
    ldr z2, [x15, #0, mul vl]
    ldr z3, [x15, #1, mul vl]
    ldr z0, [x15, #2, mul vl]
    ldr z1, [x15, #3, mul vl]
    umopa za0.d, p2/m, p2/m, z2.h, z29.h
    umopa za1.d, p2/m, p2/m, z3.h, z29.h
    umopa za2.d, p2/m, p2/m, z0.h, z29.h
    umopa za3.d, p2/m, p2/m, z1.h, z29.h
    sub x15, x15, #16
    subs x7, x7, #1
    b.ne .L_rb_p1_j1
.L_rb_p1_drain:
    COLLAPSE_B_EXACT 0, x6, 0
    COLLAPSE_B_EXACT 1, x6, 1
    COLLAPSE_B_EXACT 2, x6, 2
    COLLAPSE_B_EXACT 3, x6, 3
    add x6, x6, #256
    add x5, x5, #4
    b .L_rb_p1_chunk

.L_rb_p1_rem:
    cbz x9, .L_rb_p2
    zero {za0.d, za1.d, za2.d}
    lsr x7, x25, #1
    mov x14, x23
    add x15, x21, x5, lsl #6
    cmp x9, #2
    b.lt .L_rb_p1_r1
    b.eq .L_rb_p1_r2
1:
    ldr z29, [x14]
    add x14, x14, #64
    ldr z2, [x15, #0, mul vl]
    ldr z3, [x15, #1, mul vl]
    ldr z0, [x15, #2, mul vl]
    umopa za0.d, p2/m, p2/m, z2.h, z29.h
    umopa za1.d, p2/m, p2/m, z3.h, z29.h
    umopa za2.d, p2/m, p2/m, z0.h, z29.h
    sub x15, x15, #16
    subs x7, x7, #1
    b.ne 1b
    COLLAPSE_B_EXACT 0, x6, 0
    COLLAPSE_B_EXACT 1, x6, 1
    COLLAPSE_B_EXACT 2, x6, 2
    b .L_rb_p2
.L_rb_p1_r2:
1:
    ldr z29, [x14]
    add x14, x14, #64
    ldr z2, [x15, #0, mul vl]
    ldr z3, [x15, #1, mul vl]
    umopa za0.d, p2/m, p2/m, z2.h, z29.h
    umopa za1.d, p2/m, p2/m, z3.h, z29.h
    sub x15, x15, #16
    subs x7, x7, #1
    b.ne 1b
    COLLAPSE_B_EXACT 0, x6, 0
    COLLAPSE_B_EXACT 1, x6, 1
    b .L_rb_p2
.L_rb_p1_r1:
1:
    ldr z29, [x14]
    add x14, x14, #64
    ldr z2, [x15, #0, mul vl]
    umopa za0.d, p2/m, p2/m, z2.h, z29.h
    sub x15, x15, #16
    subs x7, x7, #1
    b.ne 1b
    COLLAPSE_B_EXACT 0, x6, 0

    // ======== Phase 2 (Short-Product!): D = K - 1 (boundary) .. 2*K - 1 ========
.L_rb_p2:
    add x16, x21, x25, lsl #3        // t_hi = &T[kp]
    mov x17, x20                     // out_cur = &out[0]
    sub x5, x4, #1                   // D_base = K - 1
    lsl x8, x4, #1                   // D_end = 2 * K
    sub x9, x8, x5                   // rem = K + 1
    cmp x9, #4
    b.lt .L_rb_p2_first_small

    zero {za0.d, za1.d, za2.d, za3.d}
    lsr x7, x25, #1
    add x7, x7, #1                   // count = kp/2 + 1
    mov x14, x24                     // m_toep8[0]
    add x15, x22, x5, lsl #6         // q_padded + 64*(K - 1) (64B aligned!)
    ldr z8, [x15, #0, mul vl]
    ldr z9, [x15, #1, mul vl]
    ldr z10, [x15, #2, mul vl]
    ldr z11, [x15, #3, mul vl]
.L_rb_p2f_j4:
    cmp x7, #4
    b.lt .L_rb_p2f_j1
    ldr z29, [x14, #0, mul vl]
    ldr z12, [x15, #-1, mul vl]
    umopa za0.d, p2/m, p2/m, z8.h, z29.h
    umopa za1.d, p2/m, p2/m, z9.h, z29.h
    umopa za2.d, p2/m, p2/m, z10.h, z29.h
    umopa za3.d, p2/m, p2/m, z11.h, z29.h
    ldr z29, [x14, #1, mul vl]
    mov z5.d, z12.d
    ext z5.b, z5.b, z8.b, #48
    mov z6.d, z8.d
    ext z6.b, z6.b, z9.b, #48
    mov z7.d, z9.d
    ext z7.b, z7.b, z10.b, #48
    mov z0.d, z10.d
    ext z0.b, z0.b, z11.b, #48
    umopa za0.d, p2/m, p2/m, z5.h, z29.h
    umopa za1.d, p2/m, p2/m, z6.h, z29.h
    umopa za2.d, p2/m, p2/m, z7.h, z29.h
    umopa za3.d, p2/m, p2/m, z0.h, z29.h
    ldr z29, [x14, #2, mul vl]
    mov z5.d, z12.d
    ext z5.b, z5.b, z8.b, #32
    mov z6.d, z8.d
    ext z6.b, z6.b, z9.b, #32
    mov z7.d, z9.d
    ext z7.b, z7.b, z10.b, #32
    mov z0.d, z10.d
    ext z0.b, z0.b, z11.b, #32
    umopa za0.d, p2/m, p2/m, z5.h, z29.h
    umopa za1.d, p2/m, p2/m, z6.h, z29.h
    umopa za2.d, p2/m, p2/m, z7.h, z29.h
    umopa za3.d, p2/m, p2/m, z0.h, z29.h
    ldr z29, [x14, #3, mul vl]
    mov z5.d, z12.d
    ext z5.b, z5.b, z8.b, #16
    mov z6.d, z8.d
    ext z6.b, z6.b, z9.b, #16
    mov z7.d, z9.d
    ext z7.b, z7.b, z10.b, #16
    mov z0.d, z10.d
    ext z0.b, z0.b, z11.b, #16
    umopa za0.d, p2/m, p2/m, z5.h, z29.h
    umopa za1.d, p2/m, p2/m, z6.h, z29.h
    umopa za2.d, p2/m, p2/m, z7.h, z29.h
    umopa za3.d, p2/m, p2/m, z0.h, z29.h
    mov z11.d, z10.d
    mov z10.d, z9.d
    mov z9.d, z8.d
    mov z8.d, z12.d
    add x14, x14, #256
    sub x15, x15, #64
    sub x7, x7, #4
    b .L_rb_p2f_j4
.L_rb_p2f_j1:
    cbz x7, .L_rb_p2f_drain
1:
    ldr z29, [x14]
    add x14, x14, #64
    ldr z5, [x15, #0, mul vl]
    ldr z6, [x15, #1, mul vl]
    ldr z7, [x15, #2, mul vl]
    ldr z0, [x15, #3, mul vl]
    umopa za0.d, p2/m, p2/m, z5.h, z29.h
    umopa za1.d, p2/m, p2/m, z6.h, z29.h
    umopa za2.d, p2/m, p2/m, z7.h, z29.h
    umopa za3.d, p2/m, p2/m, z0.h, z29.h
    sub x15, x15, #16
    subs x7, x7, #1
    b.ne 1b

.L_rb_p2f_drain:
    mova {z0.d-z3.d}, za0v.d[w12, 0:3]
    mova {z16.d-z19.d}, za0v.d[w13, 0:3]
    ldr z8, [x16, #-1, mul vl]
    mov z4.d, z24.d
    ext z4.b, z4.b, z16.b, #56
    mov z5.d, z24.d
    ext z5.b, z5.b, z17.b, #56
    mov z6.d, z24.d
    ext z6.b, z6.b, z18.b, #56
    mov z7.d, z24.d
    ext z7.b, z7.b, z19.b, #56
    add z0.d, z0.d, z4.d
    add z1.d, z1.d, z5.d
    add z2.d, z2.d, z6.d
    add z3.d, z3.d, z7.d
    and z9.d, z8.d, z27.d
    lsr z8.d, z8.d, #32
    lsl z1.d, z1.d, #16
    lsl z3.d, z3.d, #16
    add z0.d, z0.d, z9.d
    add z2.d, z2.d, z8.d
    add z0.d, z0.d, z1.d
    add z2.d, z2.d, z3.d
    lsr z1.d, z0.d, #32
    and z0.d, z0.d, z27.d
    add z2.d, z2.d, z1.d
    lsr z20.d, z2.d, #32
    lsl z2.d, z2.d, #32
    orr z0.d, z0.d, z2.d
    cmpne p1.d, p0/z, z0.d, #0
    sel z1.d, p1, z26.d, z24.d
    add z20.d, z20.d, z1.d

    COLLAPSE_B_ADD_T 1, x16, x17, 0
    COLLAPSE_B_ADD_T 2, x16, x17, 1
    COLLAPSE_B_ADD_T 3, x16, x17, 2
    add x16, x16, #192
    add x17, x17, #192
    add x5, x5, #4

.L_rb_p2_chunk:
    sub x9, x8, x5
    cmp x9, #4
    b.lt .L_rb_p2_rem

    zero {za0.d, za1.d, za2.d, za3.d}
    lsl x10, x5, #2
    sub x10, x10, x25, lsr #1
    add x10, x10, #1
    and x10, x10, #~3                // aligned down to multiple of 4!
    lsr x11, x25, #1
    sub x7, x11, x10
    add x7, x7, #1
    add x14, x24, x10, lsl #6
    lsl x15, x5, #3
    sub x15, x15, x10, lsl #1
    add x15, x22, x15, lsl #3
    ldr z8, [x15, #0, mul vl]
    ldr z9, [x15, #1, mul vl]
    ldr z10, [x15, #2, mul vl]
    ldr z11, [x15, #3, mul vl]
.L_rb_p2_j4:
    cmp x7, #4
    b.lt .L_rb_p2_j1
    ldr z29, [x14, #0, mul vl]
    ldr z12, [x15, #-1, mul vl]
    umopa za0.d, p2/m, p2/m, z8.h, z29.h
    umopa za1.d, p2/m, p2/m, z9.h, z29.h
    umopa za2.d, p2/m, p2/m, z10.h, z29.h
    umopa za3.d, p2/m, p2/m, z11.h, z29.h
    ldr z29, [x14, #1, mul vl]
    mov z5.d, z12.d
    ext z5.b, z5.b, z8.b, #48
    mov z6.d, z8.d
    ext z6.b, z6.b, z9.b, #48
    mov z7.d, z9.d
    ext z7.b, z7.b, z10.b, #48
    mov z0.d, z10.d
    ext z0.b, z0.b, z11.b, #48
    umopa za0.d, p2/m, p2/m, z5.h, z29.h
    umopa za1.d, p2/m, p2/m, z6.h, z29.h
    umopa za2.d, p2/m, p2/m, z7.h, z29.h
    umopa za3.d, p2/m, p2/m, z0.h, z29.h
    ldr z29, [x14, #2, mul vl]
    mov z5.d, z12.d
    ext z5.b, z5.b, z8.b, #32
    mov z6.d, z8.d
    ext z6.b, z6.b, z9.b, #32
    mov z7.d, z9.d
    ext z7.b, z7.b, z10.b, #32
    mov z0.d, z10.d
    ext z0.b, z0.b, z11.b, #32
    umopa za0.d, p2/m, p2/m, z5.h, z29.h
    umopa za1.d, p2/m, p2/m, z6.h, z29.h
    umopa za2.d, p2/m, p2/m, z7.h, z29.h
    umopa za3.d, p2/m, p2/m, z0.h, z29.h
    ldr z29, [x14, #3, mul vl]
    mov z5.d, z12.d
    ext z5.b, z5.b, z8.b, #16
    mov z6.d, z8.d
    ext z6.b, z6.b, z9.b, #16
    mov z7.d, z9.d
    ext z7.b, z7.b, z10.b, #16
    mov z0.d, z10.d
    ext z0.b, z0.b, z11.b, #16
    umopa za0.d, p2/m, p2/m, z5.h, z29.h
    umopa za1.d, p2/m, p2/m, z6.h, z29.h
    umopa za2.d, p2/m, p2/m, z7.h, z29.h
    umopa za3.d, p2/m, p2/m, z0.h, z29.h
    mov z11.d, z10.d
    mov z10.d, z9.d
    mov z9.d, z8.d
    mov z8.d, z12.d
    add x14, x14, #256
    sub x15, x15, #64
    sub x7, x7, #4
    b .L_rb_p2_j4
.L_rb_p2_j1:
    cbz x7, .L_rb_p2_drain
1:
    ldr z29, [x14]
    add x14, x14, #64
    ldr z5, [x15, #0, mul vl]
    ldr z6, [x15, #1, mul vl]
    ldr z7, [x15, #2, mul vl]
    ldr z0, [x15, #3, mul vl]
    umopa za0.d, p2/m, p2/m, z5.h, z29.h
    umopa za1.d, p2/m, p2/m, z6.h, z29.h
    umopa za2.d, p2/m, p2/m, z7.h, z29.h
    umopa za3.d, p2/m, p2/m, z0.h, z29.h
    sub x15, x15, #16
    subs x7, x7, #1
    b.ne 1b
.L_rb_p2_drain:
    COLLAPSE_B_ADD_T 0, x16, x17, 0
    COLLAPSE_B_ADD_T 1, x16, x17, 1
    COLLAPSE_B_ADD_T 2, x16, x17, 2
    COLLAPSE_B_ADD_T 3, x16, x17, 3
    add x16, x16, #256
    add x17, x17, #256
    add x5, x5, #4
    b .L_rb_p2_chunk

.L_rb_p2_rem:
    cbz x9, .L_rb_done
    zero {za0.d, za1.d, za2.d}
    lsl x10, x5, #2
    sub x10, x10, x25, lsr #1
    add x10, x10, #1
    lsr x11, x25, #1
    sub x7, x11, x10
    add x7, x7, #1
    add x14, x24, x10, lsl #6
    lsl x15, x5, #3
    sub x15, x15, x10, lsl #1
    add x15, x22, x15, lsl #3
    cmp x9, #2
    b.lt .L_rb_p2_r1
    b.eq .L_rb_p2_r2
1:
    ldr z29, [x14]
    add x14, x14, #64
    ldr z5, [x15, #0, mul vl]
    ldr z6, [x15, #1, mul vl]
    ldr z7, [x15, #2, mul vl]
    umopa za0.d, p2/m, p2/m, z5.h, z29.h
    umopa za1.d, p2/m, p2/m, z6.h, z29.h
    umopa za2.d, p2/m, p2/m, z7.h, z29.h
    sub x15, x15, #16
    subs x7, x7, #1
    b.ne 1b
    COLLAPSE_B_ADD_T 0, x16, x17, 0
    COLLAPSE_B_ADD_T 1, x16, x17, 1
    COLLAPSE_B_ADD_T 2, x16, x17, 2
    b .L_rb_done
.L_rb_p2_r2:
1:
    ldr z29, [x14]
    add x14, x14, #64
    ldr z5, [x15, #0, mul vl]
    ldr z6, [x15, #1, mul vl]
    umopa za0.d, p2/m, p2/m, z5.h, z29.h
    umopa za1.d, p2/m, p2/m, z6.h, z29.h
    sub x15, x15, #16
    subs x7, x7, #1
    b.ne 1b
    COLLAPSE_B_ADD_T 0, x16, x17, 0
    COLLAPSE_B_ADD_T 1, x16, x17, 1
    b .L_rb_done
.L_rb_p2_r1:
1:
    ldr z29, [x14]
    add x14, x14, #64
    ldr z5, [x15, #0, mul vl]
    umopa za0.d, p2/m, p2/m, z5.h, z29.h
    sub x15, x15, #16
    subs x7, x7, #1
    b.ne 1b
    COLLAPSE_B_ADD_T 0, x16, x17, 0
    b .L_rb_done

.L_rb_p2_first_small:
    zero {za0.d, za1.d, za2.d}
    lsr x7, x25, #1
    add x7, x7, #1
    mov x14, x24
    add x15, x22, x5, lsl #6
    cmp x9, #2
    b.eq .L_rb_p2_fs2
1:
    ldr z29, [x14]
    add x14, x14, #64
    ldr z5, [x15, #0, mul vl]
    ldr z6, [x15, #1, mul vl]
    ldr z7, [x15, #2, mul vl]
    umopa za0.d, p2/m, p2/m, z5.h, z29.h
    umopa za1.d, p2/m, p2/m, z6.h, z29.h
    umopa za2.d, p2/m, p2/m, z7.h, z29.h
    sub x15, x15, #16
    subs x7, x7, #1
    b.ne 1b
    b .L_rb_p2_fs_drain
.L_rb_p2_fs2:
1:
    ldr z29, [x14]
    add x14, x14, #64
    ldr z5, [x15, #0, mul vl]
    ldr z6, [x15, #1, mul vl]
    umopa za0.d, p2/m, p2/m, z5.h, z29.h
    umopa za1.d, p2/m, p2/m, z6.h, z29.h
    sub x15, x15, #16
    subs x7, x7, #1
    b.ne 1b
.L_rb_p2_fs_drain:
    mova {z0.d-z3.d}, za0v.d[w12, 0:3]
    mova {z16.d-z19.d}, za0v.d[w13, 0:3]
    ldr z8, [x16, #-1, mul vl]
    mov z4.d, z24.d
    ext z4.b, z4.b, z16.b, #56
    mov z5.d, z24.d
    ext z5.b, z5.b, z17.b, #56
    mov z6.d, z24.d
    ext z6.b, z6.b, z18.b, #56
    mov z7.d, z24.d
    ext z7.b, z7.b, z19.b, #56
    add z0.d, z0.d, z4.d
    add z1.d, z1.d, z5.d
    add z2.d, z2.d, z6.d
    add z3.d, z3.d, z7.d
    and z9.d, z8.d, z27.d
    lsr z8.d, z8.d, #32
    lsl z1.d, z1.d, #16
    lsl z3.d, z3.d, #16
    add z0.d, z0.d, z9.d
    add z2.d, z2.d, z8.d
    add z0.d, z0.d, z1.d
    add z2.d, z2.d, z3.d
    lsr z1.d, z0.d, #32
    and z0.d, z0.d, z27.d
    add z2.d, z2.d, z1.d
    lsr z20.d, z2.d, #32
    lsl z2.d, z2.d, #32
    orr z0.d, z0.d, z2.d
    cmpne p1.d, p0/z, z0.d, #0
    sel z1.d, p1, z26.d, z24.d
    add z20.d, z20.d, z1.d
    COLLAPSE_B_ADD_T 1, x16, x17, 0
    cmp x9, #3
    b.lt .L_rb_done
    COLLAPSE_B_ADD_T 2, x16, x17, 1

.L_rb_done:
    // Move lane 7 (exact top carry 0 or 1) to lane 0, zeroing lanes 1..7!
    ext z20.b, z20.b, z24.b, #56
    ldp x24, x25, [sp, #32]
    ldp x22, x23, [sp, #16]
    ldp x20, x21, [sp], #48
    ret

// Internal Sub B3: .Lin_aos_to_soa
//   Transposes 8 streams in `x0 = src_aos` (stride aos_stride, kp limbs mult of 8) -> `x1 = dst_soa` (kp vecs).
.p2align 4
.Lin_aos_to_soa:
    ldr x2, [x19, #CTX_KP]
    ldr x3, [x19, #CTX_AOS_STRIDE]
    lsl x4, x3, #1
    add x5, x4, x3
    lsl x6, x3, #2
    mov x7, #0
1:
    add x9, x0, x7
    add x10, x9, x3
    add x11, x9, x4
    add x14, x9, x5
    ldr z0, [x9]
    ldr z1, [x10]
    ldr z2, [x11]
    ldr z3, [x14]
    add x9, x9, x6
    add x10, x9, x3
    add x11, x9, x4
    add x14, x9, x5
    ldr z4, [x9]
    ldr z5, [x10]
    ldr z6, [x11]
    ldr z7, [x14]
    mova za0h.d[w12, 0:3], {z0.d-z3.d}
    mova za0h.d[w13, 0:3], {z4.d-z7.d}
    mova {z0.d-z3.d}, za0v.d[w12, 0:3]
    mova {z4.d-z7.d}, za0v.d[w13, 0:3]
    str z0, [x1, #0, mul vl]
    str z1, [x1, #1, mul vl]
    str z2, [x1, #2, mul vl]
    str z3, [x1, #3, mul vl]
    str z4, [x1, #4, mul vl]
    str z5, [x1, #5, mul vl]
    str z6, [x1, #6, mul vl]
    str z7, [x1, #7, mul vl]
    add x1, x1, #512
    add x7, x7, #64
    sub x2, x2, #8
    cbnz x2, 1b
    ret

// =========================================================================
// AoS-Native Engine B Subroutines (1..3 streams, kp multiple of 8, ZERO wasted lanes!)
//   - No soa_to_aos / aos_to_soa inside the exponentiation loop!
//   - 8 limbs per vector (K = kp/8 vectors) for sub_if_carry, cond_sub, and mul1_recip!
// =========================================================================

// Macro: 8-lane Kogge-Stone carry add: dst = lo + ext(cy_in, hi, #56), updates cy_in (lane 7 = carry out)!
// Output: z2. Clobbers z2, z4, z5, z6, z7, p1, p3.
.macro KS_ADD_AOS Lreg, Hreg, cyreg
    ext \cyreg\().b, \cyreg\().b, \Hreg\().b, #56
    add z2.d, \Lreg\().d, \cyreg\().d
    mov \cyreg\().d, \Hreg\().d
    cmplo p1.d, p0/z, z2.d, \Lreg\().d
    cmpeq p3.d, p0/z, z2.d, z25.d
    sel z4.d, p1, z26.d, z24.d
    sel z5.d, p3, z26.d, z24.d
    mov z6.d, z24.d
    mov z7.d, z24.d
    ext z6.b, z6.b, z4.b, #56
    ext z7.b, z7.b, z5.b, #56
    and z6.d, z6.d, z5.d
    orr z4.d, z4.d, z6.d
    and z5.d, z5.d, z7.d
    mov z6.d, z24.d
    mov z7.d, z24.d
    ext z6.b, z6.b, z4.b, #48
    ext z7.b, z7.b, z5.b, #48
    and z6.d, z6.d, z5.d
    orr z4.d, z4.d, z6.d
    and z5.d, z5.d, z7.d
    mov z6.d, z24.d
    ext z6.b, z6.b, z4.b, #32
    and z6.d, z6.d, z5.d
    orr z4.d, z4.d, z6.d
    mov z6.d, z24.d
    ext z6.b, z6.b, z4.b, #56
    add z2.d, z2.d, z6.d
    add \cyreg\().d, \cyreg\().d, z4.d
.endm

// Macro: 8-lane Kogge-Stone borrow subtract: dst = Xreg - Yreg - bw_in(lane 7), updates bwreg (lane 7)!
// Output: z4. Clobbers z2..z8, p1, p3.
.macro KS_SUB_AOS Xreg, Yreg, bwreg
    sub z2.d, \Xreg\().d, \Yreg\().d
    cmplo p1.d, p0/z, \Xreg\().d, \Yreg\().d
    sel z3.d, p1, z26.d, z24.d       // g1 (0 or 1)
    ext \bwreg\().b, \bwreg\().b, z3.b, #56
    sub z4.d, z2.d, \bwreg\().d      // d1 = d0 - b_in
    bic z5.d, z4.d, z2.d
    lsr z5.d, z5.d, #63              // g2 = (d0 < b_in)
    cmpeq p3.d, p0/z, z4.d, #0
    sel z6.d, p3, z26.d, z24.d       // p2 = (d1 == 0)
    mov z7.d, z24.d
    mov z8.d, z24.d
    ext z7.b, z7.b, z5.b, #56
    ext z8.b, z8.b, z6.b, #56
    and z7.d, z7.d, z6.d
    orr z5.d, z5.d, z7.d
    and z6.d, z6.d, z8.d
    mov z7.d, z24.d
    mov z8.d, z24.d
    ext z7.b, z7.b, z5.b, #48
    ext z8.b, z8.b, z6.b, #48
    and z7.d, z7.d, z6.d
    orr z5.d, z5.d, z7.d
    and z6.d, z6.d, z8.d
    mov z7.d, z24.d
    ext z7.b, z7.b, z5.b, #32
    and z7.d, z7.d, z6.d
    orr z5.d, z5.d, z7.d
    mov z7.d, z24.d
    ext z7.b, z7.b, z5.b, #56
    sub z4.d, z4.d, z7.d             // d_final
    add \bwreg\().d, z3.d, z5.d      // next bw in lane 7 (0 or 1)
.endm

// Internal Sub B4a: .Lin_sub_if_carry_aos1
//   1-stream AoS lazy-carry subtraction: if z20[0] != 0, a_aos[0..kp-1] -= N[0..kp-1] in-place!
.p2align 4
.Lin_sub_if_carry_aos1:
    dup z20.d, z20.d[0]
    sub z19.d, z24.d, z20.d          // mask: 0 or -1
    ldr x1, [x19, #CTX_NLIMBS]
    ldr x2, [x19, #CTX_KP]
    lsr x2, x2, #3                   // K = kp / 8 vectors
    dup z18.d, #0
1:
    ldr z0, [x0]
    ldr z1, [x1]
    and z1.d, z1.d, z19.d
    KS_SUB_AOS z0, z1, z18
    str z4, [x0]
    add x0, x0, #64
    add x1, x1, #64
    subs x2, x2, #1
    b.ne 1b
    ret

// Internal Sub B4b: .Lin_cond_sub_aos1_nvecs
//   1-stream AoS canonical subtraction on `x1 = n_vecs` vectors (`buf` in x0, `diff` in x2).
.p2align 4
.Lin_cond_sub_aos1_nvecs:
    ldr x3, [x19, #CTX_NLIMBS]
    mov x4, x0
    mov x5, x2
    mov x6, x1
    dup z18.d, #0
1:
    ldr z0, [x4]
    ldr z1, [x3]
    KS_SUB_AOS z0, z1, z18
    str z4, [x5]
    add x3, x3, #64
    add x4, x4, #64
    add x5, x5, #64
    subs x6, x6, #1
    b.ne 1b
    dup z18.d, z18.d[7]
    cmpeq p1.d, p0/z, z18.d, #0
    mov x4, x0
    mov x5, x2
    mov x6, x1
2:
    ldr z0, [x4]
    ldr z1, [x5]
    sel z0.d, p1, z1.d, z0.d
    str z0, [x4]
    add x4, x4, #64
    add x5, x5, #64
    subs x6, x6, #1
    b.ne 2b
    ret

// Internal Sub B4c: .Lin_cond_sub_aos1_k
//   Canonicalizes `x0 = a_aos` (kp limbs, top carry in z20 lane 0) into 0 <= a_aos < N in-place!
.p2align 4
.Lin_cond_sub_aos1_k:
    stp x20, x30, [sp, #-16]!
    mov x20, x0
    ldr x1, [x19, #CTX_KP]
    lsr x1, x1, #3                   // K
    ldr x2, [x19, #CTX_TMP_SOA]
    mov x3, x20
    mov x4, x2
    mov x5, x1
1:
    ldr z0, [x3]
    str z0, [x4]
    add x3, x3, #64
    add x4, x4, #64
    subs x5, x5, #1
    b.ne 1b
    str z20, [x4]                    // lane 0 = carry, lanes 1..7 = 0
    add x6, x1, #2
    add x6, x2, x6, lsl #6
    mov x0, x2
    add x1, x1, #1                   // K + 1 vecs
    mov x2, x6
    bl .Lin_cond_sub_aos1_nvecs
    ldr x1, [x19, #CTX_KP]
    lsr x1, x1, #3
    ldr x2, [x19, #CTX_TMP_SOA]
    mov x3, x20
2:
    ldr z0, [x2]
    str z0, [x3]
    add x2, x2, #64
    add x3, x3, #64
    subs x1, x1, #1
    b.ne 2b
    ldp x20, x30, [sp], #16
    ret

// Internal Sub B4d: .Lin_mul1_recip_aos1
//   1-stream AoS exact (a_aos * c) mod N -> canonical < N in a_aos (with limbs k..kp-1 zeroed)!
.p2align 4
.Lin_mul1_recip_aos1:
    stp x20, x21, [sp, #-48]!
    stp x22, x23, [sp, #16]
    stp x24, x30, [sp, #32]

    mov x20, x0                      // a_aos
    ldr x21, [x19, #CTX_KP]
    lsr x22, x21, #3                 // K = kp / 8
    ldr x23, [x19, #CTX_TMP_SOA]     // tmp (K + 1 vecs)
    add x24, x22, #2
    add x24, x23, x24, lsl #6        // diff (K + 1 vecs)

    // Step 1: tmp[0..K-1] = a_aos[0..K-1] * c, tmp[K] = [carry_out, 0..0]
    mov x3, x20
    mov x4, x23
    mov x5, x22
    dup z20.d, #0
1:
    ldr z0, [x3]
    mov z1.d, z0.d
    mul z0.d, p0/m, z0.d, z21.d
    umulh z1.d, p0/m, z1.d, z21.d
    KS_ADD_AOS z0, z1, z20
    str z2, [x4]
    add x3, x3, #64
    add x4, x4, #64
    subs x5, x5, #1
    b.ne 1b
    ext z20.b, z20.b, z24.b, #56
    str z20, [x4]

    // Step 2: Estimate quotient q from tmp[k], tmp[k-1], tmp[k-2]
    ldr x6, [x19, #CTX_K]
    add x7, x23, x6, lsl #3
    ld1rd z20.d, p0/z, [x7]
    sub x8, x7, #8
    ld1rd z0.d, p0/z, [x8]
    sub x8, x7, #16
    ld1rd z1.d, p0/z, [x8]

    ldr x9, [x19, #CTX_NLZ]
    cbz x9, .L_m1a_lz0
    mov x10, #64
    sub x10, x10, x9
    dup z4.d, x9
    dup z5.d, x10
    mov z2.d, z20.d
    lsl z2.d, p0/m, z2.d, z4.d
    mov z3.d, z0.d
    lsr z3.d, p0/m, z3.d, z5.d
    orr z2.d, z2.d, z3.d
    lsl z0.d, p0/m, z0.d, z4.d
    lsr z1.d, p0/m, z1.d, z5.d
    orr z3.d, z0.d, z1.d
    b .L_m1a_qest
.L_m1a_lz0:
    mov z2.d, z20.d
    mov z3.d, z0.d
.L_m1a_qest:
    ldr x9, [x19, #CTX_ND1]
    cbz x9, .L_m1a_d1z
    ldr x10, [x19, #CTX_NV1]
    dup z6.d, x10
    mov z4.d, z2.d
    mov z5.d, z2.d
    mul z4.d, p0/m, z4.d, z6.d
    umulh z5.d, p0/m, z5.d, z6.d
    add z7.d, z4.d, z3.d
    cmplo p1.d, p0/z, z7.d, z4.d
    sel z8.d, p1, z26.d, z24.d
    add z22.d, z5.d, z2.d
    add z22.d, z22.d, z8.d
    b .L_m1a_submul
.L_m1a_d1z:
    mov z22.d, z2.d

    // Step 3: diff[0..K] = q * N[0..K], then tmp[0..K] -= diff[0..K]
.L_m1a_submul:
    ldr x3, [x19, #CTX_NLIMBS]
    mov x4, x24
    add x5, x22, #1
    dup z20.d, #0
2:
    ldr z0, [x3]
    mov z1.d, z0.d
    mul z0.d, p0/m, z0.d, z22.d
    umulh z1.d, p0/m, z1.d, z22.d
    KS_ADD_AOS z0, z1, z20
    str z2, [x4]
    add x3, x3, #64
    add x4, x4, #64
    subs x5, x5, #1
    b.ne 2b

    mov x3, x23
    mov x4, x24
    add x5, x22, #1
    dup z18.d, #0
3:
    ldr z0, [x3]
    ldr z1, [x4]
    KS_SUB_AOS z0, z1, z18
    str z4, [x3]
    add x3, x3, #64
    add x4, x4, #64
    subs x5, x5, #1
    b.ne 3b

    // Step 4: 3 branchless canonical subtractions on tmp[0..K]
    mov x0, x23
    add x1, x22, #1
    mov x2, x24
    bl .Lin_cond_sub_aos1_nvecs
    mov x0, x23
    add x1, x22, #1
    mov x2, x24
    bl .Lin_cond_sub_aos1_nvecs
    mov x0, x23
    add x1, x22, #1
    mov x2, x24
    bl .Lin_cond_sub_aos1_nvecs

    // Step 5: Copy tmp[0..K-1] -> a_aos[0..K-1]
    mov x3, x23
    mov x4, x20
    mov x5, x22
4:
    ldr z0, [x3]
    str z0, [x4]
    add x3, x3, #64
    add x4, x4, #64
    subs x5, x5, #1
    b.ne 4b

    ldp x24, x30, [sp, #32]
    ldp x22, x23, [sp, #16]
    ldp x20, x21, [sp], #48
    ret

// Internal Sub B4e: .Lin_mont_mul_b_aos
//   100% AoS-native 1..3-stream lazy Montgomery mul: aos_a[s] = (aos_a[s] * b_aos[s] * R^-1) mod B^kp!
.p2align 4
.Lin_mont_mul_b_aos:
    stp x20, x21, [sp, #-48]!
    stp x22, x23, [sp, #16]
    stp x24, x30, [sp, #32]

    ldr x20, [x19, #CTX_NSTREAMS]
    ldr x21, [x19, #CTX_AOS_A]
    mov x22, x0
    ldr x23, [x19, #CTX_AOS_STRIDE]
    mov x24, #0
1:
    cmp x24, x20
    b.ge 2f
    ldr x0, [x19, #CTX_L_AOS]
    ldr x1, [x19, #CTX_C_AOS]
    mov x2, x21
    mov x3, x22
    bl .Lin_mul_b_raw
    ldr x0, [x19, #CTX_T_SOA]
    ldr x1, [x19, #CTX_L_AOS]
    ldr x2, [x19, #CTX_C_AOS]
    ldr x3, [x19, #CTX_KP]
    lsr x3, x3, #2
    bl .Lin_lc_to_t_aos1
    mov x0, x21
    ldr x1, [x19, #CTX_T_SOA]
    ldr x2, [x19, #CTX_Q_SOA]
    bl .Lin_redc_b1_short
    mov x0, x21
    bl .Lin_sub_if_carry_aos1
    add x21, x21, x23
    add x22, x22, x23
    add x24, x24, #1
    b 1b
2:
    ldp x24, x30, [sp, #32]
    ldp x22, x23, [sp, #16]
    ldp x20, x21, [sp], #48
    ret

// Internal Sub B5: .Lin_from_mont_b_aos
.p2align 4
.Lin_from_mont_b_aos:
    stp x20, x21, [sp, #-48]!
    stp x22, x23, [sp, #16]
    stp x24, x30, [sp, #32]

    ldr x20, [x19, #CTX_NSTREAMS]
    ldr x21, [x19, #CTX_AOS_A]
    ldr x22, [x19, #CTX_AOS_STRIDE]
    mov x23, #0
1:
    cmp x23, x20
    b.ge 4f
    ldr x0, [x19, #CTX_T_SOA]
    ldr x1, [x19, #CTX_KP]
    lsr x1, x1, #3
    mov x2, x21
    mov x3, x1
2:
    ldr z0, [x2]
    str z0, [x0]
    add x2, x2, #64
    add x0, x0, #64
    subs x3, x3, #1
    b.ne 2b
    mov x3, x1
3:
    str z24, [x0]
    add x0, x0, #64
    subs x3, x3, #1
    b.ne 3b
    mov x0, x21
    ldr x1, [x19, #CTX_T_SOA]
    ldr x2, [x19, #CTX_Q_SOA]
    bl .Lin_redc_b1_short
    mov x0, x21
    bl .Lin_cond_sub_aos1_k
    add x21, x21, x22
    add x23, x23, #1
    b 1b
4:
    ldp x24, x30, [sp, #32]
    ldp x22, x23, [sp, #16]
    ldp x20, x21, [sp], #48
    ret

// =========================================================================
// PUBLIC ENTRY 5: _sme_pow_limb_b(const SmeCtx *ctx)
//   100% AoS-native Engine B fused 1..3-stream pow_limb (ZERO wasted lanes, ZERO per-step transpose!)
// =========================================================================
.globl _sme_pow_limb_b
_sme_pow_limb_b:
    SME_ENTER
    ldr x0, [x19, #CTX_X_SOA]
    ldr x1, [x19, #CTX_AOS_A]
    bl .Lin_soa_to_aos

    ldr x20, [x19, #CTX_SCHED_PTR]
    ldr x21, [x19, #CTX_SCHED_LEN]
    ldr x22, [x19, #CTX_AOS_A]
    ldr x23, [x19, #CTX_MULT_TABLE]

.L_plb_step:
    cbz x21, .L_plb_exit
    ldr x24, [x20], #8
    uxtw x25, w24
    lsr x26, x24, #32
    mov x27, x25
.L_plb_sqrs:
    cbz x25, .L_plb_mul
    mov x0, x22
    bl .Lin_mont_mul_b_aos
    sub x25, x25, #1
    b .L_plb_sqrs
.L_plb_mul:
    mov w9, #0xffffffff
    cmp w26, w9
    b.eq .L_plb_next
    add x28, x23, x26, lsl #6
    mov x25, #0
.L_plb_ms:
    ldr x9, [x19, #CTX_NSTREAMS]
    cmp x25, x9
    b.ge .L_plb_next
    ldr x9, [x19, #CTX_AOS_STRIDE]
    mul x9, x25, x9
    add x24, x22, x9
    cbz x27, .L_plb_do_m1
    dup z20.d, #0
    mov x0, x24
    bl .Lin_cond_sub_aos1_k
    ldr x9, [x19, #CTX_NLZ]
    cmp x9, #1
    b.ne .L_plb_do_m1
    ldr x9, [x19, #CTX_K]
    ldr x10, [x19, #CTX_KP]
    cmp x9, x10
    b.ne .L_plb_do_m1
    dup z20.d, #0
    mov x0, x24
    bl .Lin_cond_sub_aos1_k
    dup z20.d, #0
    mov x0, x24
    bl .Lin_cond_sub_aos1_k
.L_plb_do_m1:
    add x9, x28, x25, lsl #3
    ld1rd z21.d, p0/z, [x9]
    mov x0, x24
    bl .Lin_mul1_recip_aos1
    add x25, x25, #1
    b .L_plb_ms
.L_plb_next:
    sub x21, x21, #1
    b .L_plb_step

.L_plb_exit:
    bl .Lin_from_mont_b_aos
    ldr x0, [x19, #CTX_AOS_A]
    ldr x1, [x19, #CTX_X_SOA]
    bl .Lin_aos_to_soa
    SME_EXIT

.p2align 4
.Lin_unpack_tab_b:
    ldr x2, [x19, #CTX_NSTREAMS]
    ldr x3, [x19, #CTX_KP]
    lsr x3, x3, #3
    ldr x4, [x19, #CTX_AOS_STRIDE]
1:
    mov x5, x0
    mov x6, x3
2:
    ldr z0, [x1]
    str z0, [x5]
    add x1, x1, #64
    add x5, x5, #64
    subs x6, x6, #1
    b.ne 2b
    add x0, x0, x4
    subs x2, x2, #1
    b.ne 1b
    ret

.p2align 4
.Lin_pack_tab_b:
    ldr x2, [x19, #CTX_NSTREAMS]
    ldr x3, [x19, #CTX_KP]
    lsr x3, x3, #3
    ldr x4, [x19, #CTX_AOS_STRIDE]
1:
    mov x5, x1
    mov x6, x3
2:
    ldr z0, [x5]
    str z0, [x0]
    add x5, x5, #64
    add x0, x0, #64
    subs x6, x6, #1
    b.ne 2b
    add x1, x1, x4
    subs x2, x2, #1
    b.ne 1b
    ret

// =========================================================================
// PUBLIC ENTRY 6: _sme_pow_wide_b(const SmeCtx *ctx)
//   100% AoS-native Engine B fused 1..3-stream pow_wide (ZERO wasted lanes, ZERO per-step transpose!)
// =========================================================================
.globl _sme_pow_wide_b
_sme_pow_wide_b:
    SME_ENTER
    ldr x0, [x19, #CTX_X_SOA]
    ldr x1, [x19, #CTX_AOS_A]
    bl .Lin_soa_to_aos
    ldr x0, [x19, #CTX_Y_SOA]
    ldr x1, [x19, #CTX_AOS_B]
    bl .Lin_soa_to_aos

    ldr x20, [x19, #CTX_KP]
    ldr x9, [x19, #CTX_NSTREAMS]
    mul x21, x20, x9
    lsl x21, x21, #3                 // tab_entry_bytes = S * kp * 8
    ldr x22, [x19, #CTX_MULT_TABLE]
    ldr x23, [x19, #CTX_AOS_A]
    ldr x24, [x19, #CTX_AOS_B]
    ldr x25, [x19, #CTX_AUX_LEN]

    mov x0, x24
    bl .Lin_mont_mul_b_aos
    mov x0, x22
    mov x1, x23
    bl .Lin_pack_tab_b

    cmp x25, #1
    b.le .L_pwb_run
    mov x0, x23
    bl .Lin_mont_mul_b_aos
    ldr x2, [x19, #CTX_NSTREAMS]
    lsr x3, x20, #3
    ldr x4, [x19, #CTX_AOS_STRIDE]
    mov x5, x23
    mov x6, x24
1:
    mov x7, x5
    mov x8, x6
    mov x9, x3
2:
    ldr z0, [x7]
    str z0, [x8]
    add x7, x7, #64
    add x8, x8, #64
    subs x9, x9, #1
    b.ne 2b
    add x5, x5, x4
    add x6, x6, x4
    subs x2, x2, #1
    b.ne 1b

    mov x0, x23
    mov x1, x22
    bl .Lin_unpack_tab_b
    mov x26, #1
    mov x27, x22
.L_pwb_tab:
    cmp x26, x25
    b.ge .L_pwb_run
    mov x0, x24
    bl .Lin_mont_mul_b_aos
    add x27, x27, x21
    mov x0, x27
    mov x1, x23
    bl .Lin_pack_tab_b
    add x26, x26, #1
    b .L_pwb_tab

.L_pwb_run:
    ldr x25, [x19, #CTX_SCHED_PTR]
    ldr x26, [x19, #CTX_SCHED_LEN]
    ldr x27, [x25], #8
    lsr x9, x27, #32
    mul x9, x9, x21
    add x1, x22, x9
    mov x0, x23
    bl .Lin_unpack_tab_b
    sub x26, x26, #1

.L_pwb_step:
    cbz x26, .L_pwb_exit
    ldr x27, [x25], #8
    uxtw x28, w27
    lsr x20, x27, #32
.L_pwb_sqrs:
    cbz x28, .L_pwb_mul
    mov x0, x23
    bl .Lin_mont_mul_b_aos
    sub x28, x28, #1
    b .L_pwb_sqrs
.L_pwb_mul:
    mov w9, #0xffffffff
    cmp w20, w9
    b.eq .L_pwb_next
    mul x9, x20, x21
    add x1, x22, x9
    mov x0, x24
    bl .Lin_unpack_tab_b
    mov x0, x24
    bl .Lin_mont_mul_b_aos
.L_pwb_next:
    sub x26, x26, #1
    b .L_pwb_step

.L_pwb_exit:
    bl .Lin_from_mont_b_aos
    ldr x0, [x19, #CTX_AOS_A]
    ldr x1, [x19, #CTX_X_SOA]
    bl .Lin_aos_to_soa
    SME_EXIT
