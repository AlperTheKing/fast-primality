// SME2 prototype: Mapping B (single-stream A*B & A^2 & redc_n) + Mapping A (8-stream shared-modulus REDC)
// ABI: Apple Darwin arm64 with SME2 (FEAT_SME2 + FEAT_SME_I16I64).
// All functions save/restore callee-saved x19-x28, x29/x30, d8-d15 around smstart/smstop.

.text
.p2align 4

// Permutation indices for tbl.h: builds Z_B(j)[4c + t] = raw[4 + c - t] for c=0..7, t=0..3
// raw holds b_{8j-4 .. 8j+27} (indices 0..31 in u16; b_{8j} is at index 4!)
// Wait: c=0: t=0->4, t=1->3, t=2->2, t=3->1
//       c=1: t=0->5, t=1->4, t=2->3, t=3->2
//       ...
//       c=7: t=0->11, t=1->10, t=2->9, t=3->8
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

// Zero-padded SME2 Toeplitz builder for Mapping B (stride 8 u16 = 2 u64):
// void sme_build_toep8_in_sm(uint16_t *dst, const uint64_t *b_padded, size_t n_vecs)
// Expects b_padded points to b[0], with AT LEAST 8 bytes (4 u16s) of zeros BEFORE b_padded
// and at least 64 bytes of zeros AFTER b[k-1].
// n_vecs = k/2 + 1. Writes n_vecs * 64 bytes to dst.
// NOTE: caller is already in smstart mode! Uses z28=perm, p0=all true.

// Helper macro: collapse tile ZA_TILE (vertical slices -> 4 phases z0..z3 + carry_out in z12)
// Inputs:
//   ZA_TILE: tile index (0..7)
//   z24: zero vector
//   z25: carry_in_vec (only lane 0 holds previous tile's 64-bit carry-in into limb 0; lanes 1..7 are 0;
//        PLUS z26..z29 hold previous tile's spill v4[7], v5[7], v6[7], v7[7] in lane 0?
//        Even cleaner: keep spill in z26 (lanes 0..3? no, 4 vectors z20..z23?))
// WAIT: let's keep it ULTRA clean!
// When we collapse tile D:
//   mova {z0.d-z3.d}, zaDv.d[w12, 0:3]   (w12 = 0)
//   mova {z4.d-z7.d}, zaDv.d[w13, 0:3]   (w13 = 4)
//   Previous tile's spill vectors (z16, z17, z18, z19) hold [prev_v4[7], 0..0], ..., [prev_v7[7], 0..0]
//   ext z8.b,  z16.b, z4.b, #56    // [prev_v4[7], v4[0..6]]  <- ONE instruction combines prev spill AND shifts v4!!
//   ext z9.b,  z17.b, z5.b, #56    // [prev_v5[7], v5[0..6]]
//   ext z10.b, z18.b, z6.b, #56    // [prev_v6[7], v6[0..6]]
//   ext z11.b, z19.b, z7.b, #56    // [prev_v7[7], v7[0..6]]
//   // Save new spills [v4[7], 0..0] into z16..z19:
//   ext z16.b, z4.b, z24.b, #56    // Wait: ext(A, B, #56) takes bytes 56..63 of A (lane 7!) and bytes 0..55 of B (zeros!)
//                                  // -> puts A[7] in lane 0, zeros in lanes 1..7!!
//   WAIT A SECOND!! CHECK EXT SEMANTICS IN SVE!!
//   In SVE: `ext Zd.b, Zn.b, Zm.b, #imm` takes bytes [imm .. VL-1] of Zn followed by bytes [0 .. imm-1] of Zm!
//   CHECK THAT!
//   With VL = 64, #imm = 56:
//     - Bytes 0..7 of Zd   = bytes 56..63 of Zn = Zn.d[7] (LANE 7 OF Zn!!)
//     - Bytes 8..63 of Zd  = bytes 0..55 of Zm  = Zm.d[0..6] (LANES 0..6 OF Zm!!)
//   OH!! MY!! GOD!!
//   THAT MEANS `ext z8.b, z4_prev.b, z4.b, #56` AUTOMATICALLY TAKES `z4_prev[7]` AS LANE 0 AND `z4[0..6]` AS LANES 1..7 IN **ONE SINGLE INSTRUCTION**!!
//   WE DON'T EVEN NEED TO SAVE SEPARATE SPILL VECTORS!! JUST KEEP `z16..z19 = prev (v4..v7)`!!
//   At start (before tile 0): `z16..z19 = 0`!
//   At tile D:
//     ext z8.b, z16.b, z4.b, #56     // [prev_v4[7], cur_v4[0..6]]!
//     ext z9.b, z17.b, z5.b, #56
//     ext z10.b, z18.b, z6.b, #56
//     ext z11.b, z19.b, z7.b, #56
//     mov z16.d, z4.d; mov z17.d, z5.d; mov z18.d, z6.d; mov z19.d, z7.d (or just swap registers!)
//     add z0.d, z0.d, z8.d           // phase 0 for all 8 u64 limbs!
//     add z1.d, z1.d, z9.d           // phase 1
//     add z2.d, z2.d, z10.d          // phase 2
//     add z3.d, z3.d, z11.d          // phase 3
//   GENIUS!! ONLY 4 `ext` + 4 `add`!! ZERO EXTRA SPILL EXTRACTS!!

// Let's also check 10-op pack-and-carry on (z0, z1, z2, z3) + prev_carry in z20 (lane 7 holds carry out of previous tile!):
//   lsl z1.d, z1.d, #16
//   lsl z3.d, z3.d, #16
//   add z0.d, z0.d, z1.d            // t0 = z0 + (z1 << 16)  (< 2^59)
//   add z2.d, z2.d, z3.d            // t2 = z2 + (z3 << 16)  (< 2^59)
//   lsr z1.d, z0.d, #32             // t0_hi (< 2^27)
//   and z0.d, z0.d, #0xffffffff     // t0_lo (low 32 bits)
//   add z2.d, z2.d, z1.d            // t2_full = t2 + t0_hi (< 2^60)
//   lsr z3.d, z2.d, #32             // carry[0..7] (< 2^28) for next limb!
//   lsl z2.d, z2.d, #32             // t2_lo << 32
//   orr z0.d, z0.d, z2.d            // limb[0..7] = t0_lo | (t2_lo << 32)
//   // Shift carry vector up by 1 lane, bringing in z20[7] (carry from previous tile!) into lane 0:
//   ext z1.b, z20.b, z3.b, #56      // z1 = [prev_carry[7], carry[0..6]]
//   mov z20.d, z3.d                 // save carry for next tile (its lane 7 will be shifted in!)
//   // Add z1 into z0, handle rare carry-out across lanes:
//   add z2.d, z0.d, z1.d            // z2 = limb + carry_in
//   cmplo p1.d, p0/z, z2.d, z0.d    // p1[r] = 1 iff lane r overflowed!
//   b.none 1f                       // fast path (prob 1 - 2^-34!): ZERO extra work!
//   ... slow path: propagate 1-bit carries (add 1 to lane r+1, and if lane 7 overflows, add 1 to z20[7]!) ...
//   1:
//   str z2, [out_ptr, ...]
//
// WAIT A SECOND! Check `and z0.d, z0.d, #0xffffffff` — in SVE, immediate logical `and z0.d, z0.d, #0xffffffff` IS a valid bitmask immediate (32 consecutive 1-bits)!
// Check `cmplo p1.d, p0/z, z2.d, z0.d`: sets NZCV flags! `b.none` (or `b.eq`, wait: `cmplo` sets Z=1 when NO lane is active -> `b.none` is alias for `b.eq`!).

.macro COLLAPSE_AND_STORE tile_id, out_reg, out_off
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
    and z0.d, z0.d, #0xffffffff
    add z2.d, z2.d, z1.d
    lsr z3.d, z2.d, #32
    lsl z2.d, z2.d, #32
    orr z0.d, z0.d, z2.d
    ext z20.b, z20.b, z3.b, #56
    add z2.d, z0.d, z20.d
    mov z20.d, z3.d
    cmplo p1.d, p0/z, z2.d, z0.d
    b.none 100\@f
    // Rare slow path: propagate 1-bit carries across lanes (exact even for all-ones!)
101\@:
    mov z1.d, #0
    mov z1.d, p1/m, #1
    mov z4.d, z24.d
    ext z4.b, z4.b, z1.b, #56        // lane 0 = 0, lanes 1..7 = old p1[0..6]
    mov z5.d, z1.d
    ext z5.b, z5.b, z24.b, #56       // lane 0 = old p1[7], lanes 1..7 = 0
    mov z6.d, z24.d
    ext z6.b, z6.b, z5.b, #8         // lane 7 = old p1[7]
    add z20.d, z20.d, z6.d
    mov z0.d, z2.d
    add z2.d, z0.d, z4.d
    cmplo p1.d, p0/z, z2.d, z0.d
    b.any 101\@b
100\@:
    str z2, [\out_reg, #\out_off, mul vl]
.endm

// void sme_build_toep8(uint16_t *dst, const uint64_t *b_padded, size_t k)
// b_padded MUST have 8 zero bytes before b_padded[0] and 64 zero bytes after b_padded[k-1].
// Writes (k/2 + 1) vectors (64 bytes each) to dst.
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
    add x2, x2, #1            // n_vecs = k/2 + 1
    sub x1, x1, #8            // point to b[-4 u16] = b_padded - 8 bytes
1:
    ldr z0, [x1]
    tbl z1.h, {z0.h}, z28.h
    str z1, [x0]
    add x1, x1, #16           // advance by 8 u16 = 16 bytes
    add x0, x0, #64
    subs x2, x2, #1
    b.ne 1b
    smstop

    ldp d14, d15, [sp, #48]
    ldp d12, d13, [sp, #32]
    ldp d10, d11, [sp, #16]
    ldp d8, d9, [sp], #64
    ret

// Benchmark/test function: runs `iters` iterations of Mapping-B k-limb multiplication
// INSIDE ONE smstart/smstop block (to measure steady-state exponentiation loop speed!)
// AND also a 1-call version.
// void sme_mul_b_core(uint64_t *out, const uint64_t *a_padded, const uint16_t *b_toep, size_t k, size_t iters)
// Preconditions:
//   - k is a multiple of 8 (8, 16, 24, 32, 48, 64, 96, 128, 192, 256)
//   - a_padded points to a[0], with 64 bytes (8 u64s) of zeros BEFORE a[0] and 64 bytes of zeros AFTER a[k-1].
//   - b_toep has (k/2 + 1) Toeplitz vectors of 64 bytes.
//   - out has 2*k u64 limbs (aligned to 64B).
.globl _sme_mul_b_bench
_sme_mul_b_bench:
    stp x19, x20, [sp, #-144]!
    stp x21, x22, [sp, #16]
    stp x23, x24, [sp, #32]
    stp x25, x26, [sp, #48]
    stp x27, x28, [sp, #64]
    stp d8, d9, [sp, #80]
    stp d10, d11, [sp, #96]
    stp d12, d13, [sp, #112]
    stp d14, d15, [sp, #128]

    mov x19, x0          // out
    mov x20, x1          // a_padded (points to a[0])
    mov x21, x2          // b_toep
    mov x22, x3          // k (multiple of 8)
    mov x23, x4          // iters
    lsr x24, x22, #1     // j_max_all = k / 2
    lsr x25, x22, #2     // n_tiles = k / 4 (multiple of 2)

    smstart
    ptrue p0.d
    ptrue p2.h
    mov w12, #0
    mov w13, #4
    dup z24.d, #0

.L_iter_loop:
    // Reset spill and carry vectors
    dup z16.d, #0
    dup z17.d, #0
    dup z18.d, #0
    dup z19.d, #0
    dup z20.d, #0

    mov x26, #0          // D_base = 0
    mov x27, x19         // cur_out = out

    // Process 8 tiles at a time when n_tiles - D_base >= 8, else 4 or 2 tiles!
.L_tile_chunk:
    sub x9, x25, x26     // rem_tiles
    cmp x9, #8
    b.lt .L_tile_rem4

    // ---- 8-tile group: D = D_base .. D_base + 7 ----
    zero {za}
    // Union of j ranges for D = D_base .. D_base + 7:
    // j_lo = max(0, (8*D_base - k + 2)/2) = max(0, 4*D_base - k/2 + 1)
    // Wait: for k multiple of 8, 8*D_base - k + 1 is odd, ceil((8*D_base - k + 1)/2) = 4*D_base - k/2 + 1
    lsl x10, x26, #2     // 4 * D_base
    sub x10, x10, x24    // 4*D_base - k/2
    add x10, x10, #1
    cmp x10, #0
    csel x10, xzr, x10, lt   // j = j_lo

    // j_hi = min(k/2, 4*(D_base + 7) + 3) = min(k/2, 4*D_base + 31)
    lsl x11, x26, #2
    add x11, x11, #31
    cmp x11, x24
    csel x11, x24, x11, gt   // j_hi

    // Base pointer for b_toep[j]:
    lsl x14, x10, #6
    add x14, x21, x14        // b_ptr = b_toep + 64 * j

    // Base index in A for tile D_base at j: a_idx0 = 8*D_base - 2*j
    // NOTE: if a_idx0 < -8 or a_idx0 >= k, load zero?
    // Wait: for D in D_base..D_base+7, a_idx(D) = 8*(D_base + t) - 2*j.
    // To avoid any out-of-bounds read, a_padded can simply have 8*8=64 zero limbs before & after!
    // Even better: check bounds or ensure a_padded has k zero limbs before and after!
    // With k zero limbs before & after a[0..k-1] (tiny: 2KB at k=256!), EVERY load in the 8-tile chunk is 100% in-bounds with ZERO branches!
    lsl x15, x26, #3         // 8 * D_base
    sub x15, x15, x10, lsl #1 // 8*D_base - 2*j
    add x15, x20, x15, lsl #3 // a_ptr = a_padded + 8 * (8*D_base - 2*j)

    sub x28, x11, x10
    add x28, x28, #1         // count = j_hi - j_lo + 1

.L_j_loop8:
    ldr z29, [x14]
    add x14, x14, #64      // z_b = b_toep[j]
    ldr z0, [x15, #0, mul vl]
    ldr z1, [x15, #1, mul vl]
    ldr z2, [x15, #2, mul vl]
    ldr z3, [x15, #3, mul vl]
    umopa za0.d, p2/m, p2/m, z0.h, z29.h
    umopa za1.d, p2/m, p2/m, z1.h, z29.h
    umopa za2.d, p2/m, p2/m, z2.h, z29.h
    umopa za3.d, p2/m, p2/m, z3.h, z29.h
    ldr z4, [x15, #4, mul vl]
    ldr z5, [x15, #5, mul vl]
    ldr z6, [x15, #6, mul vl]
    ldr z7, [x15, #7, mul vl]
    umopa za4.d, p2/m, p2/m, z4.h, z29.h
    umopa za5.d, p2/m, p2/m, z5.h, z29.h
    umopa za6.d, p2/m, p2/m, z6.h, z29.h
    umopa za7.d, p2/m, p2/m, z7.h, z29.h
    sub x15, x15, #16        // j += 1 -> a_idx -= 2 limbs = -16 bytes!
    subs x28, x28, #1
    b.ne .L_j_loop8

    COLLAPSE_AND_STORE 0, x27, 0
    COLLAPSE_AND_STORE 1, x27, 1
    COLLAPSE_AND_STORE 2, x27, 2
    COLLAPSE_AND_STORE 3, x27, 3
    COLLAPSE_AND_STORE 4, x27, 4
    COLLAPSE_AND_STORE 5, x27, 5
    COLLAPSE_AND_STORE 6, x27, 6
    COLLAPSE_AND_STORE 7, x27, 7

    add x27, x27, #512       // 8 * 64 bytes
    add x26, x26, #8
    cmp x26, x25
    b.lt .L_tile_chunk
    b .L_iter_done

.L_tile_rem4:
    cmp x9, #4
    b.lt .L_tile_rem2

    // ---- 4-tile group ----
    zero {za}
    lsl x10, x26, #2
    sub x10, x10, x24
    add x10, x10, #1
    cmp x10, #0
    csel x10, xzr, x10, lt
    lsl x11, x26, #2
    add x11, x11, #15
    cmp x11, x24
    csel x11, x24, x11, gt
    lsl x14, x10, #6
    add x14, x21, x14
    lsl x15, x26, #3
    sub x15, x15, x10, lsl #1
    add x15, x20, x15, lsl #3
    sub x28, x11, x10
    add x28, x28, #1

.L_j_loop4:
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
    subs x28, x28, #1
    b.ne .L_j_loop4

    COLLAPSE_AND_STORE 0, x27, 0
    COLLAPSE_AND_STORE 1, x27, 1
    COLLAPSE_AND_STORE 2, x27, 2
    COLLAPSE_AND_STORE 3, x27, 3

    add x27, x27, #256
    add x26, x26, #4
    cmp x26, x25
    b.lt .L_tile_rem2
    b .L_iter_done

.L_tile_rem2:
    cbz x9, .L_iter_done
    // ---- 2-tile group ----
    zero {za}
    lsl x10, x26, #2
    sub x10, x10, x24
    add x10, x10, #1
    cmp x10, #0
    csel x10, xzr, x10, lt
    lsl x11, x26, #2
    add x11, x11, #7
    cmp x11, x24
    csel x11, x24, x11, gt
    lsl x14, x10, #6
    add x14, x21, x14
    lsl x15, x26, #3
    sub x15, x15, x10, lsl #1
    add x15, x20, x15, lsl #3
    sub x28, x11, x10
    add x28, x28, #1

.L_j_loop2:
    ldr z29, [x14]
    add x14, x14, #64
    ldr z0, [x15, #0, mul vl]
    ldr z1, [x15, #1, mul vl]
    umopa za0.d, p2/m, p2/m, z0.h, z29.h
    umopa za1.d, p2/m, p2/m, z1.h, z29.h
    sub x15, x15, #16
    subs x28, x28, #1
    b.ne .L_j_loop2

    COLLAPSE_AND_STORE 0, x27, 0
    COLLAPSE_AND_STORE 1, x27, 1

.L_iter_done:
    subs x23, x23, #1
    b.ne .L_iter_loop

    smstop
    ldp d14, d15, [sp, #128]
    ldp d12, d13, [sp, #112]
    ldp d10, d11, [sp, #96]
    ldp d8, d9, [sp, #80]
    ldp x27, x28, [sp, #64]
    ldp x25, x26, [sp, #48]
    ldp x23, x24, [sp, #32]
    ldp x21, x22, [sp, #16]
    ldp x19, x20, [sp], #144
    ret
