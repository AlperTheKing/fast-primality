// SME2 micro-probe routines for sme_probe.c. Darwin AArch64.
// Assemble with: clang -c -march=armv8.5-a+sme2+sme-i16i64+sme-f64f64 sme_probe.S
// Every routine that enters streaming mode saves d8-d15 itself, because
// SMSTART/SMSTOP leave the vector registers in an unknown state.

    .text

.macro SAVE_FP
    stp d8, d9, [sp, #-64]!
    stp d10, d11, [sp, #16]
    stp d12, d13, [sp, #32]
    stp d14, d15, [sp, #48]
.endm

.macro RESTORE_FP
    ldp d10, d11, [sp, #16]
    ldp d12, d13, [sp, #32]
    ldp d14, d15, [sp, #48]
    ldp d8, d9, [sp], #64
.endm

.macro SETUP_Z
    zero {za}
    ptrue p0.h
    ptrue p1.d
    mov z0.h, #3
    mov z1.h, #5
    mov z2.h, #7
    mov z3.h, #9
    mov z4.d, #1
    mov z5.d, #2
    mov z6.d, #3
    mov z7.d, #4
.endm

// uint64_t probe_svl_bytes(void): streaming vector length in bytes
    .globl _probe_svl_bytes
    .p2align 4
_probe_svl_bytes:
    rdsvl x0, #1
    ret

// void probe_umopa_tp(uint64_t iters): 8 UMOPA (u16 x u16 -> u64) per iteration, one per ZA tile (independent)
    .globl _probe_umopa_tp
    .p2align 4
_probe_umopa_tp:
    SAVE_FP
    smstart
    SETUP_Z
    .p2align 4
1:  umopa za0.d, p0/m, p0/m, z0.h, z1.h
    umopa za1.d, p0/m, p0/m, z1.h, z2.h
    umopa za2.d, p0/m, p0/m, z2.h, z3.h
    umopa za3.d, p0/m, p0/m, z3.h, z0.h
    umopa za4.d, p0/m, p0/m, z0.h, z2.h
    umopa za5.d, p0/m, p0/m, z1.h, z3.h
    umopa za6.d, p0/m, p0/m, z2.h, z0.h
    umopa za7.d, p0/m, p0/m, z3.h, z1.h
    subs x0, x0, #1
    b.ne 1b
    smstop
    RESTORE_FP
    ret

// void probe_umopa_lat(uint64_t iters): 8 UMOPA per iteration, all into the same tile (dependent chain)
    .globl _probe_umopa_lat
    .p2align 4
_probe_umopa_lat:
    SAVE_FP
    smstart
    SETUP_Z
    .p2align 4
1:  umopa za0.d, p0/m, p0/m, z0.h, z1.h
    umopa za0.d, p0/m, p0/m, z1.h, z2.h
    umopa za0.d, p0/m, p0/m, z2.h, z3.h
    umopa za0.d, p0/m, p0/m, z3.h, z0.h
    umopa za0.d, p0/m, p0/m, z0.h, z2.h
    umopa za0.d, p0/m, p0/m, z1.h, z3.h
    umopa za0.d, p0/m, p0/m, z2.h, z0.h
    umopa za0.d, p0/m, p0/m, z3.h, z1.h
    subs x0, x0, #1
    b.ne 1b
    smstop
    RESTORE_FP
    ret

// void probe_fmopa_tp(uint64_t iters): 8 FMOPA (f64) per iteration, one per ZA tile
    .globl _probe_fmopa_tp
    .p2align 4
_probe_fmopa_tp:
    SAVE_FP
    smstart
    SETUP_Z
    scvtf z4.d, p1/m, z4.d
    scvtf z5.d, p1/m, z5.d
    scvtf z6.d, p1/m, z6.d
    scvtf z7.d, p1/m, z7.d
    .p2align 4
1:  fmopa za0.d, p1/m, p1/m, z4.d, z5.d
    fmopa za1.d, p1/m, p1/m, z5.d, z6.d
    fmopa za2.d, p1/m, p1/m, z6.d, z7.d
    fmopa za3.d, p1/m, p1/m, z7.d, z4.d
    fmopa za4.d, p1/m, p1/m, z4.d, z6.d
    fmopa za5.d, p1/m, p1/m, z5.d, z7.d
    fmopa za6.d, p1/m, p1/m, z6.d, z4.d
    fmopa za7.d, p1/m, p1/m, z7.d, z5.d
    subs x0, x0, #1
    b.ne 1b
    smstop
    RESTORE_FP
    ret

// void probe_sve_add_tp(uint64_t iters): 8 independent streaming-SVE vector adds per iteration
    .globl _probe_sve_add_tp
    .p2align 4
_probe_sve_add_tp:
    SAVE_FP
    smstart
    SETUP_Z
    mov z16.d, #1
    .p2align 4
1:  add z20.d, z4.d, z16.d
    add z21.d, z5.d, z16.d
    add z22.d, z6.d, z16.d
    add z23.d, z7.d, z16.d
    add z24.d, z4.d, z5.d
    add z25.d, z5.d, z6.d
    add z26.d, z6.d, z7.d
    add z27.d, z7.d, z4.d
    subs x0, x0, #1
    b.ne 1b
    smstop
    RESTORE_FP
    ret

// void probe_sve_add_lat(uint64_t iters): 8 dependent streaming-SVE vector adds per iteration
    .globl _probe_sve_add_lat
    .p2align 4
_probe_sve_add_lat:
    SAVE_FP
    smstart
    SETUP_Z
    mov z16.d, #1
    .p2align 4
1:  add z4.d, z4.d, z16.d
    add z4.d, z4.d, z16.d
    add z4.d, z4.d, z16.d
    add z4.d, z4.d, z16.d
    add z4.d, z4.d, z16.d
    add z4.d, z4.d, z16.d
    add z4.d, z4.d, z16.d
    add z4.d, z4.d, z16.d
    subs x0, x0, #1
    b.ne 1b
    smstop
    RESTORE_FP
    ret

// void probe_smstart_stop(uint64_t iters): one SMSTART + SMSTOP pair per iteration
    .globl _probe_smstart_stop
    .p2align 4
_probe_smstart_stop:
    SAVE_FP
    .p2align 4
1:  smstart
    smstop
    subs x0, x0, #1
    b.ne 1b
    RESTORE_FP
    ret

// void probe_mul_tp(uint64_t iters): 8 independent scalar 64x64 multiplies per iteration (no streaming mode)
    .globl _probe_mul_tp
    .p2align 4
_probe_mul_tp:
    mov x9, #0x1234
    movk x9, #0x5678, lsl #16
    mov x10, #0x9abc
    .p2align 4
1:  mul x1, x9, x10
    mul x2, x9, x10
    mul x3, x9, x10
    mul x4, x9, x10
    mul x5, x9, x10
    mul x6, x9, x10
    mul x7, x9, x10
    mul x8, x9, x10
    subs x0, x0, #1
    b.ne 1b
    ret

// void probe_mul_lat(uint64_t iters): 8 dependent scalar multiplies per iteration
    .globl _probe_mul_lat
    .p2align 4
_probe_mul_lat:
    mov x9, #3
    mov x1, #1
    .p2align 4
1:  mul x1, x1, x9
    mul x1, x1, x9
    mul x1, x1, x9
    mul x1, x1, x9
    mul x1, x1, x9
    mul x1, x1, x9
    mul x1, x1, x9
    mul x1, x1, x9
    subs x0, x0, #1
    b.ne 1b
    ret
