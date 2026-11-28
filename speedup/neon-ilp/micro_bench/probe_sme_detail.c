#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <libproc.h>
#include <unistd.h>

static uint64_t cyc(void){ struct rusage_info_v4 i; proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t*)&i); return i.ri_cycles; }
#define REP4(x) x x x x
#define VC "v0","v1","v2","v3","v4","v5","v6","v7","v8","v9","v10","v11","v12","v13","v14","v15","v16","v17","v18","v19","v20","v21","v22","v23","v24","v25","v26","v27","v28","v29","v30","v31"

static uint64_t buf[1024] __attribute__((aligned(256)));

int main(void) {
    const long N = 40000000;
    uint64_t c0, c1;

    // 1. Fixed: NEON umlal.2d + scalar mul/umulh simultaneously (8 independent scalar chains + 8 independent NEON chains!)
    c0 = cyc();
    __asm__ volatile(
        "movi v16.4s, #3\n movi v17.4s, #5\n"
        "mov x10, #3\n mov x11, #5\n mov x12, #7\n mov x13, #9\n"
        "mov x14, #11\n mov x15, #13\n mov x16, #17\n mov x17, #19\n mov x8, #23\n"
        "mov x9, %0\n 1:\n"
        REP4(
            "umlal v0.2d, v16.2s, v17.2s\n mul x10, x10, x8\n"
            "umlal v1.2d, v16.2s, v17.2s\n umulh x11, x11, x8\n"
            "umlal v2.2d, v16.2s, v17.2s\n mul x12, x12, x8\n"
            "umlal v3.2d, v16.2s, v17.2s\n umulh x13, x13, x8\n"
            "umlal v4.2d, v16.2s, v17.2s\n mul x14, x14, x8\n"
            "umlal v5.2d, v16.2s, v17.2s\n umulh x15, x15, x8\n"
            "umlal v6.2d, v16.2s, v17.2s\n mul x16, x16, x8\n"
            "umlal v7.2d, v16.2s, v17.2s\n umulh x17, x17, x8\n"
        )
        "subs x9, x9, #1\n b.ne 1b\n"
        :: "r"(N/8) : "x8","x9","x10","x11","x12","x13","x14","x15","x16","x17","cc", VC);
    c1 = cyc();
    printf("NEON umlal (8 indep) + scalar mul/umulh (8 indep): %.3f cyc per pair\n",
           (double)(c1-c0)/(N/8*32.0));

    // 2. Fixed: NEON umlal.2d (2 per cycle?) + 3 scalar mul/umulh (3:2 ratio -> 12 scalar + 8 neon per iter)
    c0 = cyc();
    __asm__ volatile(
        "movi v16.4s, #3\n movi v17.4s, #5\n"
        "mov x10, #3\n mov x11, #5\n mov x12, #7\n mov x13, #9\n"
        "mov x14, #11\n mov x15, #13\n mov x16, #17\n mov x17, #19\n"
        "mov x0, #21\n mov x1, #23\n mov x2, #25\n mov x3, #27\n mov x8, #29\n"
        "mov x9, %0\n 1:\n"
        REP4(
            "umlal v0.2d, v16.2s, v17.2s\n mul x10, x10, x8\n umulh x11, x11, x8\n"
            "umlal v1.2d, v16.2s, v17.2s\n mul x12, x12, x8\n"
            "umlal v2.2d, v16.2s, v17.2s\n umulh x13, x13, x8\n mul x14, x14, x8\n"
            "umlal v3.2d, v16.2s, v17.2s\n umulh x15, x15, x8\n"
            "umlal v4.2d, v16.2s, v17.2s\n mul x16, x16, x8\n umulh x17, x17, x8\n"
            "umlal v5.2d, v16.2s, v17.2s\n mul x0, x0, x8\n"
            "umlal v6.2d, v16.2s, v17.2s\n umulh x1, x1, x8\n mul x2, x2, x8\n"
            "umlal v7.2d, v16.2s, v17.2s\n umulh x3, x3, x8\n"
        )
        "subs x9, x9, #1\n b.ne 1b\n"
        :: "r"(N/8) : "x0","x1","x2","x3","x8","x9","x10","x11","x12","x13","x14","x15","x16","x17","cc", VC);
    c1 = cyc();
    printf("NEON 8x umlal + 12x scalar mul/umulh: %.3f cyc per (8 umlal + 12 scalar) -> %.2f eq 64x64/cyc\n",
           (double)(c1-c0)/(N/8*4.0), (4.0 + 6.0)/((double)(c1-c0)/(N/8*4.0)));

    // 3. Fixed: SME UMOPA (4 tiles) + 12x scalar mul/umulh simultaneously!
    c0 = cyc();
    __asm__ volatile(
        "smstart\n ptrue p0.h\n zero {za}\n dup z0.h, #3\n dup z1.h, #5\n"
        "mov x10, #3\n mov x11, #5\n mov x12, #7\n mov x13, #9\n"
        "mov x14, #11\n mov x15, #13\n mov x16, #17\n mov x17, #19\n"
        "mov x0, #21\n mov x1, #23\n mov x2, #25\n mov x3, #27\n mov x8, #29\n"
        "mov x9, %0\n 1:\n"
        REP4(
            "umopa za0.d, p0/m, p0/m, z0.h, z1.h\n mul x10, x10, x8\n umulh x11, x11, x8\n mul x12, x12, x8\n"
            "umopa za1.d, p0/m, p0/m, z0.h, z1.h\n umulh x13, x13, x8\n mul x14, x14, x8\n umulh x15, x15, x8\n"
            "umopa za2.d, p0/m, p0/m, z0.h, z1.h\n mul x16, x16, x8\n umulh x17, x17, x8\n mul x0, x0, x8\n"
            "umopa za3.d, p0/m, p0/m, z0.h, z1.h\n umulh x1, x1, x8\n mul x2, x2, x8\n umulh x3, x3, x8\n"
        )
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/8) : "x0","x1","x2","x3","x8","x9","x10","x11","x12","x13","x14","x15","x16","x17","cc","memory", VC);
    c1 = cyc();
    printf("SME 4x UMOPA + 12x scalar mul/umulh: %.3f cyc per (4 umopa + 12 scalar muls)\n",
           (double)(c1-c0)/(N/8*4.0));

    // 4. SME UMOPA + SSVE ext + SSVE add.d simultaneously (does UMOPA overlap with SSVE vector ALU?)
    c0 = cyc();
    __asm__ volatile(
        "smstart\n ptrue p0.h\n zero {za}\n dup z0.h, #3\n dup z1.h, #5\n"
        "mov x9, %0\n 1:\n"
        REP4(
            "umopa za0.d, p0/m, p0/m, z0.h, z1.h\n add z10.d, z10.d, z11.d\n"
            "umopa za1.d, p0/m, p0/m, z0.h, z1.h\n add z12.d, z12.d, z13.d\n"
            "umopa za2.d, p0/m, p0/m, z0.h, z1.h\n add z14.d, z14.d, z15.d\n"
            "umopa za3.d, p0/m, p0/m, z0.h, z1.h\n add z16.d, z16.d, z17.d\n"
        )
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/8) : "x9","cc","memory", VC);
    c1 = cyc();
    printf("SME 4x UMOPA + 4x SSVE add.d: %.3f cyc per (1 umopa + 1 add.d)\n",
           (double)(c1-c0)/(N/8*16.0));

    // 5. SME UMOPA + MOVA x4 simultaneously (pipelined tile drain while computing next tiles!)
    c0 = cyc();
    __asm__ volatile(
        "smstart\n ptrue p0.h\n zero {za}\n dup z0.h, #3\n dup z1.h, #5\n mov w12, #0\n mov w13, #4\n"
        "mov x9, %0\n 1:\n"
        REP4(
            "umopa za0.d, p0/m, p0/m, z0.h, z1.h\n"
            "umopa za1.d, p0/m, p0/m, z0.h, z1.h\n"
            "umopa za2.d, p0/m, p0/m, z0.h, z1.h\n"
            "umopa za3.d, p0/m, p0/m, z0.h, z1.h\n"
            "mova {z4.d-z7.d}, za4v.d[w12, 0:3]\n"
        )
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/8) : "x9","x12","x13","cc","memory", VC);
    c1 = cyc();
    printf("SME 4x UMOPA + 1x MOVA_x4: %.3f cyc per block (4 if full overlap, 8 if serial)\n",
           (double)(c1-c0)/(N/8*4.0));

    // 6. SSVE ST1D x4 to memory throughput
    c0 = cyc();
    __asm__ volatile(
        "smstart\n ptrue pn8.d\n mov x10, %1\n mov x9, %0\n 1:\n"
        REP4(
            "st1d {z0.d-z3.d}, pn8, [x10]\n"
            "st1d {z4.d-z7.d}, pn8, [x10, #4, mul vl]\n"
            "st1d {z8.d-z11.d}, pn8, [x10, #8, mul vl]\n"
            "st1d {z12.d-z15.d}, pn8, [x10, #12, mul vl]\n"
        )
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/8), "r"(buf) : "x9","x10","cc","memory", VC);
    c1 = cyc();
    printf("SSVE ST1D x4 z -> mem: %.3f cyc/instr (%.3f cyc/vec)\n",
           (double)(c1-c0)/(N/8*16.0), (double)(c1-c0)/(N/8*64.0));

    // 7. SSVE ST1D single z -> mem
    c0 = cyc();
    __asm__ volatile(
        "smstart\n ptrue p0.d\n mov x10, %1\n mov x9, %0\n 1:\n"
        REP4(
            "st1d z0.d, p0, [x10]\n st1d z1.d, p0, [x10, #1, mul vl]\n"
            "st1d z2.d, p0, [x10, #2, mul vl]\n st1d z3.d, p0, [x10, #3, mul vl]\n"
            "st1d z4.d, p0, [x10, #4, mul vl]\n st1d z5.d, p0, [x10, #5, mul vl]\n"
            "st1d z6.d, p0, [x10, #6, mul vl]\n st1d z7.d, p0, [x10, #7, mul vl]\n"
        )
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/8), "r"(buf) : "x9","x10","cc","memory", VC);
    c1 = cyc();
    printf("SSVE ST1D single z -> mem: %.3f cyc/vec\n", (double)(c1-c0)/(N/8*32.0));

    // 8. SSVE ext + add.d mix
    c0 = cyc();
    __asm__ volatile(
        "smstart\n ptrue p0.d\n mov x9, %0\n 1:\n"
        REP4(
            "ext z0.b, z0.b, z1.b, #8\n add z10.d, z10.d, z11.d\n"
            "ext z2.b, z2.b, z3.b, #16\n add z12.d, z12.d, z13.d\n"
            "ext z4.b, z4.b, z5.b, #24\n add z14.d, z14.d, z15.d\n"
            "ext z6.b, z6.b, z7.b, #32\n add z16.d, z16.d, z17.d\n"
        )
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/8) : "x9","cc","memory", VC);
    c1 = cyc();
    printf("SSVE ext + add.d (1:1 mix): %.3f cyc per (1 ext + 1 add.d)\n",
           (double)(c1-c0)/(N/8*16.0));

    // 9. SSVE uzp1/uzp2/trn/lsl/orr + scalar work simultaneously!
    c0 = cyc();
    __asm__ volatile(
        "smstart\n ptrue p0.d\n mov x10, %1\n mov x9, %0\n"
        "mov x0, #1\n mov x1, #2\n mov x2, #3\n mov x3, #4\n mov x4, #5\n mov x5, #6\n"
        "1:\n"
        REP4(
            "add z10.d, z10.d, z11.d\n adds x0, x0, x1\n adcs x2, x2, x3\n"
            "add z12.d, z12.d, z13.d\n adds x4, x4, x5\n adcs x0, x0, x1\n"
            "add z14.d, z14.d, z15.d\n adds x2, x2, x3\n adcs x4, x4, x5\n"
            "add z16.d, z16.d, z17.d\n adds x0, x0, x1\n adcs x2, x2, x3\n"
        )
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/8), "r"(buf) : "x0","x1","x2","x3","x4","x5","x9","x10","cc","memory", VC);
    c1 = cyc();
    printf("SSVE add.d + 2x scalar adds/adcs: %.3f cyc per (1 SSVE add + 2 scalar flag-ops)\n",
           (double)(c1-c0)/(N/8*16.0));

    // 10. SME UMOPA + LD1D x4 simultaneously!
    c0 = cyc();
    __asm__ volatile(
        "smstart\n ptrue p0.h\n ptrue pn8.d\n zero {za}\n mov x10, %1\n mov x9, %0\n 1:\n"
        REP4(
            "ld1d {z0.d-z3.d}, pn8/z, [x10]\n"
            "umopa za0.d, p0/m, p0/m, z4.h, z0.h\n"
            "umopa za1.d, p0/m, p0/m, z4.h, z1.h\n"
            "umopa za2.d, p0/m, p0/m, z4.h, z2.h\n"
            "umopa za3.d, p0/m, p0/m, z4.h, z3.h\n"
        )
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/8), "r"(buf) : "x9","x10","cc","memory", VC);
    c1 = cyc();
    printf("SME LD1D_x4 + 4x UMOPA: %.3f cyc per 4 UMOPAs (4.0 = full overlap!)\n",
           (double)(c1-c0)/(N/8*4.0));

    return 0;
}
