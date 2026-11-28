#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <libproc.h>
#include <unistd.h>

static uint64_t cyc(void){ struct rusage_info_v4 i; proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t*)&i); return i.ri_cycles; }
#define REP4(x) x x x x
#define VC "v0","v1","v2","v3","v4","v5","v6","v7","v8","v9","v10","v11","v12","v13","v14","v15","v16","v17","v18","v19","v20","v21","v22","v23","v24","v25","v26","v27","v28","v29","v30","v31"

static uint64_t buf[4096] __attribute__((aligned(256)));

int main(void) {
    const long N = 10000000;
    uint64_t c0, c1;

    // 1. SSVE STR z -> LDR z (same address, SSVE to SSVE)
    c0 = cyc();
    __asm__ volatile(
        "smstart\n mov x10, %1\n mov x9, %0\n 1:\n"
        "str z0, [x10]\n ldr z0, [x10]\n"
        "str z1, [x10, #1, mul vl]\n ldr z1, [x10, #1, mul vl]\n"
        "str z2, [x10, #2, mul vl]\n ldr z2, [x10, #2, mul vl]\n"
        "str z3, [x10, #3, mul vl]\n ldr z3, [x10, #3, mul vl]\n"
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N), "r"(buf) : "x9","x10","cc","memory", VC);
    c1 = cyc();
    printf("SSVE STR z -> LDR z (4 indep addrs): %.3f cyc per (STR+LDR)\n", (double)(c1-c0)/(N*4.0));

    // 2. SSVE STR z -> LDR z (single dependent chain)
    c0 = cyc();
    __asm__ volatile(
        "smstart\n mov x10, %1\n mov x9, %0\n 1:\n"
        "str z0, [x10]\n ldr z0, [x10]\n add z0.d, z0.d, z1.d\n"
        "str z0, [x10]\n ldr z0, [x10]\n add z0.d, z0.d, z1.d\n"
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/2), "r"(buf) : "x9","x10","cc","memory", VC);
    c1 = cyc();
    printf("SSVE STR z -> LDR z -> add (dependent chain): %.3f cyc per step\n", (double)(c1-c0)/(N));

    // 3. SSVE STR z (4 distinct addrs) + 16 UMOPA overlap (rotate addrs across 32 slots to avoid same-addr hazard)
    c0 = cyc();
    __asm__ volatile(
        "smstart\n ptrue p0.h\n zero {za}\n mov x10, %1\n mov x9, %0\n 1:\n"
        "str z0, [x10, #0, mul vl]\n str z1, [x10, #1, mul vl]\n str z2, [x10, #2, mul vl]\n str z3, [x10, #3, mul vl]\n"
        REP4("umopa za0.d, p0/m, p0/m, z8.h, z9.h\n umopa za1.d, p0/m, p0/m, z8.h, z9.h\n umopa za2.d, p0/m, p0/m, z8.h, z9.h\n umopa za3.d, p0/m, p0/m, z8.h, z9.h\n")
        "str z0, [x10, #4, mul vl]\n str z1, [x10, #5, mul vl]\n str z2, [x10, #6, mul vl]\n str z3, [x10, #7, mul vl]\n"
        REP4("umopa za0.d, p0/m, p0/m, z8.h, z9.h\n umopa za1.d, p0/m, p0/m, z8.h, z9.h\n umopa za2.d, p0/m, p0/m, z8.h, z9.h\n umopa za3.d, p0/m, p0/m, z8.h, z9.h\n")
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/4), "r"(buf) : "x9","x10","cc","memory", VC);
    c1 = cyc();
    printf("4x STR z (distinct) + 16 UMOPA: %.3f cyc (16 = full overlap)\n", (double)(c1-c0)/(N/2));

    // 4. SSVE mul.d / mla.d throughput (wait: does SSVE have 64-bit mul?)
    c0 = cyc();
    __asm__ volatile(
        "smstart\n ptrue p0.d\n mov x9, %0\n 1:\n"
        REP4(
            "mul z0.d, p0/m, z0.d, z8.d\n mul z1.d, p0/m, z1.d, z8.d\n"
            "mul z2.d, p0/m, z2.d, z8.d\n mul z3.d, p0/m, z3.d, z8.d\n"
            "mul z4.d, p0/m, z4.d, z8.d\n mul z5.d, p0/m, z5.d, z8.d\n"
            "mul z6.d, p0/m, z6.d, z8.d\n mul z7.d, p0/m, z7.d, z8.d\n"
        )
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/4) : "x9","cc","memory", VC);
    c1 = cyc();
    printf("SSVE mul z.d (8 indep, 8 u64 lanes/vec): %.3f cyc/instr\n", (double)(c1-c0)/(N/4*32.0));

    // 5. SSVE umulh z.d throughput
    c0 = cyc();
    __asm__ volatile(
        "smstart\n ptrue p0.d\n mov x9, %0\n 1:\n"
        REP4(
            "umulh z0.d, p0/m, z0.d, z8.d\n umulh z1.d, p0/m, z1.d, z8.d\n"
            "umulh z2.d, p0/m, z2.d, z8.d\n umulh z3.d, p0/m, z3.d, z8.d\n"
            "umulh z4.d, p0/m, z4.d, z8.d\n umulh z5.d, p0/m, z5.d, z8.d\n"
            "umulh z6.d, p0/m, z6.d, z8.d\n umulh z7.d, p0/m, z7.d, z8.d\n"
        )
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/4) : "x9","cc","memory", VC);
    c1 = cyc();
    printf("SSVE umulh z.d (8 indep): %.3f cyc/instr\n", (double)(c1-c0)/(N/4*32.0));

    // 6. SSVE orr/lsl/lsr/and/uzp/trn throughput
    c0 = cyc();
    __asm__ volatile(
        "smstart\n ptrue p0.d\n mov x9, %0\n 1:\n"
        REP4(
            "lsl z0.d, z8.d, #16\n orr z1.d, z1.d, z9.d\n"
            "lsl z2.d, z10.d, #16\n orr z3.d, z3.d, z11.d\n"
            "lsl z4.d, z12.d, #16\n orr z5.d, z5.d, z13.d\n"
            "lsl z6.d, z14.d, #16\n orr z7.d, z7.d, z15.d\n"
        )
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/4) : "x9","cc","memory", VC);
    c1 = cyc();
    printf("SSVE lsl+orr (8 indep): %.3f cyc/instr\n", (double)(c1-c0)/(N/4*32.0));

    // 7. Full scalar -> smstart -> ldr z -> umopa -> mova -> str z -> smstop -> scalar roundtrip
    c0 = cyc();
    uint64_t acc = 0;
    for (long i = 0; i < N/10; i++) {
        buf[0] = acc + i;
        __asm__ volatile(
            "smstart\n ptrue p0.h\n ptrue p1.d\n zero {za}\n"
            "ldr z0, [%0]\n ldr z1, [%0, #1, mul vl]\n"
            "umopa za0.d, p0/m, p0/m, z0.h, z1.h\n"
            "mov w12, #0\n mova z2.d, p1/m, za0h.d[w12, 0]\n"
            "str z2, [%0, #2, mul vl]\n"
            "smstop\n"
            :: "r"(buf) : "x12","cc","memory", VC);
        acc += buf[16];
    }
    c1 = cyc();
    printf("Full scalar->smstart->ldr->umopa->mova->str->smstop->scalar: %.1f cyc (acc=%llu)\n",
           (double)(c1-c0)/(N/10), (unsigned long long)acc);

    // 8. SSVE uzp1 / trn1 / revh throughput (for Toeplitz B construction!)
    c0 = cyc();
    __asm__ volatile(
        "smstart\n mov x9, %0\n 1:\n"
        REP4(
            "trn1 z0.h, z8.h, z9.h\n trn2 z1.h, z8.h, z9.h\n"
            "uzp1 z2.h, z10.h, z11.h\n uzp2 z3.h, z10.h, z11.h\n"
            "trn1 z4.s, z12.s, z13.s\n trn2 z5.s, z12.s, z13.s\n"
            "uzp1 z6.s, z14.s, z15.s\n uzp2 z7.s, z14.s, z15.s\n"
        )
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/4) : "x9","cc","memory", VC);
    c1 = cyc();
    printf("SSVE trn/uzp (8 indep): %.3f cyc/instr\n", (double)(c1-c0)/(N/4*32.0));

    // 9. SSVE zip1/zip2 + revh (and check if 1-way umopa za.s or anything else)
    c0 = cyc();
    __asm__ volatile(
        "smstart\n ptrue p0.d\n mov x9, %0\n 1:\n"
        REP4(
            "umopa za0.d, p0/m, p0/m, z8.h, z9.h\n mul z0.d, p0/m, z0.d, z10.d\n"
            "umopa za1.d, p0/m, p0/m, z8.h, z9.h\n mul z1.d, p0/m, z1.d, z10.d\n"
            "umopa za2.d, p0/m, p0/m, z8.h, z9.h\n mul z2.d, p0/m, z2.d, z10.d\n"
            "umopa za3.d, p0/m, p0/m, z8.h, z9.h\n mul z3.d, p0/m, z3.d, z10.d\n"
        )
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/4) : "x9","cc","memory", VC);
    c1 = cyc();
    printf("SSVE UMOPA + mul z.d (1:1 mix): %.3f cyc per pair\n", (double)(c1-c0)/(N/4*16.0));

    return 0;
}
