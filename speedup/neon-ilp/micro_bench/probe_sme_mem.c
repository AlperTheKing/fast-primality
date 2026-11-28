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
    const long N = 20000000;
    uint64_t c0, c1;

    // 1. Unpredicated STR z -> mem (distinct addresses)
    c0 = cyc();
    __asm__ volatile(
        "smstart\n mov x10, %1\n mov x9, %0\n 1:\n"
        "str z0, [x10, #0, mul vl]\n str z1, [x10, #1, mul vl]\n"
        "str z2, [x10, #2, mul vl]\n str z3, [x10, #3, mul vl]\n"
        "str z4, [x10, #4, mul vl]\n str z5, [x10, #5, mul vl]\n"
        "str z6, [x10, #6, mul vl]\n str z7, [x10, #7, mul vl]\n"
        "str z8, [x10, #8, mul vl]\n str z9, [x10, #9, mul vl]\n"
        "str z10, [x10, #10, mul vl]\n str z11, [x10, #11, mul vl]\n"
        "str z12, [x10, #12, mul vl]\n str z13, [x10, #13, mul vl]\n"
        "str z14, [x10, #14, mul vl]\n str z15, [x10, #15, mul vl]\n"
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N), "r"(buf) : "x9","x10","cc","memory", VC);
    c1 = cyc();
    printf("SSVE STR z (16 distinct vecs): %.3f cyc/vec\n", (double)(c1-c0)/(N*16.0));

    // 2. ST1D x4 distinct addresses (16 vecs = 1024 bytes)
    c0 = cyc();
    __asm__ volatile(
        "smstart\n ptrue pn8.d\n mov x10, %1\n mov x9, %0\n 1:\n"
        "st1d {z0.d-z3.d}, pn8, [x10]\n"
        "st1d {z4.d-z7.d}, pn8, [x10, #4, mul vl]\n"
        "st1d {z8.d-z11.d}, pn8, [x10, #8, mul vl]\n"
        "st1d {z12.d-z15.d}, pn8, [x10, #12, mul vl]\n"
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N), "r"(buf) : "x9","x10","cc","memory", VC);
    c1 = cyc();
    printf("SSVE ST1D x4 (16 distinct vecs): %.3f cyc/vec\n", (double)(c1-c0)/(N*16.0));

    // 3. ST1D x4 + 16x UMOPA (does store overlap with UMOPA?)
    c0 = cyc();
    __asm__ volatile(
        "smstart\n ptrue p0.h\n ptrue pn8.d\n zero {za}\n mov x10, %1\n mov x9, %0\n 1:\n"
        "st1d {z0.d-z3.d}, pn8, [x10]\n"
        REP4("umopa za0.d, p0/m, p0/m, z8.h, z9.h\n umopa za1.d, p0/m, p0/m, z8.h, z9.h\n umopa za2.d, p0/m, p0/m, z8.h, z9.h\n umopa za3.d, p0/m, p0/m, z8.h, z9.h\n")
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/2), "r"(buf) : "x9","x10","cc","memory", VC);
    c1 = cyc();
    printf("ST1D x4 + 16 UMOPA: %.3f cyc (16 = full overlap!)\n", (double)(c1-c0)/(N/2));

    // 4. STR ZA + 16x UMOPA
    c0 = cyc();
    __asm__ volatile(
        "smstart\n ptrue p0.h\n zero {za}\n mov w12, #0\n mov x10, %1\n mov x9, %0\n 1:\n"
        "str za[w12, 0], [x10]\n str za[w12, 1], [x10, #1, mul vl]\n"
        "str za[w12, 2], [x10, #2, mul vl]\n str za[w12, 3], [x10, #3, mul vl]\n"
        REP4("umopa za0.d, p0/m, p0/m, z8.h, z9.h\n umopa za1.d, p0/m, p0/m, z8.h, z9.h\n umopa za2.d, p0/m, p0/m, z8.h, z9.h\n umopa za3.d, p0/m, p0/m, z8.h, z9.h\n")
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/2), "r"(buf) : "x9","x10","x12","cc","memory", VC);
    c1 = cyc();
    printf("4x STR ZA + 16 UMOPA: %.3f cyc\n", (double)(c1-c0)/(N/2));

    // 5. ST1D z -> mem -> scalar LDR latency/throughput (streaming->scalar transfer)
    c0 = cyc();
    __asm__ volatile(
        "smstart\n ptrue p0.d\n mov x10, %1\n mov x9, %0\n 1:\n"
        "str z0, [x10, #0, mul vl]\n"
        "ldr x0, [x10]\n ldr x1, [x10, #8]\n ldr x2, [x10, #16]\n ldr x3, [x10, #24]\n"
        "ldr x4, [x10, #32]\n ldr x5, [x10, #40]\n ldr x6, [x10, #48]\n ldr x7, [x10, #56]\n"
        "add x0, x0, x1\n add x2, x2, x3\n add x4, x4, x5\n add x6, x6, x7\n"
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/2), "r"(buf) : "x0","x1","x2","x3","x4","x5","x6","x7","x9","x10","cc","memory", VC);
    c1 = cyc();
    printf("STR z -> 8x scalar LDR same addr: %.3f cyc\n", (double)(c1-c0)/(N/2));

    // 6. Scalar STP -> SSVE LD1D latency/throughput (scalar->streaming transfer)
    c0 = cyc();
    __asm__ volatile(
        "smstart\n ptrue p0.d\n mov x10, %1\n mov x9, %0\n 1:\n"
        "stp x0, x1, [x10]\n stp x2, x3, [x10, #16]\n stp x4, x5, [x10, #32]\n stp x6, x7, [x10, #48]\n"
        "ldr z0, [x10]\n"
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/2), "r"(buf) : "x0","x1","x2","x3","x4","x5","x6","x7","x9","x10","cc","memory", VC);
    c1 = cyc();
    printf("4x scalar STP -> LDR z same addr: %.3f cyc\n", (double)(c1-c0)/(N/2));

    // 7. SSVE ST1D + scalar LDP/STP in streaming mode (independent addresses)
    c0 = cyc();
    __asm__ volatile(
        "smstart\n mov x10, %1\n add x11, x10, #2048\n mov x9, %0\n 1:\n"
        "stp x0, x1, [x11]\n stp x2, x3, [x11, #16]\n stp x4, x5, [x11, #32]\n stp x6, x7, [x11, #48]\n"
        "ldp x0, x1, [x11]\n ldp x2, x3, [x11, #16]\n ldp x4, x5, [x11, #32]\n ldp x6, x7, [x11, #48]\n"
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/2), "r"(buf) : "x0","x1","x2","x3","x4","x5","x6","x7","x9","x10","x11","cc","memory", VC);
    c1 = cyc();
    printf("Scalar 4x STP + 4x LDP in streaming mode: %.3f cyc\n", (double)(c1-c0)/(N/2));

    // 8. SSVE UMOPA + LDR z (unpredicated) vs LD1D
    c0 = cyc();
    __asm__ volatile(
        "smstart\n mov x10, %1\n mov x9, %0\n 1:\n"
        "ldr z0, [x10, #0, mul vl]\n ldr z1, [x10, #1, mul vl]\n"
        "ldr z2, [x10, #2, mul vl]\n ldr z3, [x10, #3, mul vl]\n"
        "ldr z4, [x10, #4, mul vl]\n ldr z5, [x10, #5, mul vl]\n"
        "ldr z6, [x10, #6, mul vl]\n ldr z7, [x10, #7, mul vl]\n"
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N), "r"(buf) : "x9","x10","cc","memory", VC);
    c1 = cyc();
    printf("SSVE LDR z (unpredicated, 8 vecs): %.3f cyc/vec\n", (double)(c1-c0)/(N*8.0));

    // 9. SSVE ST1D distinct cache lines (stride 128B = 2 vl!)
    c0 = cyc();
    __asm__ volatile(
        "smstart\n mov x10, %1\n mov x9, %0\n 1:\n"
        "str z0, [x10, #0, mul vl]\n str z1, [x10, #2, mul vl]\n"
        "str z2, [x10, #4, mul vl]\n str z3, [x10, #6, mul vl]\n"
        "str z4, [x10, #8, mul vl]\n str z5, [x10, #10, mul vl]\n"
        "str z6, [x10, #12, mul vl]\n str z7, [x10, #14, mul vl]\n"
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N), "r"(buf) : "x9","x10","cc","memory", VC);
    c1 = cyc();
    printf("SSVE STR z (8 distinct 128B cache lines): %.3f cyc/vec\n", (double)(c1-c0)/(N*8.0));

    return 0;
}
