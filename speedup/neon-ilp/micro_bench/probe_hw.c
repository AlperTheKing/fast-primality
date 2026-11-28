#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <libproc.h>
#include <unistd.h>
#include <gmp.h>

static uint64_t cyc(void){ struct rusage_info_v4 i; proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t*)&i); return i.ri_cycles; }
extern mp_limb_t __gmpn_redc_1(mp_ptr, mp_ptr, mp_srcptr, mp_size_t, mp_limb_t);
extern mp_limb_t __gmpn_redc_2(mp_ptr, mp_ptr, mp_srcptr, mp_size_t, mp_srcptr);
extern void __gmpn_redc_n(mp_ptr, mp_ptr, mp_srcptr, mp_size_t, mp_srcptr);
extern void __gmpn_binvert(mp_ptr, mp_srcptr, mp_size_t, mp_ptr);
extern mp_size_t __gmpn_binvert_itch(mp_size_t);

#define REP4(x) x x x x
#define REP8(x) x x x x x x x x
#define VC "v0","v1","v2","v3","v4","v5","v6","v7","v8","v9","v10","v11","v12","v13","v14","v15","v16","v17","v18","v19","v20","v21","v22","v23","v24","v25","v26","v27","v28","v29","v30","v31"

int main(void) {
    const long N = 40000000;
    uint64_t c0, c1;

    // 1. NEON umlal.2d throughput (8 independent accumulators)
    c0 = cyc();
    __asm__ volatile(
        "movi v16.4s, #3\n movi v17.4s, #5\n"
        "mov x9, %0\n 1:\n"
        REP4(
            "umlal v0.2d, v16.2s, v17.2s\n umlal v1.2d, v16.2s, v17.2s\n"
            "umlal v2.2d, v16.2s, v17.2s\n umlal v3.2d, v16.2s, v17.2s\n"
            "umlal v4.2d, v16.2s, v17.2s\n umlal v5.2d, v16.2s, v17.2s\n"
            "umlal v6.2d, v16.2s, v17.2s\n umlal v7.2d, v16.2s, v17.2s\n"
        )
        "subs x9, x9, #1\n b.ne 1b\n"
        :: "r"(N/8) : "x9", "cc", VC);
    c1 = cyc();
    printf("NEON umlal.2d (8 indep): %.3f cyc/instr (%.3f 32x32->64/cyc, eq %.3f 64x64/cyc)\n",
           (double)(c1-c0)/(N/8*32.0), 2.0/((double)(c1-c0)/(N/8*32.0)), 0.5/((double)(c1-c0)/(N/8*32.0)));

    // 2. NEON umlal.2d + scalar mul/umulh simultaneously!
    c0 = cyc();
    __asm__ volatile(
        "movi v16.4s, #3\n movi v17.4s, #5\n"
        "mov x10, #3\n mov x11, #5\n mov x12, #7\n mov x13, #9\n mov x14, #11\n mov x15, #13\n mov x16, #17\n"
        "mov x9, %0\n 1:\n"
        REP4(
            "umlal v0.2d, v16.2s, v17.2s\n mul x10, x10, x16\n"
            "umlal v1.2d, v16.2s, v17.2s\n umulh x11, x11, x16\n"
            "umlal v2.2d, v16.2s, v17.2s\n mul x12, x12, x16\n"
            "umlal v3.2d, v16.2s, v17.2s\n umulh x13, x13, x16\n"
            "umlal v4.2d, v16.2s, v17.2s\n mul x14, x14, x16\n"
            "umlal v5.2d, v16.2s, v17.2s\n umulh x15, x15, x16\n"
            "umlal v6.2d, v16.2s, v17.2s\n mul x10, x10, x16\n"
            "umlal v7.2d, v16.2s, v17.2s\n umulh x11, x11, x16\n"
        )
        "subs x9, x9, #1\n b.ne 1b\n"
        :: "r"(N/8) : "x9","x10","x11","x12","x13","x14","x15","x16","cc", VC);
    c1 = cyc();
    printf("NEON umlal.2d + scalar mul/umulh (1:1 mix): %.3f cyc per (1 umlal + 1 scalar mul/umulh)\n",
           (double)(c1-c0)/(N/8*32.0));

    // 3. Scalar mul/umulh + adds/adcs (2 independent streams: 1 mul + 1 umulh + 2 adds/adcs per 64x64)
    c0 = cyc();
    __asm__ volatile(
        "mov x10, #3\n mov x11, #5\n mov x12, #7\n mov x13, #9\n mov x14, #11\n mov x15, #13\n mov x16, #17\n"
        "mov x0, #1\n mov x1, #2\n mov x2, #3\n mov x3, #4\n mov x4, #5\n mov x5, #6\n"
        "mov x9, %0\n 1:\n"
        REP4(
            "adds x0, x0, x10\n adcs x1, x1, x11\n"
            "adds x2, x2, x12\n adcs x3, x3, x13\n"
            "adds x4, x4, x14\n adcs x5, x5, x15\n"
            "adds x0, x0, x11\n adcs x1, x1, x10\n"
        )
        "subs x9, x9, #1\n b.ne 1b\n"
        :: "r"(N/8) : "x0","x1","x2","x3","x4","x5","x9","x10","x11","x12","x13","x14","x15","x16","cc");
    c1 = cyc();
    printf("Scalar independent adds+adcs pairs (3 chains): %.3f cyc per flag-op\n",
           (double)(c1-c0)/(N/8*32.0));

    // 4. Scalar mul/umulh + SME UMOPA simultaneously in streaming mode!
    c0 = cyc();
    __asm__ volatile(
        "smstart\n ptrue p0.h\n zero {za}\n dup z0.h, #3\n dup z1.h, #5\n"
        "mov x10, #3\n mov x11, #5\n mov x12, #7\n mov x13, #9\n mov x14, #11\n mov x15, #13\n mov x16, #17\n"
        "mov x9, %0\n 1:\n"
        REP4(
            "umopa za0.d, p0/m, p0/m, z0.h, z1.h\n mul x10, x10, x16\n umulh x11, x11, x16\n"
            "umopa za1.d, p0/m, p0/m, z0.h, z1.h\n mul x12, x12, x16\n umulh x13, x13, x16\n"
            "umopa za2.d, p0/m, p0/m, z0.h, z1.h\n mul x14, x14, x16\n umulh x15, x15, x16\n"
            "umopa za3.d, p0/m, p0/m, z0.h, z1.h\n mul x10, x10, x16\n umulh x11, x11, x16\n"
        )
        "subs x9, x9, #1\n b.ne 1b\n smstop\n"
        :: "r"(N/8) : "x9","x10","x11","x12","x13","x14","x15","x16","cc","memory", VC);
    c1 = cyc();
    printf("SME UMOPA + 2x scalar mul/umulh simultaneously: %.3f cyc per (1 umopa + 2 scalar muls)\n",
           (double)(c1-c0)/(N/8*16.0));

    // 5. NEON fmla.2d throughput (for radix-2^26 or radix-2^52 check)
    c0 = cyc();
    __asm__ volatile(
        "fmov v16.2d, #1.0\n fmov v17.2d, #1.0\n"
        "mov x9, %0\n 1:\n"
        REP4(
            "fmla v0.2d, v16.2d, v17.2d\n fmla v1.2d, v16.2d, v17.2d\n"
            "fmla v2.2d, v16.2d, v17.2d\n fmla v3.2d, v16.2d, v17.2d\n"
            "fmla v4.2d, v16.2d, v17.2d\n fmla v5.2d, v16.2d, v17.2d\n"
            "fmla v6.2d, v16.2d, v17.2d\n fmla v7.2d, v16.2d, v17.2d\n"
        )
        "subs x9, x9, #1\n b.ne 1b\n"
        :: "r"(N/8) : "x9","cc", VC);
    c1 = cyc();
    printf("NEON fmla.2d (8 indep): %.3f cyc/instr (%.3f f64 FMAs/cyc)\n",
           (double)(c1-c0)/(N/8*32.0), 2.0/((double)(c1-c0)/(N/8*32.0)));

    // 6. GMP mpn breakdown across sizes
    int ks[] = {8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256};
    printf("\nGMP mpn cycles breakdown:\n");
    printf("%4s | %8s %8s %8s %8s %8s | %8s %8s\n", "k", "sqr", "mul_n", "redc_1", "redc_2", "redc_n", "sqr+best", "mul+best");
    for (int idx = 0; idx < 11; idx++) {
        int n = ks[idx];
        mp_limb_t *a = calloc(n, 8), *b = calloc(n, 8), *m = calloc(n, 8), *r = calloc(2*n+4, 8), *out = calloc(n+4, 8);
        mp_limb_t *ip = calloc(n, 8);
        for (int i = 0; i < n; i++) { a[i] = ((uint64_t)random()<<33)^random()^i; b[i] = ((uint64_t)random()<<33)^random()^(3*i); m[i] = ((uint64_t)random()<<33)^random()^(7*i); }
        m[0] |= 1; m[n-1] |= 1ull << 63;
        a[n-1] %= m[n-1]; b[n-1] %= m[n-1];
        // Compute -m^-1 mod B^2
        uint64_t inv0 = m[0]; for (int j=0;j<5;j++) inv0 *= 2 - m[0]*inv0;
        uint64_t mip2[2];
        // Use binvert for full inverse, negate mod B^2 for mip2
        mp_size_t itch = __gmpn_binvert_itch(n);
        mp_limb_t *scr = calloc(itch + 2*n + 16, 8);
        __gmpn_binvert(ip, m, n, scr);
        mip2[0] = (uint64_t)(-(int64_t)ip[0]);
        mip2[1] = ~ip[1] + (mip2[0] == 0 ? 1 : 0);

        long R = 2000000L / (n*n/16 + 1);
        if (R < 500) R = 500;
        uint64_t t0, t1;
        t0 = cyc(); for (long i=0;i<R;i++) { mpn_sqr(r, a, n); a[0] ^= r[n]; } t1 = cyc(); double sq = (double)(t1-t0)/R;
        t0 = cyc(); for (long i=0;i<R;i++) { mpn_mul_n(r, a, b, n); a[0] ^= r[n]; } t1 = cyc(); double mu = (double)(t1-t0)/R;
        t0 = cyc(); for (long i=0;i<R;i++) { mpn_sqr(r, a, n); __gmpn_redc_1(out, r, m, n, mip2[0]); a[0] ^= out[0]; } t1 = cyc(); double r1 = (double)(t1-t0)/R - sq;
        t0 = cyc(); for (long i=0;i<R;i++) { mpn_sqr(r, a, n); __gmpn_redc_2(out, r, m, n, mip2); a[0] ^= out[0]; } t1 = cyc(); double r2 = (double)(t1-t0)/R - sq;
        t0 = cyc(); for (long i=0;i<R;i++) { mpn_sqr(r, a, n); __gmpn_redc_n(out, r, m, n, ip); a[0] ^= out[0]; } t1 = cyc(); double rn = (double)(t1-t0)/R - sq;
        double best = r1 < r2 ? r1 : r2; if (rn < best) best = rn;
        printf("%4d | %8.1f %8.1f %8.1f %8.1f %8.1f | %8.1f %8.1f\n", n, sq, mu, r1, r2, rn, sq+best, mu+best);
        free(a); free(b); free(m); free(r); free(out); free(ip); free(scr);
    }
    return 0;
}
