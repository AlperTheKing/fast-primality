#include <stdio.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <libproc.h>
#include <unistd.h>
#include <gmp.h>

static uint64_t cyc(void){ struct rusage_info_v4 i; proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t*)&i); return i.ri_cycles; }

extern void sme_build_toep8(uint16_t *dst, const uint64_t *b_padded, size_t k);
extern void sme_mul_b_bench(uint64_t *out, const uint64_t *a_padded, const uint16_t *b_toep, size_t k, size_t iters);

#include <signal.h>
#include <sys/ucontext.h>
static void on_ill(int sig, siginfo_t *si, void *uc) {
    ucontext_t *u = (ucontext_t*)uc;
    uint64_t pc = u->uc_mcontext->__ss.__pc;
    uint32_t insn = *(uint32_t*)pc;
    fprintf(stderr, "SIGILL at pc=%#llx insn=%#08x\n", (unsigned long long)pc, insn);
    _exit(132);
}
int main(void) {
    struct sigaction sa={0}; sa.sa_sigaction=on_ill; sa.sa_flags=SA_SIGINFO; sigaction(SIGILL,&sa,0);
    int ks[] = {8, 16, 24, 32, 48, 64, 96, 128, 192, 256};
    printf("Testing & benchmarking SME2 Mapping-B A*B vs GMP mpn_mul_n & mpn_sqr:\n");
    printf("%4s | %8s %8s %8s %8s | %8s %8s | %7s\n",
           "k", "SME_mul", "GMP_mul", "GMP_sqr", "SclPeak", "vs_mul", "vs_sqr", "c/prod");

    for (int idx = 0; idx < 10; idx++) {
        int k = ks[idx];
        // Allocate padded A (64 limbs before, k limbs, 64 limbs after) and B (8 limbs before, k, 16 after)
        int pad = 64;
        size_t sz_a = (((k + 2*pad) * 8 + 255) & ~255ULL);
        size_t sz_b = (((k + 32) * 8 + 255) & ~255ULL);
        size_t sz_t = (((k/2 + 2) * 64 + 255) & ~255ULL);
        size_t sz_o = (((2*k + 16) * 8 + 255) & ~255ULL);
        uint64_t *a_buf = aligned_alloc(256, sz_a);
        uint64_t *b_buf = aligned_alloc(256, sz_b);
        uint16_t *b_toep = aligned_alloc(256, sz_t);
        uint64_t *out = aligned_alloc(256, sz_o);
        uint64_t *ref = aligned_alloc(256, sz_o);

        memset(a_buf, 0, sz_a);
        memset(b_buf, 0, sz_b);
        memset(out, 0, sz_o);

        uint64_t *a = a_buf + pad;
        uint64_t *b = b_buf + 8;

        // 1. Test random + all-ones edge case!
        for (int tc = 0; tc < 1; tc++) {
            for (int i = 0; i < k; i++) {
                if (tc == 0) {
                    a[i] = ((uint64_t)random() << 33) ^ ((uint64_t)random() << 1) ^ i;
                    b[i] = ((uint64_t)random() << 33) ^ ((uint64_t)random() << 1) ^ (7*i + 3);
                } else if (tc == 1) {
                    a[i] = UINT64_MAX;
                    b[i] = UINT64_MAX;
                } else {
                    a[i] = (i == 0 || i == k-1) ? UINT64_MAX : 0;
                    b[i] = UINT64_MAX;
                }
            }
            sme_build_toep8(b_toep, b, k);
            sme_mul_b_bench(out, a, b_toep, k, 1);
            mpn_mul_n((mp_ptr)ref, (mp_srcptr)a, (mp_srcptr)b, k);
            if (memcmp(out, ref, 2 * k * 8) != 0) {
                printf("MISMATCH at k=%d tc=%d!\n", k, tc);
                for (int i = 0; i < 2*k; i++) {
                    if (out[i] != ref[i]) {
                        printf("  limb %d: got=%016llx want=%016llx\n", i, (unsigned long long)out[i], (unsigned long long)ref[i]);
                        if (i > 10) break;
                    }
                }
                return 1;
            }
        }

        // Benchmark steady-state SME mul (inside smstart) + build_toep8
        long R = 2000000L / (k*k/16 + 1);
        if (R < 500) R = 500;
        // Warmup
        sme_mul_b_bench(out, a, b_toep, k, 100);
        uint64_t c0 = cyc();
        sme_mul_b_bench(out, a, b_toep, k, R);
        uint64_t c1 = cyc();
        double sme_c = (double)(c1 - c0) / R;

        uint64_t c2 = cyc();
        for (long i = 0; i < R; i++) { mpn_mul_n((mp_ptr)ref, (mp_srcptr)a, (mp_srcptr)b, k); a[0] ^= ref[k]; }
        uint64_t c3 = cyc();
        double gmp_m = (double)(c3 - c2) / R;

        uint64_t c4 = cyc();
        for (long i = 0; i < R; i++) { mpn_sqr((mp_ptr)ref, (mp_srcptr)a, k); a[0] ^= ref[k]; }
        uint64_t c5 = cyc();
        double gmp_s = (double)(c5 - c4) / R;

        double peak = (double)k * k * 2.0 / 3.0;
        printf("%4d | %8.1f %8.1f %8.1f %8.1f | %7.2fx %7.2fx | %7.4f\n",
               k, sme_c, gmp_m, gmp_s, peak, gmp_m / sme_c, gmp_s / sme_c, sme_c / ((double)k * k));

        free(a_buf); free(b_buf); free(b_toep); free(out); free(ref);
    }
    return 0;
}
