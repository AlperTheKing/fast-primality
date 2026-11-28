/* Crux micro-benchmark v2: one-limb-base binary ladder versus GMP's generic mpz_powm, using the SAME
 * reduction kernels GMP's powm uses (mpn_redc_1 below a threshold, mpn_redc_n above; both are exported
 * internal symbols of libgmp 6.3). The multiply-by-base step is an exact one-limb-quotient reduction.
 * Times: thread CPU seconds, minimum over repetitions and over three random inputs per size. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <gmp.h>

extern mp_limb_t __gmpn_redc_1(mp_ptr, mp_ptr, mp_srcptr, mp_size_t, mp_limb_t);
extern void __gmpn_redc_n(mp_ptr, mp_ptr, mp_srcptr, mp_size_t, mp_srcptr);
extern void __gmpn_binvert(mp_ptr, mp_srcptr, mp_size_t, mp_ptr);
extern mp_size_t __gmpn_binvert_itch(mp_size_t);

static double now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

typedef struct {
    const mp_limb_t *N;
    mp_size_t n;
    mp_limb_t ninv;      /* -1/N mod B, for redc_1 */
    const mp_limb_t *ip; /* 1/N mod B^n, for redc_n */
    int use_n;
} ctx_t;

static inline void reduce(mp_limb_t *r, mp_limb_t *t, const ctx_t *c) {
    if (c->use_n) {
        __gmpn_redc_n(r, t, c->N, c->n, c->ip); /* result in [0, N) for t < N*B^n */
    } else {
        mp_limb_t cy = __gmpn_redc_1(r, t, c->N, c->n, c->ninv);
        if (cy || mpn_cmp(r, c->N, c->n) >= 0) mpn_sub_n(r, r, c->N, c->n);
    }
}

/* x <- b*x mod N exactly; N has its top bit set; t has n+1 limbs */
static inline void mul1_mod(mp_limb_t *x, mp_limb_t b, const mp_limb_t *N, mp_size_t n, mp_limb_t *t) {
    t[n] = mpn_mul_1(t, x, n, b);
    mp_limb_t d = N[n - 1] + 1, q;
    if (d == 0) q = t[n];
    else q = (mp_limb_t)((((unsigned __int128)t[n] << 64) | t[n - 1]) / d);
    t[n] -= mpn_submul_1(t, N, n, q);
    while (t[n] != 0 || mpn_cmp(t, N, n) >= 0) t[n] -= mpn_sub_n(t, t, N, n);
    mpn_copyi(x, t, n);
}

static void ladder(mp_limb_t *x, mp_limb_t b, const mp_limb_t *e, long ebits, const ctx_t *c, mp_limb_t *t,
                   const mp_limb_t *bR) {
    mpn_copyi(x, bR, c->n);
    for (long i = ebits - 2; i >= 0; i--) {
        mpn_sqr(t, x, c->n);
        reduce(x, t, c);
        if ((e[i / 64] >> (i % 64)) & 1) mul1_mod(x, b, c->N, c->n, t);
    }
}

static void sqchain(mp_limb_t *x, long ebits, const ctx_t *c, mp_limb_t *t, const mp_limb_t *bR) {
    mpn_copyi(x, bR, c->n);
    for (long i = ebits - 2; i >= 0; i--) {
        mpn_sqr(t, x, c->n);
        reduce(x, t, c);
    }
}

int main(int argc, char **argv) {
    int sizes[] = {256, 512, 768, 1024, 1536, 2048, 3072, 4096, 6144, 8192, 16384, 32768};
    int nsizes = sizeof(sizes) / sizeof(sizes[0]);
    gmp_randstate_t rs;
    gmp_randinit_default(rs);
    gmp_randseed_ui(rs, argc > 1 ? strtoul(argv[1], 0, 10) : 20261127UL);
    printf("%6s %11s %11s %11s %11s %11s | %8s %8s %8s\n", "bits", "powm_wide", "powm_1limb", "lad_redc1",
           "lad_redcn", "chain_best", "powm/lad", "lad/chn", "check");
    for (int si = 0; si < nsizes; si++) {
        int bits = sizes[si];
        mp_size_t n = bits / 64;
        mpz_t N, e, bz, wide, r1, r2, tmp;
        mpz_inits(N, e, bz, wide, r1, r2, tmp, NULL);
        double bw = 1e9, bs = 1e9, b1 = 1e9, bn = 1e9, bc = 1e9;
        int ok = 1;
        for (int in = 0; in < 3; in++) {
            mpz_urandomb(N, rs, bits);
            mpz_setbit(N, bits - 1);
            mpz_setbit(N, 0);
            mpz_sub_ui(e, N, 1);
            mpz_fdiv_q_2exp(e, e, 1);
            mpz_urandomb(bz, rs, 64);
            mpz_setbit(bz, 63);
            mpz_setbit(bz, 0);
            mp_limb_t b = mpz_getlimbn(bz, 0);
            mpz_urandomm(wide, rs, N);
            const mp_limb_t *Np = mpz_limbs_read(N);
            mp_limb_t inv = Np[0];
            for (int k = 0; k < 6; k++) inv *= 2 - Np[0] * inv;
            mp_limb_t *ip = calloc(n, sizeof(mp_limb_t));
            mp_limb_t *scr = calloc(__gmpn_binvert_itch(n) + 2 * n + 16, sizeof(mp_limb_t));
            __gmpn_binvert(ip, Np, n, scr);
            ctx_t c1 = {Np, n, -inv, ip, 0}, cn = {Np, n, -inv, ip, 1};
            mp_limb_t *x = calloc(n + 1, sizeof(mp_limb_t));
            mp_limb_t *t = calloc(2 * n + 2, sizeof(mp_limb_t));
            mp_limb_t *bR = calloc(n, sizeof(mp_limb_t));
            mp_limb_t *el = calloc(n, sizeof(mp_limb_t));
            mpz_mul_2exp(tmp, bz, 64 * n);
            mpz_mod(tmp, tmp, N);
            mpn_copyi(bR, mpz_limbs_read(tmp), mpz_size(tmp));
            mpn_copyi(el, mpz_limbs_read(e), mpz_size(e));
            long ebits = mpz_sizeinbase(e, 2);
            int reps = bits <= 1024 ? 300 : bits <= 4096 ? 40 : bits <= 8192 ? 10 : 4;
            for (int rep = 0; rep < reps; rep++) {
                double t0 = now();
                mpz_powm(r2, wide, e, N);
                double t1 = now();
                mpz_powm(r1, bz, e, N);
                double t2 = now();
                ladder(x, b, el, ebits, &c1, t, bR);
                double t3 = now();
                /* check: convert out of Montgomery form */
                mpn_zero(t + n, n);
                mpn_copyi(t, x, n);
                reduce(x, t, &c1);
                mpz_import(tmp, n, -1, sizeof(mp_limb_t), 0, 0, x);
                if (mpz_cmp(tmp, r1) != 0) ok = 0;
                double t4 = now(), t5 = t4, t6, t7, t8;
                if (n > 8) {
                    ladder(x, b, el, ebits, &cn, t, bR);
                    t5 = now();
                    mpn_zero(t + n, n);
                    mpn_copyi(t, x, n);
                    reduce(x, t, &c1);
                    mpz_import(tmp, n, -1, sizeof(mp_limb_t), 0, 0, x);
                    if (mpz_cmp(tmp, r1) != 0) ok = 0;
                    if (t5 - t4 < bn) bn = t5 - t4;
                }
                t6 = now();
                sqchain(x, ebits, &c1, t, bR);
                t7 = now();
                if (t7 - t6 < bc) bc = t7 - t6;
                if (n > 8) {
                    sqchain(x, ebits, &cn, t, bR);
                    t8 = now();
                    if (t8 - t7 < bc) bc = t8 - t7;
                }
                if (t1 - t0 < bw) bw = t1 - t0;
                if (t2 - t1 < bs) bs = t2 - t1;
                if (t3 - t2 < b1) b1 = t3 - t2;
            }
            free(x); free(t); free(bR); free(el); free(ip); free(scr);
        }
        double lad = b1 < bn ? b1 : bn;
        printf("%6d %9.4fms %9.4fms %9.4fms %9.4fms %9.4fms | %8.3f %8.3f %8s\n", bits, bw * 1e3, bs * 1e3,
               b1 * 1e3, bn > 1e8 ? 0.0 : bn * 1e3, bc * 1e3, bw / lad, lad / bc, ok ? "OK" : "MISMATCH");
        fflush(stdout);
        mpz_clears(N, e, bz, wide, r1, r2, tmp, NULL);
    }
    return 0;
}
