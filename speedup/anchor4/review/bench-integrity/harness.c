/*
 * harness.c -- reviewer's instrumentation around a4.c (bench-integrity review).
 *
 * a4.c is included unmodified; its main() stays an ordinary function and this file's
 * harness_main is made the entry point by the linker (-Wl,-e,_harness_main).
 *
 * Build (from speedup/anchor4):
 *   cc -isystem /opt/homebrew/opt/gmp/include -O2 -std=c11 review/bench-integrity/harness.c \
 *      -L/opt/homebrew/opt/gmp/lib -lgmp -lm -Wl,-e,_harness_main -o review/bench-integrity/harness
 *
 * Sub-commands (all tiny runs; times are medians over REPS, in microseconds):
 *   sieve BITS                 one-time prime sieve for the bound of that size (fresh process)
 *   first FILE [K]             first vs later calls of a4_decide on line 1 of FILE
 *   parts FILE NMAX REPS [K]   per-input breakdown: trial division, MR set-up, MR per round at
 *                              8 and at 64 rounds, mpz_powm, SQFT3 reference decide vs sqft3_os,
 *                              Jacobi symbols, sampling, random bytes, A4 with OS/seeded coins
 *   counts FILE NMAX [K]       operation counters: A4, one MR round (actual), 8 MR rounds
 *   square FILE REPS           a4_decide on inputs that stop after the screen (perfect squares)
 */
#include "../../a4.c"

#include <time.h>

static double us_now(void)
{
    return (double)clock_gettime_nsec_np(CLOCK_UPTIME_RAW) * 1e-3;
}

static int cmp_d(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static double median(double *v, int n)
{
    qsort(v, (size_t)n, sizeof(double), cmp_d);
    return v[n / 2];
}

static double vmin(double *v, int n)
{
    double m = v[0];
    for (int i = 1; i < n; i++)
        if (v[i] < m)
            m = v[i];
    return m;
}

/* copy of the screen loop of a4_decide (a4.c lines 1123-1141) without the early exits */
static unsigned screen_loop(const mpz_t n, uint32_t bound)
{
    unsigned hits = 0;
    mp_srcptr np = mpz_limbs_read(n);
    mp_size_t nk = (mp_size_t)mpz_size(n);
    for (size_t g = 0; g < g_ngroup && g_prime[g_group_first[g]] <= bound; g++) {
        uint64_t r = mpn_mod_1(np, nk, g_group[g]);
        for (uint32_t i = g_group_first[g]; i < g_group_first[g + 1]; i++) {
            uint32_t p = g_prime[i];
            if (p > bound)
                break;
            uint32_t s = (uint32_t)(r % p);
            if (s == 0)
                hits += 1000;
            if (s == 1)
                hits++;
            else if (s == p - 1)
                hits += 2;
        }
    }
    return hits;
}

static int read_n(FILE *f, mpz_t n)
{
    static char *line = NULL;
    static size_t cap = 0;
    for (;;) {
        if (getline(&line, &cap, f) <= 0)
            return 0;
        if (line[0] == '#' || line[0] == '\n')
            continue;
        line[strcspn(line, "\r\n")] = 0;
        if (mpz_set_str(n, line, 0) == 0)
            return 1;
    }
}

#define MAXR 64

int harness_main(int argc, char **argv)
{
    if (argc < 2) {
        fprintf(stderr, "usage: harness sieve|first|parts|counts|square ...\n");
        return 2;
    }
    mpz_t n, x, m, r;
    mpz_inits(n, x, m, r, NULL);

    if (!strcmp(argv[1], "sieve")) {
        int bits = atoi(argv[2]);
        uint32_t bound = anchor_bound(bits);
        uint32_t lim = bound < 4096 ? 4096 : bound;
        double t0 = us_now();
        primes_init(lim);
        double t1 = us_now();
        printf("sieve bits=%d bound=%u limit=%u primes=%zu groups=%zu time_us=%.1f\n", bits, bound, lim, g_nprime,
               g_ngroup, t1 - t0);
        return 0;
    }

    if (!strcmp(argv[1], "micro")) {
        /* micro FILE ITERS: nanoseconds per basic operation on the modulus of line 1
           (best of 5 passes); the discriminant c is chosen as a4_decide does */
        FILE *f = fopen(argv[2], "r");
        if (!f)
            die("cannot open");
        long iters = atol(argv[3]);
        int skip = argc > 4 ? atoi(argv[4]) : 0;
        for (int i = 0; i <= skip; i++)
            if (!read_n(f, n))
                die("no input");
        a4_result_t R;
        a4_decide(n, 128, &R);
        long c = R.c ? R.c : -1;
        ctx_t C;
        ctx_init(&C, n, c);
        mp_size_t k = C.k;
        limb *a = xmalloc(sizeof(limb) * 12 * (size_t)k), *b = a + k, *rr = b + k, *tt = rr + k;
        rng_t rng = {4242};
        rng_below(&rng, x, n);
        limbs_from_mpz(a, k, x);
        rng_below(&rng, x, n);
        limbs_from_mpz(b, k, x);
        elt za = {tt + 2 * k, tt + 3 * k}, zb = {tt + 4 * k, tt + 5 * k};
        mpn_copyi(za.e0, a, k);
        mpn_copyi(za.e1, b, k);
        mpn_copyi(zb.e0, b, k);
        mpn_copyi(zb.e1, a, k);
        double best[9];
        for (int j = 0; j < 9; j++)
            best[j] = 1e30;
        for (int rep = 0; rep < 5; rep++) {
            double t[10];
            t[0] = us_now();
            for (long i = 0; i < iters; i++)
                mpn_mul_n(tt, a, b, k);
            t[1] = us_now();
            for (long i = 0; i < iters; i++)
                mpn_sqr(tt, a, k);
            t[2] = us_now();
            for (long i = 0; i < iters; i++) {
                mpn_mul_n(tt, a, b, k);
                redc(&C, rr, tt);
            }
            t[3] = us_now();
            mpn_copyi(rr, a, k);
            for (long i = 0; i < iters; i++)
                mmul(&C, rr, rr, rr);
            t[4] = us_now();
            for (long i = 0; i < iters; i++)
                r_sqr(&C, &za, &za);
            t[5] = us_now();
            for (long i = 0; i < iters; i++)
                r_mul(&C, &za, &za, &zb);
            t[6] = us_now();
            for (long i = 0; i < iters; i++)
                mod_mul_small(&C, rr, a, 7);
            t[7] = us_now();
            for (long i = 0; i < iters; i++)
                mod_add(&C, rr, rr, b);
            t[8] = us_now();
            for (long i = 0; i < iters; i++)
                mmul(&C, rr, rr, b);
            t[9] = us_now();
            for (int j = 0; j < 9; j++)
                if (t[j + 1] - t[j] < best[j])
                    best[j] = t[j + 1] - t[j];
        }
        double u = 1e3 / (double)iters; /* us -> ns per call */
        printf("micro bits=%d limbs=%ld c=%ld ns: mul_n=%.1f sqr=%.1f mul_redc=%.1f redc=%.1f msqr=%.1f mmul=%.1f "
               "ring_sqr=%.1f ring_mul=%.1f mul_small=%.1f mod_add=%.1f\n",
               (int)mpz_sizeinbase(n, 2), (long)k, c, best[0] * u, best[1] * u, best[2] * u, (best[2] - best[0]) * u,
               best[3] * u, best[8] * u, best[4] * u, best[5] * u, best[6] * u, best[7] * u);
        return 0;
    }

    if (!strcmp(argv[1], "model")) {
        /* model FILE NMAX: in one process and interleaved, per input: unit times of
           mpn_mul_n, mpn_sqr and REDC; time and counters of 8 MR rounds and of A4.
           Prints how much of each measured time the counters explain. */
        FILE *f = fopen(argv[2], "r");
        if (!f)
            die("cannot open");
        int nmax = atoi(argv[3]);
        int idx = 0;
        a4_os_random = 0;
        while (idx < nmax && read_n(f, n)) {
            a4_result_t R;
            a4_decide(n, 128, &R);
            ctx_t C;
            ctx_init(&C, n, -1);
            mp_size_t k = C.k;
            limb *a = xmalloc(sizeof(limb) * 6 * (size_t)k), *b = a + k, *rr = b + k, *tt = rr + k;
            rng_t rng = {777};
            rng_below(&rng, x, n);
            limbs_from_mpz(a, k, x);
            rng_below(&rng, x, n);
            limbs_from_mpz(b, k, x);
            long iters = 3000000 / ((long)k * k) + 20;
            double uM[5], uS[5], uR[5], tmr[5], ta4[5];
            unsigned long m8 = 0, s8 = 0, r8 = 0;
            for (int rep = 0; rep < 5; rep++) {
                double t0 = us_now();
                for (long i = 0; i < iters; i++)
                    mpn_mul_n(tt, a, b, k);
                double t1 = us_now();
                for (long i = 0; i < iters; i++)
                    mpn_sqr(tt, a, k);
                double t2 = us_now();
                for (long i = 0; i < iters; i++) {
                    mpn_mul_n(tt, a, b, k);
                    redc(&C, rr, tt);
                }
                double t3 = us_now();
                uM[rep] = (t1 - t0) / (double)iters;
                uS[rep] = (t2 - t1) / (double)iters;
                uR[rep] = ((t3 - t2) - (t1 - t0)) / (double)iters;
                t0 = us_now();
                mr_rounds(n, 8, &m8, &s8, &r8);
                tmr[rep] = us_now() - t0;
                t0 = us_now();
                a4_decide(n, 128, &R);
                ta4[rep] = us_now() - t0;
            }
            double M = median(uM, 5), S = median(uS, 5), Rd = median(uR, 5);
            double mr_t = median(tmr, 5), a4_t = median(ta4, 5);
            double mr_model = (double)m8 * M + (double)s8 * S + (double)r8 * Rd;
            double a4_model = (double)R.mul * M + (double)R.sqr * S + (double)R.redc * Rd;
            printf("model idx=%d bits=%d c=%ld ring=%d scalar=%d ns=%d nt=%d fallback=%d unit_us(mul,sqr,redc)=%.4f,%.4f,%.4f "
                   "mr8_us=%.1f mr8_model_us=%.1f mr_uncounted=%.1f%% a4_us=%.1f a4_model_us=%.1f a4_uncounted=%.1f%% "
                   "ratio_time=%.3f ratio_counts=%.3f\n",
                   idx, R.bits, R.c, R.ring_rounds, R.scalar_rounds, R.ns, R.nt, R.fallback, M, S, Rd, mr_t, mr_model,
                   (mr_t / mr_model - 1) * 100, a4_t, a4_model, (a4_t / a4_model - 1) * 100, a4_t / (mr_t / 8),
                   a4_model / (mr_model / 8));
            fflush(stdout);
            free(a);
            ctx_clear(&C);
            idx++;
        }
        return 0;
    }

    if (!strcmp(argv[1], "parse")) {
        /* parse FILE: cost of the decimal conversion that every driver does before the timer */
        FILE *f = fopen(argv[2], "r");
        if (!f)
            die("cannot open");
        if (!read_n(f, n))
            die("no input");
        char *s = mpz_get_str(NULL, 10, n);
        double t[9];
        for (int i = 0; i < 9; i++) {
            double t0 = us_now();
            for (int j = 0; j < 20; j++)
                mpz_set_str(x, s, 10);
            t[i] = (us_now() - t0) / 20;
        }
        printf("parse bits=%d digits=%zu mpz_set_str_us=%.2f\n", (int)mpz_sizeinbase(n, 2), strlen(s), median(t, 9));
        return 0;
    }

    if (!strcmp(argv[1], "cold")) {
        /* cold FILE mr|sqft3: first call in a fresh process against later calls, for a
           routine that has no one-time table (generic cold-start cost of a one-shot timer) */
        FILE *f = fopen(argv[2], "r");
        if (!f)
            die("cannot open");
        int which = argc > 3 && !strcmp(argv[3], "sqft3");
        if (!read_n(f, n))
            die("no input");
        double t[6];
        for (int i = 0; i < 6; i++) {
            double t0 = us_now();
            if (which) {
                decision_t D = {0};
                rng_t rq = {0x1234567ULL + (uint64_t)i};
                decide(n, 8, 3, 0, &rq, &D, 0);
                free(D.trace);
            } else {
                mr_rounds(n, 8, NULL, NULL, NULL);
            }
            t[i] = us_now() - t0;
        }
        printf("cold %s bits=%d call1_us=%.1f call2_us=%.1f min_later_us=%.1f first_over_min=%.3f\n",
               which ? "sqft3x8" : "mr8", (int)mpz_sizeinbase(n, 2), t[0], t[1], vmin(t + 1, 5), t[0] / vmin(t + 1, 5));
        return 0;
    }

    if (!strcmp(argv[1], "first")) {
        FILE *f = fopen(argv[2], "r");
        if (!f)
            die("cannot open");
        int k_target = argc > 3 ? atoi(argv[3]) : 128;
        if (!read_n(f, n))
            die("no input");
        a4_result_t R;
        double t[6];
        for (int i = 0; i < 6; i++) {
            double t0 = us_now();
            a4_decide(n, k_target, &R);
            t[i] = us_now() - t0;
        }
        printf("first bits=%d call1_us=%.1f call2_us=%.1f call3_us=%.1f min_later_us=%.1f first_minus_min_us=%.1f\n",
               R.bits, t[0], t[1], t[2], vmin(t + 1, 5), t[0] - vmin(t + 1, 5));
        return 0;
    }

    if (!strcmp(argv[1], "square")) {
        FILE *f = fopen(argv[2], "r");
        if (!f)
            die("cannot open");
        int reps = argc > 3 ? atoi(argv[3]) : 5;
        if (reps > MAXR)
            reps = MAXR;
        while (read_n(f, n)) {
            a4_result_t R;
            double t[MAXR];
            for (int i = 0; i < reps; i++) {
                double t0 = us_now();
                a4_decide(n, 128, &R);
                t[i] = us_now() - t0;
            }
            double first = t[0];
            printf("square bits=%d verdict=%s why=%s first_us=%.1f median_us=%.1f min_us=%.1f\n", R.bits,
                   verdict_name(R.verdict), R.why, first, median(t, reps), vmin(t, reps));
        }
        return 0;
    }

    if (!strcmp(argv[1], "counts")) {
        FILE *f = fopen(argv[2], "r");
        if (!f)
            die("cannot open");
        int nmax = atoi(argv[3]);
        int k_target = argc > 4 ? atoi(argv[4]) : 128;
        a4_os_random = 0; /* reproducible */
        int idx = 0;
        while (idx < nmax && read_n(f, n)) {
            a4_result_t R;
            a4_decide(n, k_target, &R);
            unsigned long m1, s1, r1, m8, s8, r8;
            mr_rounds(n, 1, &m1, &s1, &r1);
            mr_rounds(n, 8, &m8, &s8, &r8);
            printf("counts idx=%d bits=%d k=%d a4_mul=%lu a4_sqr=%lu a4_redc=%lu dlp=%lu ring=%d scalar=%d ns=%d nt=%d "
                   "chain=%d fallback=%d exponent=%ld mr1_mul=%lu mr1_sqr=%lu mr1_redc=%lu mr8_mul=%lu mr8_sqr=%lu "
                   "mr8_redc=%lu\n",
                   idx, R.bits, k_target, R.mul, R.sqr, R.redc, R.dlp_steps, R.ring_rounds, R.scalar_rounds, R.ns,
                   R.nt, R.chain, R.fallback, R.exponent, m1, s1, r1, m8, s8, r8);
            idx++;
        }
        return 0;
    }

    if (!strcmp(argv[1], "parts")) {
        FILE *f = fopen(argv[2], "r");
        if (!f)
            die("cannot open");
        int nmax = atoi(argv[3]), reps = atoi(argv[4]);
        int k_target = argc > 5 ? atoi(argv[5]) : 128;
        if (reps > MAXR)
            reps = MAXR;
        int sq_rounds = sqft3_rounds(k_target);
        int idx = 0;
        volatile unsigned sink = 0;
        while (idx < nmax && read_n(f, n)) {
            int bits = (int)mpz_sizeinbase(n, 2);
            uint32_t bound = anchor_bound(bits);
            a4_result_t R;
            a4_decide(n, k_target, &R); /* warm: sieve, caches */
            double t_trial[MAXR], t_set[MAXR], t_mr8[MAXR], t_mr64[MAXR], t_powm[MAXR], t_dec[MAXR], t_sqos[MAXR],
                t_qr[MAXR], t_jac[MAXR], t_samp[MAXR], t_ros[MAXR], t_rsd[MAXR], t_a4os[MAXR], t_a4sd[MAXR],
                t_a4samp[MAXR];
            ctx_t C;
            ctx_init(&C, n, R.c ? R.c : -1);
            mp_size_t k = C.k;
            limb *buf = xmalloc(sizeof(limb) * 8 * (size_t)k);
            mpz_sub_ui(m, n, 1);
            unsigned long s = mpz_scan1(m, 0);
            mpz_fdiv_q_2exp(m, m, s);
            rng_t rg = {0xABCDEF12345ULL + (uint64_t)idx};
            mpz_t z0, z1, tmp;
            mpz_inits(z0, z1, tmp, NULL);
            long cc = R.c ? R.c : -1;
            for (int i = 0; i < reps; i++) {
                double t0, t1;
                /* screen loop alone */
                t0 = us_now();
                for (int j = 0; j < 4; j++)
                    sink += screen_loop(n, bound);
                t1 = us_now();
                t_trial[i] = (t1 - t0) / 4;
                /* MR set-up alone (context, table memory, exponent) */
                t0 = us_now();
                for (int j = 0; j < 8; j++)
                    sink += (unsigned)mr_rounds(n, 0, NULL, NULL, NULL);
                t1 = us_now();
                t_set[i] = (t1 - t0) / 8;
                /* exactly the bench measurement */
                a4_os_random = 1;
                t0 = us_now();
                sink += (unsigned)mr_rounds(n, 8, NULL, NULL, NULL);
                t1 = us_now();
                t_mr8[i] = (t1 - t0) / 8;
                t0 = us_now();
                sink += (unsigned)mr_rounds(n, 64, NULL, NULL, NULL);
                t1 = us_now();
                t_mr64[i] = (t1 - t0) / 64;
                /* GMP's own modular power with a uniform base and the MR exponent */
                rng_below(&rg, x, n);
                t0 = us_now();
                mpz_powm(r, x, m, n);
                t1 = us_now();
                t_powm[i] = t1 - t0;
                /* SQFT3: the bench call and A4's own fallback implementation */
                decision_t D = {0};
                rng_t rq = {0x1234567ULL + (uint64_t)i};
                t0 = us_now();
                decide(n, sq_rounds, 3, 0, &rq, &D, 0);
                t1 = us_now();
                t_dec[i] = t1 - t0;
                free(D.trace);
                t0 = us_now();
                sink += (unsigned)sqft3_os(n, sq_rounds, NULL, NULL, NULL);
                t1 = us_now();
                t_sqos[i] = t1 - t0;
                /* Jacobi symbols on a uniform residue */
                rng_below(&rg, x, n);
                t0 = us_now();
                for (int j = 0; j < 8; j++)
                    sink += (unsigned)qr_mpz(x, n);
                t1 = us_now();
                t_qr[i] = (t1 - t0) / 8;
                t0 = us_now();
                for (int j = 0; j < 8; j++)
                    sink += (unsigned)mpz_jacobi(x, n);
                t1 = us_now();
                t_jac[i] = (t1 - t0) / 8;
                /* one accepted sample of the reference sampler (includes its rejections) */
                t0 = us_now();
                for (int j = 0; j < 8; j++)
                    sink += (unsigned)sample_z(n, cc, &rg, z0, z1, tmp);
                t1 = us_now();
                t_samp[i] = (t1 - t0) / 8;
                /* the same job done the way a4.c does it (sample_negative / sqft3_os) */
                {
                    limb *p0 = buf, *p1 = buf + k, *e0 = buf + 2 * k, *e1 = buf + 3 * k, *nm = buf + 4 * k;
                    elt z = {e0, e1};
                    a4_os_random = 1;
                    t0 = us_now();
                    for (int j = 0; j < 8; j++) {
                        for (;;) {
                            a4_uniform(&C, p0, 0);
                            a4_uniform(&C, p1, 0);
                            if (mpn_zero_p(p0, k) && mpn_zero_p(p1, k))
                                continue;
                            to_form(&C, z.e0, p0);
                            to_form(&C, z.e1, p1);
                            r_norm(&C, nm, &z);
                            from_form(&C, p0, nm);
                            mpz_from_limbs(tmp, p0, k);
                            if (mpz_jacobi(tmp, n) <= 0)
                                break;
                        }
                    }
                    t1 = us_now();
                    t_a4samp[i] = (t1 - t0) / 8;
                }
                /* random residues: OS generator against the seeded one */
                a4_os_random = 1;
                t0 = us_now();
                for (int j = 0; j < 64; j++)
                    a4_uniform(&C, buf, 1);
                t1 = us_now();
                t_ros[i] = (t1 - t0) / 64;
                a4_os_random = 0;
                t0 = us_now();
                for (int j = 0; j < 64; j++)
                    a4_uniform(&C, buf, 1);
                t1 = us_now();
                t_rsd[i] = (t1 - t0) / 64;
                /* A4 itself with both generators */
                a4_os_random = 1;
                t0 = us_now();
                a4_decide(n, k_target, &R);
                t1 = us_now();
                t_a4os[i] = t1 - t0;
                a4_os_random = 0;
                t0 = us_now();
                a4_decide(n, k_target, &R);
                t1 = us_now();
                t_a4sd[i] = t1 - t0;
                a4_os_random = 1;
            }
            printf("parts idx=%d bits=%d k=%d ring=%d scalar=%d ns=%d nt=%d fallback=%d | a4_os=%.1f a4_seeded=%.1f "
                   "trial=%.2f | mr_setup=%.2f mr8=%.2f mr64=%.2f powm=%.2f | sqft3_decide=%.1f sqft3_os=%.1f | "
                   "qr_mpz=%.2f mpz_jacobi=%.2f sample_z=%.2f a4_sample=%.2f | rand_os=%.3f rand_seeded=%.3f\n",
                   idx, bits, k_target, R.ring_rounds, R.scalar_rounds, R.ns, R.nt, R.fallback, median(t_a4os, reps),
                   median(t_a4sd, reps), median(t_trial, reps), median(t_set, reps), median(t_mr8, reps),
                   median(t_mr64, reps), median(t_powm, reps), median(t_dec, reps), median(t_sqos, reps),
                   median(t_qr, reps), median(t_jac, reps), median(t_samp, reps), median(t_a4samp, reps),
                   median(t_ros, reps), median(t_rsd, reps));
            fflush(stdout);
            mpz_clears(z0, z1, tmp, NULL);
            free(buf);
            ctx_clear(&C);
            idx++;
        }
        (void)sink;
        return 0;
    }
    fprintf(stderr, "unknown sub-command\n");
    return 2;
}
