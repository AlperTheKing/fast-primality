/*
 * opbench.c -- reviewer harness (verify-literature-practice-1)
 *
 * Includes an unmodified copy of ../../a4.c (only its main is renamed and the include path
 * of the kernel is adjusted, by build.sh) and prints, per input integer:
 *   the plan of A4, the Montgomery operation counts of one A4 decision and of ONE
 *   Miller-Rabin round on the same input, and (with REPS > 0) median wall times of A4 and
 *   of one Miller-Rabin round (16 rounds / 16, as in the author's bench driver).
 * With "calib" it measures the time of one full-width multiplication, squaring and
 * Montgomery reduction for the size of the first input, so that operation counts can be
 * turned into a load-independent cost estimate.
 *
 * usage: opbench [-k K] FILE REPS        (decimal integers, '#' lines skipped; seeded coins)
 *        opbench calib FILE
 */
#include "a4_lib.c"

static int cmpd(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

static int run_calib(const char *file)
{
    FILE *f = fopen(file, "r");
    if (!f)
        die("cannot open input file");
    char *line = NULL;
    size_t cap = 0;
    mpz_t n;
    mpz_init(n);
    while (getline(&line, &cap, f) > 0) {
        if (line[0] == '#' || line[0] == '\n')
            continue;
        if (mpz_set_str(n, line, 10) == 0)
            break;
    }
    ctx_t C;
    ctx_init(&C, n, -1);
    mp_size_t k = C.k;
    limb *a = xmalloc(sizeof(limb) * 4 * (size_t)k), *b = a + k, *r = a + 2 * k, *u = a + 3 * k;
    a4_os_random = 0;
    a4_uniform(&C, u, 1);
    to_form(&C, a, u);
    a4_uniform(&C, u, 1);
    to_form(&C, b, u);
    long it = 2000000 / (long)(k * k / 16 + 1);
    if (it < 2000)
        it = 2000;
    double best_m = 1e30, best_s = 1e30, best_mm = 1e30, best_ms = 1e30;
    for (int rep = 0; rep < 15; rep++) {
        double t0 = now_seconds();
        for (long i = 0; i < it; i++)
            mpn_mul_n(C.T, a, b, k);
        double t1 = now_seconds();
        for (long i = 0; i < it; i++)
            mpn_sqr(C.T, a, k);
        double t2 = now_seconds();
        for (long i = 0; i < it; i++)
            mmul(&C, r, a, b);
        double t3 = now_seconds();
        for (long i = 0; i < it; i++)
            mmul(&C, r, a, a);
        double t4 = now_seconds();
        if (t1 - t0 < best_m)
            best_m = t1 - t0;
        if (t2 - t1 < best_s)
            best_s = t2 - t1;
        if (t3 - t2 < best_mm)
            best_mm = t3 - t2;
        if (t4 - t3 < best_ms)
            best_ms = t4 - t3;
    }
    double m = best_m / it, s = best_s / it, rm = best_mm / it - m, rs = best_ms / it - s;
    printf("calib bits=%d limbs=%ld mul_ns=%.2f sqr_ns=%.2f redc_ns(after mul)=%.2f redc_ns(after sqr)=%.2f\n",
           (int)mpz_sizeinbase(n, 2), (long)k, m * 1e9, s * 1e9, rm * 1e9, rs * 1e9);
    free(a);
    ctx_clear(&C);
    mpz_clear(n);
    free(line);
    fclose(f);
    return 0;
}

int main(int argc, char **argv)
{
    int k_target = 128, i = 1;
    for (; i < argc; i++) {
        if (!strcmp(argv[i], "-k") && i + 1 < argc)
            k_target = atoi(argv[++i]);
        else if (!strcmp(argv[i], "-S"))
            a4_mode = 1;
        else if (!strcmp(argv[i], "-J"))
            a4_mode = 2;
        else
            break;
    }
    if (i + 1 < argc && !strcmp(argv[i], "calib"))
        return run_calib(argv[i + 1]);
    if (i + 1 >= argc) {
        fprintf(stderr, "usage: opbench [-k K] FILE REPS | opbench calib FILE\n");
        return 2;
    }
    const char *file = argv[i];
    int reps = atoi(argv[i + 1]);
    a4_os_random = 0; /* seeded coins, as in the author's panels */
    FILE *f = fopen(file, "r");
    if (!f)
        die("cannot open input file");
    char *line = NULL;
    size_t cap = 0;
    mpz_t n;
    mpz_init(n);
    double *ta = xmalloc(sizeof(double) * (size_t)(reps > 0 ? reps : 1)), *tm = xmalloc(sizeof(double) * (size_t)(reps > 0 ? reps : 1));
    printf("# bits verdict fallback chain ring scalar ns nt exponent a4_mul a4_sqr a4_redc mr_mul mr_sqr mr_redc a4_ms mr1_ms dm dp why\n");
    int first = 1;
    while (getline(&line, &cap, f) > 0) {
        if (line[0] == '#' || line[0] == '\n')
            continue;
        if (mpz_set_str(n, line, 10) != 0)
            continue;
        if (first) {
            int bits = (int)mpz_sizeinbase(n, 2);
            uint32_t bound = anchor_bound(bits);
            primes_init(bound < 4096 ? 4096 : bound);
            first = 0;
        }
        a4_result_t R;
        a4_decide(n, k_target, &R);
        unsigned long cm = 0, cs = 0, cr = 0;
        mr_rounds(n, 1, &cm, &cs, &cr);
        double a = 0, m1 = 0;
        if (reps > 0) {
            a4_result_t R2;
            for (int j = 0; j < reps; j++) {
                double t0 = now_seconds();
                a4_decide(n, k_target, &R2);
                double t1 = now_seconds();
                mr_rounds(n, 16, NULL, NULL, NULL);
                double t2 = now_seconds();
                ta[j] = t1 - t0;
                tm[j] = (t2 - t1) / 16;
            }
            qsort(ta, (size_t)reps, sizeof(double), cmpd);
            qsort(tm, (size_t)reps, sizeof(double), cmpd);
            a = ta[reps / 2];
            m1 = tm[reps / 2];
        }
        printf("%d %s %d %d %d %d %d %d %ld %lu %lu %lu %lu %lu %lu %.4f %.4f %s %s %s\n", R.bits, verdict_name(R.verdict), R.fallback,
               R.chain, R.ring_rounds, R.scalar_rounds, R.ns, R.nt, R.exponent, R.mul, R.sqr, R.redc, cm, cs, cr, a * 1e3, m1 * 1e3,
               R.dm[0] ? R.dm : "-", R.dp[0] ? R.dp : "-", R.why[0] ? R.why : "-");
        fflush(stdout);
    }
    free(ta);
    free(tm);
    free(line);
    mpz_clear(n);
    fclose(f);
    return 0;
}
