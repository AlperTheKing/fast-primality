/* baseline_gmp.c -- cost of GMP's deployed test on the same inputs as a4 bench.
 *
 * For every decimal integer in FILE (lines starting with '#' are skipped) prints the median over
 * REPS runs of:  one mpz_powm with a full-width base and exponent (n-1)/2  ("GMP unit"),
 *                mpz_probab_prime_p(n, 24)   (trial division + Baillie-PSW, no random rounds),
 * and the return value of mpz_probab_prime_p.
 * usage: baseline_gmp FILE REPS
 * build: cc -isystem /opt/homebrew/opt/gmp/include -O2 -std=c11 baseline_gmp.c -L/opt/homebrew/opt/gmp/lib -lgmp -o baseline_gmp
 */
#define _POSIX_C_SOURCE 200809L
#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

static double now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static int cmp(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

int main(int argc, char **argv)
{
    if (argc < 3)
        return 2;
    FILE *f = fopen(argv[1], "r");
    int reps = atoi(argv[2]);
    if (!f || reps < 1)
        return 2;
    static char line[20000];
    mpz_t n, b, e, r;
    mpz_inits(n, b, e, r, NULL);
    gmp_randstate_t st;
    gmp_randinit_default(st);
    gmp_randseed_ui(st, 12345);
    double *tu = malloc(sizeof(double) * (size_t)reps), *tb = malloc(sizeof(double) * (size_t)reps);
    printf("# bits powm_ms bpsw_ms bpsw/powm verdict   (GMP %s)\n", gmp_version);
    while (fgets(line, sizeof line, f)) {
        if (line[0] == '#' || line[0] == '\n')
            continue;
        if (mpz_set_str(n, line, 10) != 0)
            continue;
        mpz_sub_ui(e, n, 1);
        mpz_fdiv_q_2exp(e, e, 1);
        mpz_urandomm(b, st, n);
        int v = 0;
        for (int i = 0; i < reps; i++) {
            double t0 = now();
            mpz_powm(r, b, e, n);
            double t1 = now();
            tu[i] = t1 - t0;
            t0 = now();
            v = mpz_probab_prime_p(n, 24);
            t1 = now();
            tb[i] = t1 - t0;
        }
        qsort(tu, (size_t)reps, sizeof(double), cmp);
        qsort(tb, (size_t)reps, sizeof(double), cmp);
        printf("%5zu %8.4f %8.4f %6.2f %d\n", mpz_sizeinbase(n, 2), tu[reps / 2] * 1e3, tb[reps / 2] * 1e3, tb[reps / 2] / tu[reps / 2], v);
    }
    return 0;
}
