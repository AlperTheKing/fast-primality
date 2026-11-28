/* ossl_rounds.c -- what OpenSSL's BN_check_prime does, observed from outside (extra, not one of the two
 * libraries the project compares against).
 *
 * usage: ossl_rounds INPUTS
 *
 * Part 1: the number of Miller-Rabin rounds, counted through the BN_GENCB callback (bn_prime.c calls
 *         BN_GENCB_call(cb, 1, -1) once after trial division and BN_GENCB_call(cb, 1, i) after round i),
 *         for primes produced by BN_generate_prime_ex at sizes on both sides of the 2048-bit threshold.
 * Part 2: for the benchmark inputs with id 4 (prime, 3 mod 4) and id 6 (semiprime): rounds, and thread CPU
 *         time of BN_check_prime in units of one mpz_powm (wide base, exponent (n-1)/2) measured in the
 *         same loop.  Few repetitions, because one call costs 64 or 128 exponentiations.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <openssl/bn.h>
#include <openssl/opensslv.h>
#include <openssl/crypto.h>
#include <gmp.h>

static int rounds, after_td;
static int cb(int a, int b, BN_GENCB *g) { (void)g; if (a == 1) { if (b < 0) after_td++; else rounds++; } return 1; }
static double cpu_now(void) { struct timespec ts; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
static int cmpd(const void *a, const void *b) { double x = *(const double *)a, y = *(const double *)b; return (x > y) - (x < y); }

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s INPUTS\n", argv[0]); return 2; }
    printf("%s\n", OpenSSL_version(OPENSSL_VERSION));
    BN_CTX *ctx = BN_CTX_new();
    BN_GENCB *g = BN_GENCB_new();
    BN_GENCB_set(g, cb, NULL);
    BIGNUM *p = BN_new();

    printf("== 1. rounds of BN_check_prime on primes from BN_generate_prime_ex\n");
    int sizes[] = {256, 512, 1024, 2047, 2048, 2049, 3072};
    for (int i = 0; i < 7; i++) {
        if (!BN_generate_prime_ex(p, sizes[i], 0, NULL, NULL, NULL)) { fprintf(stderr, "generate failed\n"); return 1; }
        rounds = after_td = 0;
        int res = BN_check_prime(p, ctx, g);
        printf("   %5d bits: result=%d rounds=%d trial-division callback=%d\n", BN_num_bits(p), res, rounds, after_td);
    }

    printf("== 2. benchmark inputs: rounds and thread CPU time\n");
    FILE *in = fopen(argv[1], "r");
    if (!in) { perror("inputs"); return 1; }
    static char line[1 << 16], hex[1 << 16]; int bits, id; char kind;
    mpz_t n, B, E, r; mpz_inits(n, B, E, r, NULL);
    while (fgets(line, sizeof line, in)) {
        if (line[0] == '#' || sscanf(line, "%d %d %c %s", &bits, &id, &kind, hex) != 4) continue;
        if (id != 4 && id != 6) continue;
        BN_hex2bn(&p, hex);
        mpz_set_str(n, hex, 16);
        gmp_randstate_t rs; gmp_randinit_mt(rs); gmp_randseed_ui(rs, 777000000UL + 10UL * (unsigned long)bits + (unsigned long)id);
        mpz_sub_ui(E, n, 3); mpz_urandomm(B, rs, E); mpz_add_ui(B, B, 2);
        mpz_sub_ui(E, n, 1); mpz_fdiv_q_2exp(E, E, 1);
        gmp_randclear(rs);
        int reps = kind == 'S' ? 9 : bits <= 1024 ? 9 : bits <= 2048 ? 7 : bits <= 4096 ? 3 : 1;
        double tu[9], tc[9]; int res = -1;
        for (int k = 0; k < reps; k++) {
            double t0 = cpu_now();
            mpz_powm(r, B, E, n);
            double t1 = cpu_now();
            rounds = after_td = 0;
            res = BN_check_prime(p, ctx, g);
            double t2 = cpu_now();
            tu[k] = t1 - t0; tc[k] = t2 - t1;
        }
        qsort(tu, reps, sizeof(double), cmpd); qsort(tc, reps, sizeof(double), cmpd);
        printf("   bits=%d id=%d kind=%c result=%d rounds=%d reps=%d  mpz_powm min=%.4f ms med=%.4f ms | BN_check_prime min=%.3f ms med=%.3f ms"
               " | in units: min/min=%.2f med/med=%.2f\n", bits, id, kind, res, rounds, reps, tu[0] * 1e3, tu[reps / 2] * 1e3,
               tc[0] * 1e3, tc[reps / 2] * 1e3, tc[0] / tu[0], tc[reps / 2] / tu[reps / 2]);
        fflush(stdout);
    }
    return 0;
}
