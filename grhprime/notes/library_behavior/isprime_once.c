/* isprime_once.c -- one call of FLINT's proving routine fmpz_is_prime, to give its order of magnitude.
 * usage: isprime_once INPUTS BITS ID
 * Prints the result, the thread CPU time, and the CPU time of one mpz_powm (wide base, exponent (n-1)/2,
 * best of 20) for the same n. */
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <gmp.h>
#include <flint/flint.h>
#include <flint/fmpz.h>

static double cpu_now(void) { struct timespec ts; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }

int main(int argc, char **argv) {
    if (argc < 4) { fprintf(stderr, "usage: %s INPUTS BITS ID\n", argv[0]); return 2; }
    int want_bits = atoi(argv[2]), want_id = atoi(argv[3]);
    FILE *in = fopen(argv[1], "r");
    if (!in) { perror("inputs"); return 1; }
    static char line[1 << 16], hex[1 << 16]; int bits, id, found = 0; char kind;
    while (fgets(line, sizeof line, in))
        if (line[0] != '#' && sscanf(line, "%d %d %c %s", &bits, &id, &kind, hex) == 4 && bits == want_bits && id == want_id) { found = 1; break; }
    if (!found) { fprintf(stderr, "input not found\n"); return 1; }
    mpz_t n, B, E, r; mpz_inits(n, B, E, r, NULL);
    mpz_set_str(n, hex, 16);
    gmp_randstate_t rs; gmp_randinit_mt(rs); gmp_randseed_ui(rs, 99);
    mpz_urandomm(B, rs, n); mpz_sub_ui(E, n, 1); mpz_fdiv_q_2exp(E, E, 1);
    double u = 1e30;
    for (int i = 0; i < 20; i++) { double t0 = cpu_now(); mpz_powm(r, B, E, n); double t1 = cpu_now(); if (t1 - t0 < u) u = t1 - t0; }
    fmpz_t f; fmpz_init(f); fmpz_set_mpz(f, n);
    printf("bits=%d id=%d kind=%c: starting fmpz_is_prime (unit = %.4f ms)\n", bits, id, kind, u * 1e3); fflush(stdout);
    double t0 = cpu_now();
    int res = fmpz_is_prime(f);
    double t1 = cpu_now();
    printf("bits=%d id=%d kind=%c: fmpz_is_prime = %d, thread CPU time %.3f s = %.0f units of one mpz_powm\n", bits, id, kind, res, t1 - t0, (t1 - t0) / u);
    return 0;
}
