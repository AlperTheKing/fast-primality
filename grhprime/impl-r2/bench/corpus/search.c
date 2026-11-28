/* Find the first prime certificate in N = (k + 40j) F + 1. */
#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

int main(int argc, char **argv) {
    if (argc != 4) return 2;
    mpz_t q, f, k, n, step, a, e, z;
    mpz_inits(q, f, k, n, step, a, e, z, NULL);
    if (mpz_set_str(q, argv[1], 16) || mpz_set_str(f, argv[2], 16)
        || mpz_set_str(k, argv[3], 16)) return 2;
    mpz_mul(n, k, f);
    mpz_add_ui(n, n, 1);
    mpz_mul_ui(step, f, 40);
    mpz_set_ui(a, 2);

    const unsigned long count = 131072;
    unsigned long limit = mpz_sizeinbase(n, 2) * 512;
    if (limit > 10000000) limit = 10000000;
    unsigned char *primes = calloc(limit + 1, 1);
    unsigned char *bad = calloc(count, 1);
    if (!primes || !bad) return 2;
    for (unsigned long p = 3; p <= limit; p += 2) {
        if (primes[p]) continue;
        if (p <= limit/p) {
            for (unsigned long j = p*p; j <= limit; j += 2*p) primes[j] = 1;
        }
        unsigned long s = mpz_fdiv_ui(step, p);
        if (!s) continue;
        mpz_set_ui(z, s);
        mpz_set_ui(e, p);
        mpz_invert(z, z, e);
        unsigned long first = (p - mpz_fdiv_ui(n, p)) * mpz_get_ui(z) % p;
        for (unsigned long j = first; j < count; j += p) bad[j] = 1;
    }
    int rc = 1;
    for (unsigned long j = 0; j < count; j++, mpz_add(n, n, step)) {
        if (bad[j]) continue;
        mpz_sub_ui(e, n, 1);
        mpz_powm(z, a, e, n);
        if (mpz_cmp_ui(z, 1)) continue;
        mpz_divexact(e, e, q);
        mpz_powm(z, a, e, n);
        mpz_sub_ui(z, z, 1);
        mpz_gcd(z, z, n);
        if (!mpz_cmp_ui(z, 1)) {
            printf("%lu\n", j);
            rc = 0;
            break;
        }
    }
    free(bad);
    free(primes);
    mpz_clears(q, f, k, n, step, a, e, z, NULL);
    return rc;
}
