/*
 * safe_primes.c -- reviewer's generator of random safe primes p = 2q + 1 (GMP only).
 * Usage: safe_primes BITS COUNT SEED     (p has exactly BITS bits; decimal, one per line)
 * Candidates q are uniform odd (BITS-1)-bit integers; q and p are sieved by the primes
 * below 2^16, then decided with mpz_probab_prime_p(., 25).
 *
 * Build: cc -isystem /opt/homebrew/opt/gmp/include -O2 -std=c11 safe_primes.c \
 *           -L/opt/homebrew/opt/gmp/lib -lgmp -o safe_primes
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <gmp.h>

int main(int argc, char **argv)
{
    if (argc < 4)
        return 2;
    int bits = atoi(argv[1]), count = atoi(argv[2]);
    unsigned long seed = strtoul(argv[3], NULL, 10);
    static unsigned char s[65536];
    static uint32_t pr[7000];
    int np = 0;
    for (uint32_t i = 2; i < 65536; i++) {
        if (s[i])
            continue;
        if (i > 2)
            pr[np++] = i;
        for (uint64_t j = (uint64_t)i * i; j < 65536; j += i)
            s[j] = 1;
    }
    gmp_randstate_t st;
    gmp_randinit_mt(st);
    gmp_randseed_ui(st, seed);
    mpz_t q, p, t, two;
    mpz_inits(q, p, t, NULL);
    mpz_init_set_ui(two, 2);
    int found = 0;
    while (found < count) {
        mpz_urandomb(q, st, (mp_bitcnt_t)(bits - 1));
        mpz_setbit(q, (mp_bitcnt_t)(bits - 2));
        mpz_setbit(q, 0);
        int ok = 1;
        for (int i = 0; i < np && ok; i++) {
            unsigned long r = mpz_fdiv_ui(q, pr[i]);
            if (r == 0 || r == (pr[i] - 1) / 2)
                ok = 0;
        }
        if (!ok)
            continue;
        mpz_sub_ui(t, q, 1);
        mpz_powm(t, two, t, q);
        if (mpz_cmp_ui(t, 1) != 0)
            continue;
        mpz_mul_2exp(p, q, 1);
        mpz_add_ui(p, p, 1);
        mpz_sub_ui(t, p, 1);
        mpz_powm(t, two, t, p);
        if (mpz_cmp_ui(t, 1) != 0)
            continue;
        if (!mpz_probab_prime_p(q, 25) || !mpz_probab_prime_p(p, 25))
            continue;
        gmp_printf("%Zd\n", p);
        fflush(stdout);
        found++;
    }
    return 0;
}
