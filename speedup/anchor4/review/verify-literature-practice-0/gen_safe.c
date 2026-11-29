/* True safe primes p = 2q + 1 in a prescribed residue class modulo 8 (reviewer's generator).
 *
 * usage: gen_safe BITS COUNT RES8 SEED        RES8 in {3, 7}
 * q is drawn from random windows q0 + 4i (q = 1 mod 4 for p = 3 mod 8, q = 3 mod 4 for
 * p = 7 mod 8); q and p are sieved by the odd primes below 2^17, then tested with a base-2
 * Fermat test and finally with mpz_probab_prime_p(., 30) for both q and p.  One prime per
 * random window.  Output: decimal p, one per line.  Uses only GMP (independent of a4.c).
 */
#include <gmp.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#define SIEVE_LIMIT (1u << 17)
#define WINDOW (1u << 16)

int main(int argc, char **argv)
{
    if (argc < 5) {
        fprintf(stderr, "usage: gen_safe BITS COUNT RES8 SEED\n");
        return 2;
    }
    int bits = atoi(argv[1]), count = atoi(argv[2]), res8 = atoi(argv[3]);
    unsigned long seed = strtoul(argv[4], NULL, 10);
    if (res8 != 3 && res8 != 7)
        return 2;
    unsigned qres4 = res8 == 3 ? 1 : 3;

    unsigned char *comp = calloc(SIEVE_LIMIT + 1, 1);
    uint32_t *pr = malloc(sizeof(uint32_t) * 20000);
    size_t npr = 0;
    for (uint32_t i = 2; i <= SIEVE_LIMIT; i++) {
        if (comp[i])
            continue;
        if (i > 2)
            pr[npr++] = i;
        for (uint64_t j = (uint64_t)i * i; j <= SIEVE_LIMIT; j += i)
            comp[j] = 1;
    }
    gmp_randstate_t st;
    gmp_randinit_mt(st);
    gmp_randseed_ui(st, seed);
    mpz_t q0, q, p, e, x, two;
    mpz_inits(q0, q, p, e, x, two, NULL);
    mpz_set_ui(two, 2);
    unsigned char *ok = malloc(WINDOW);
    int found = 0;
    unsigned long tests = 0;
    while (found < count) {
        mpz_urandomb(q0, st, (mp_bitcnt_t)(bits - 1));
        mpz_setbit(q0, (mp_bitcnt_t)(bits - 2));
        /* force q0 = qres4 (mod 4) */
        mpz_fdiv_q_2exp(q0, q0, 2);
        mpz_mul_2exp(q0, q0, 2);
        mpz_add_ui(q0, q0, qres4);
        memset(ok, 1, WINDOW);
        for (size_t j = 0; j < npr; j++) {
            uint32_t r = pr[j];
            uint32_t a = (uint32_t)mpz_fdiv_ui(q0, r);
            /* q0 + 4 i = 0 (mod r)  and  2 (q0 + 4 i) + 1 = 0 (mod r) */
            uint64_t inv4 = 0;
            for (uint64_t t = 1; t < 4; t++)
                if ((t * r + 1) % 4 == 0) {
                    inv4 = (t * r + 1) / 4;
                    break;
                }
            uint64_t i0 = ((uint64_t)(r - a) % r) * inv4 % r;
            for (uint64_t i = i0; i < WINDOW; i += r)
                ok[i] = 0;
            uint64_t inv2 = (r + 1) / 2;
            uint64_t tgt = ((uint64_t)(r - 1) * inv2 % r + r - a) % r; /* q = -1/2 (mod r) */
            uint64_t i1 = tgt * inv4 % r;
            for (uint64_t i = i1; i < WINDOW; i += r)
                ok[i] = 0;
        }
        for (uint32_t i = 0; i < WINDOW; i++) {
            if (!ok[i])
                continue;
            mpz_add_ui(q, q0, 4ul * i);
            if ((int)mpz_sizeinbase(q, 2) != bits - 1)
                break;
            mpz_sub_ui(e, q, 1);
            mpz_powm(x, two, e, q);
            tests++;
            if (mpz_cmp_ui(x, 1) != 0)
                continue;
            mpz_mul_2exp(p, q, 1);
            mpz_add_ui(p, p, 1);
            mpz_sub_ui(e, p, 1);
            mpz_powm(x, two, e, p);
            tests++;
            if (mpz_cmp_ui(x, 1) != 0)
                continue;
            if (!mpz_probab_prime_p(q, 30) || !mpz_probab_prime_p(p, 30))
                continue;
            if ((int)mpz_sizeinbase(p, 2) != bits || mpz_fdiv_ui(p, 8) != (unsigned)res8)
                continue;
            gmp_printf("%Zd\n", p);
            fflush(stdout);
            found++;
            break;
        }
    }
    fprintf(stderr, "# %d safe primes of %d bits = %d (mod 8), %lu Fermat tests\n", found, bits, res8, tests);
    return 0;
}
