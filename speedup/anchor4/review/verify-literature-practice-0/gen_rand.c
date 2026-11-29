/* Random primes in a prescribed residue class modulo 8 (reviewer's generator, GMP only).
 * usage: gen_rand BITS COUNT RES8 SEED
 * Candidates are uniform integers with the top bit set and n = RES8 (mod 8); a candidate is
 * kept when mpz_probab_prime_p(n, 30) accepts it.  No other selection.  Decimal, one per line.
 */
#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>

int main(int argc, char **argv)
{
    if (argc < 5) {
        fprintf(stderr, "usage: gen_rand BITS COUNT RES8 SEED\n");
        return 2;
    }
    int bits = atoi(argv[1]), count = atoi(argv[2]);
    unsigned res8 = (unsigned)atoi(argv[3]);
    gmp_randstate_t st;
    gmp_randinit_mt(st);
    gmp_randseed_ui(st, strtoul(argv[4], NULL, 10));
    mpz_t n;
    mpz_init(n);
    int found = 0;
    while (found < count) {
        mpz_urandomb(n, st, (mp_bitcnt_t)bits);
        mpz_setbit(n, (mp_bitcnt_t)(bits - 1));
        mpz_fdiv_q_2exp(n, n, 3);
        mpz_mul_2exp(n, n, 3);
        mpz_add_ui(n, n, res8);
        if ((int)mpz_sizeinbase(n, 2) != bits)
            continue;
        if (!mpz_probab_prime_p(n, 30))
            continue;
        gmp_printf("%Zd\n", n);
        found++;
    }
    return 0;
}
