/* candidate filter for the review: prints the input lines that GMP calls probable primes.
   This is only a filter; every number that is used afterwards is proved prime in Python
   (plib.py).  Usage: pp [-s] [-1]   (-s: also require 2n+1 probable prime; -1: stop after the first hit) */
#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
int main(int argc, char **argv)
{
    int safe = 0, first = 0;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "-s")) safe = 1;
        if (!strcmp(argv[i], "-1")) first = 1;
    }
    mpz_t n, m;
    mpz_init(n);
    mpz_init(m);
    char *line = NULL;
    size_t cap = 0;
    while (getline(&line, &cap, stdin) > 0) {
        if (mpz_set_str(n, line, 10) != 0)
            continue;
        if (!mpz_probab_prime_p(n, 1))
            continue;
        if (safe) {
            mpz_mul_2exp(m, n, 1);
            mpz_add_ui(m, m, 1);
            if (!mpz_probab_prime_p(m, 1))
                continue;
        }
        gmp_printf("%Zd\n", n);
        fflush(stdout);
        if (first)
            break;
    }
    return 0;
}
