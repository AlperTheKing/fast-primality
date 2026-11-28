/* flint_prove.c: decide primality with FLINT's fmpz_is_prime (a proof: it returns 1 only
   for proven primes, using Pocklington/Morrison-type tests or APR-CL as needed).
   Usage: flint_prove N_DECIMAL ...     prints "<N> <result> <flint version>" per argument. */
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <stdio.h>
int main(int argc, char **argv) {
    for (int i = 1; i < argc; i++) {
        fmpz_t n; fmpz_init(n); fmpz_set_str(n, argv[i], 10);
        int r = fmpz_is_prime(n);
        printf("%s %d %s\n", argv[i], r, FLINT_VERSION);
        fmpz_clear(n);
    }
    return 0;
}
