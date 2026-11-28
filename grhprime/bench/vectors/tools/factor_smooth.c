/* factor_smooth.c: partial factorization with FLINT's ECM-based fmpz_factor_smooth.
   Usage: factor_smooth N_DECIMAL BITS     prints "F p e" lines; the last factor may be composite.
   Only used to find a factored part of n-1; every factor is re-checked by the verifier. */
#include <flint/fmpz.h>
#include <flint/fmpz_factor.h>
#include <stdio.h>
#include <stdlib.h>
int main(int argc, char **argv) {
    fmpz_t n; fmpz_init(n); fmpz_set_str(n, argv[1], 10);
    fmpz_factor_t f; fmpz_factor_init(f);
    fmpz_factor_smooth(f, n, atol(argv[2]), 0);
    for (slong i = 0; i < f->num; i++) { printf("F "); fmpz_print(f->p + i); printf(" %ld\n", (long)f->exp[i]); }
    return 0;
}
