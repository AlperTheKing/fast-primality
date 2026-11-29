/* fermat2.c -- search filter only: prints 1 if 2^(n-1) = 1 mod n, else 0, per decimal line.
   Used by gen_giants.py to discard composites quickly among ~5800-bit candidates; every
   survivor is then labelled by the pure-Python BPSW of pf_common.py.  a4v2 is not involved. */
#include <gmp.h>
#include <stdio.h>
int main(void)
{
    mpz_t n, e, r, two;
    mpz_inits(n, e, r, two, NULL);
    mpz_set_ui(two, 2);
    while (gmp_scanf("%Zd", n) == 1) {
        mpz_sub_ui(e, n, 1);
        mpz_powm(r, two, e, n);
        puts(mpz_cmp_ui(r, 1) == 0 ? "1" : "0");
        fflush(stdout);
    }
    return 0;
}
