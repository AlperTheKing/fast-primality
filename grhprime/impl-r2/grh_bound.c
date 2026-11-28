#include <gmp.h>
#include <flint/arb.h>
#include <flint/fmpz.h>
#include <stdint.h>

/* Inclusive upper cutoff for Theorem 1.1(2) of arXiv:1309.3595v3. */
int grh_prime_base_bound(mpz_srcptr n, uint64_t *cutoff) {
    if (mpz_cmp_ui(n, 3000) < 0) return 0;
    const slong prec = 128;
    arb_t bound;
    arf_t endpoint;
    fmpz_t integer;
    arb_init(bound);
    arf_init(endpoint);
    fmpz_init(integer);
    fmpz_set_mpz(integer, n);
    arb_log_fmpz(bound, integer, prec);
    arb_sqr(bound, bound, prec);
    int ok = arb_is_finite(bound);
    if (ok) {
        arb_get_ubound_arf(endpoint, bound, prec);
        arf_get_fmpz(integer, endpoint, ARF_RND_CEIL);
        ok = fmpz_sgn(integer) > 0 && fmpz_abs_fits_ui(integer);
        if (ok) *cutoff = fmpz_get_ui(integer);
    }
    fmpz_clear(integer);
    arf_clear(endpoint);
    arb_clear(bound);
    return ok;
}
