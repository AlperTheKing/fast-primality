#define _POSIX_C_SOURCE 200809L
#include <gmp.h>
#include <flint/fmpz.h>
#include <stddef.h>
#include <stdint.h>
#include <stdlib.h>
#include <time.h>

_Static_assert(GMP_NUMB_BITS == 64 && sizeof(mp_limb_t) == 8 && sizeof(unsigned long) == 8,
               "the native interfaces require 64-bit limbs and unsigned long");
_Static_assert(sizeof(__mpz_struct) == 16 && offsetof(__mpz_struct, _mp_alloc) == 0 &&
               offsetof(__mpz_struct, _mp_size) == 4 && offsetof(__mpz_struct, _mp_d) == 8,
               "unsupported integer layout");

uint64_t grh_thread_ns(void) {
    struct timespec ts;
    if (clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts)) abort();
    return (uint64_t) ts.tv_sec * 1000000000 + ts.tv_nsec;
}

int grh_flint_probable(mpz_srcptr n) {
    fmpz_t f;
    fmpz_init(f);
    fmpz_set_mpz(f, n);
    int result = fmpz_is_probabprime(f);
    fmpz_clear(f);
    return result;
}
