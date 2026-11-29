/* Test the production decision function without parsing a billion decimal digits.
   Load as a temporary shared library from checks.py. */
#include "../../a4.c"
#include <limits.h>
#include <sys/mman.h>

int review_wide_input(void)
{
    if (GMP_NUMB_BITS != 64 || sizeof(int) != 4 || sizeof(long) != 8)
        return -1;
    const size_t m = (size_t)1 << 30;
    const size_t stride = m / GMP_NUMB_BITS;
    const size_t count = 3 * stride + 1;
    const size_t bytes = count * sizeof(mp_limb_t);
    mp_limb_t *limbs = mmap(NULL, bytes, PROT_READ | PROT_WRITE,
                            MAP_ANON | MAP_PRIVATE, -1, 0);
    if (limbs == MAP_FAILED)
        return -1;
    /* (2^m + 1)^3. Untouched anonymous pages supply the zero limbs. */
    limbs[0] = 1;
    limbs[stride] = 3;
    limbs[2 * stride] = 3;
    limbs[3 * stride] = 1;
    mpz_t n;
    mpz_roinit_n(n, limbs, (mp_size_t)count);
    a4_result_t out;
    a4_bound_override = 2;
    int verdict = a4_decide(n, 128, &out);
    printf("wide input: actual bits=%zu, printed bits=%d, verdict=%s, why=%s\n",
           mpz_sizeinbase(n, 2), out.bits, verdict_name(verdict), out.why);
    munmap(limbs, bytes);
    return verdict == A4_PRIME;
}
