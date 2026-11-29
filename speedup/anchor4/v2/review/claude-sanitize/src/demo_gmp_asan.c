/* What the sanitizer build of the Makefile can and cannot see.
   A: a limb written one past a heap block INSIDE libgmp (mpn_copyi): no report, because
      libgmp is not instrumented and ASan does not intercept the mpn functions.
   B: the same call through the checked wrapper of mpn_shim.h: reported.
   usage: demo A | demo B */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <gmp.h>
#ifdef A4_MPN_SHIM
#include "mpn_shim.h"
#endif
int main(int argc, char **argv)
{
    (void)argc;
    mp_limb_t src[5] = {1, 2, 3, 4, 5};
    mp_limb_t *volatile dst = malloc(4 * sizeof(mp_limb_t)); /* four limbs */
    mpn_copyi(dst, src, 5);                                  /* five limbs written */
    printf("%s: mpn_copyi wrote 5 limbs into a block of 4 and returned\n", argv[1]);
    free(dst);
    return 0;
}
