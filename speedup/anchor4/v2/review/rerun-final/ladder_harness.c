/* review harness: calls ladder_oriented() of a4v2.c (unmodified copy, main renamed) and
   the chain in R that the program uses as its fallback, on cases read from stdin.
   input lines:  n c t e      (decimal)
   output lines: OK e0 e1 | NONUNIT | UNUSABLE   then   CHAIN e0 e1 | CHAIN-NONUNIT */
#include "a4v2_nomain.c"

int main(void)
{
    char *line = NULL;
    size_t cap = 0;
    mpz_t n, e, x0, x1, t0;
    mpz_inits(n, e, x0, x1, t0, NULL);
    while (getline(&line, &cap, stdin) > 0) {
        long c;
        unsigned long t;
        if (gmp_sscanf(line, "%Zd %ld %lu %Zd", n, &c, &t, e) != 4)
            continue;
        ctx_t C;
        ctx_init(&C, n, c);
        mp_size_t k = C.k;
        limb *buf = xmalloc(sizeof(limb) * (size_t)(20 * k + 8));
        elt lad = {buf, buf + k}, W = {buf + 2 * k, buf + 3 * k}, ref = {buf + 4 * k, buf + 5 * k},
            tmp = {buf + 6 * k, buf + 7 * k};
        limb *s1 = buf + 8 * k, *s2 = buf + 9 * k;
        int st = ladder_oriented(&C, &lad, (limb)t, e, buf + 10 * k);
        if (st == LADDER_OK) {
            elt_to_mpz(&C, x0, x1, &lad);
            gmp_printf("OK %Zd %Zd", x0, x1);
        } else {
            printf(st == LADDER_NONUNIT ? "NONUNIT" : "UNUSABLE");
        }
        r_pow_fixed(&C, &W, (limb)t, e, s1, s2);
        r_norm(&C, s1, &W);
        from_form(&C, s2, s1);
        mpz_from_limbs(t0, s2, k);
        if (mpz_invert(t0, t0, n)) {
            limbs_from_mpz(s2, k, t0);
            to_form(&C, s1, s2);
            r_conj(&C, &tmp, &W);
            r_sqr(&C, &tmp, &tmp);
            r_scal(&C, &ref, s1, &tmp);
            elt_to_mpz(&C, x0, x1, &ref);
            gmp_printf(" CHAIN %Zd %Zd\n", x0, x1);
        } else {
            printf(" CHAIN-NONUNIT\n");
        }
        free(buf);
        ctx_clear(&C);
    }
    return 0;
}
