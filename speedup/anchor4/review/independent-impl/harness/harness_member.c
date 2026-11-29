/*
 * harness_member.c -- white-box driver for the membership tests of a4.c.
 *
 * Includes a verbatim copy of a4.c in which only the name of main() is changed
 * (made at build time with sed; the original file is not touched), builds ONE anchor
 * with a4.c's anchor_build() and asks a4.c's s_member()/t_member() about given elements.
 *
 * stdin, one query per line (decimal):
 *     side n c q v kap uses prim g0 g1 y0 y1
 *   side 0: scalar group (Z/n)^*, g = g0, y = y0 (g1, y1 ignored)
 *   side 1: norm-one group of (Z/n)[X]/(X^2 - c), g = g0 + g1 X, y = y0 + y1 X
 *   g must satisfy g^(q^v) = 1; the anchor is h = g^(q^(v-kap)); prim = the "primitive" flag
 * stdout: 1 if the C code says "y is in <h>" (with the primitive condition if prim), else 0.
 */
#include "a4_copy.c"

int main(void)
{
    char *line = NULL;
    size_t cap = 0;
    mpz_t n, g0, g1, y0, y1;
    mpz_inits(n, g0, g1, y0, y1, NULL);
    while (getline(&line, &cap, stdin) > 0) {
        int side, v, kap, uses, prim;
        long c;
        unsigned long q;
        if (gmp_sscanf(line, "%d %Zd %ld %lu %d %d %d %d %Zd %Zd %Zd %Zd", &side, n, &c, &q, &v, &kap, &uses, &prim, g0,
                       g1, y0, y1) != 12) {
            fprintf(stderr, "bad line\n");
            return 2;
        }
        a4_t *S = calloc(1, sizeof(*S));
        mpz_init_set(S->n, n);
        mpz_inits(S->nm1, S->np1, S->dm, S->dp, S->D, S->E, S->t1, S->t2, S->t3, NULL);
        ctx_init(&S->C, n, c);
        ctx_t *C = &S->C;
        mp_size_t k = C->k;
        size_t T = (size_t)q + 8;
        S->pool_cap = (64 + 2 * (T + (size_t)kap + 8) + 40) * (size_t)k;
        S->pool = xmalloc(sizeof(limb) * S->pool_cap);
        S->slots = calloc(8 * T + 64, sizeof(uint32_t));
        size_t slot_used = 0;
        S->s1 = pool_get(S, 1);
        S->s2 = pool_get(S, 1);
        S->s3 = pool_get(S, 1);
        S->s4 = pool_get(S, 1);
        S->s5 = pool_get(S, 4);
        S->s6 = pool_get(S, 1);
        limb *ebuf = pool_get(S, 2 * 8);
        S->z = elt_view(ebuf, k, 0);
        S->v = elt_view(ebuf, k, 1);
        S->A = elt_view(ebuf, k, 2);
        S->B = elt_view(ebuf, k, 3);
        S->U = elt_view(ebuf, k, 4);
        S->r1 = elt_view(ebuf, k, 5);
        S->r2 = elt_view(ebuf, k, 6);
        S->r3 = elt_view(ebuf, k, 7);
        limb *gb = pool_get(S, 2), *yb = pool_get(S, 2), *tmp = pool_get(S, 1);
        limbs_from_mpz(tmp, k, g0);
        to_form(C, gb, tmp);
        limbs_from_mpz(tmp, k, g1);
        to_form(C, gb + k, tmp);
        limbs_from_mpz(tmp, k, y0);
        to_form(C, yb, tmp);
        limbs_from_mpz(tmp, k, y1);
        to_form(C, yb + k, tmp);
        anchor_t A;
        memset(&A, 0, sizeof(A));
        A.q = (uint32_t)q;
        A.v = v;
        A.kap = kap;
        A.Q = 1;
        for (int i = 0; i < kap; i++)
            A.Q *= q;
        anchor_build(S, &A, gb, side, uses, &slot_used);
        bool res;
        if (side) {
            elt ye = elt_view(yb, k, 0);
            res = t_member(S, &A, &ye, prim);
        } else {
            res = s_member(S, &A, yb, prim);
        }
        printf("%d\n", res ? 1 : 0);
        free(S->pool);
        free(S->slots);
        ctx_clear(&S->C);
        mpz_clears(S->n, S->nm1, S->np1, S->dm, S->dp, S->D, S->E, S->t1, S->t2, S->t3, NULL);
        free(S);
    }
    fflush(stdout);
    mpz_clears(n, g0, g1, y0, y1, NULL);
    free(line);
    return 0;
}
