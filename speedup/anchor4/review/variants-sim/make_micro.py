#!/usr/bin/env python3
"""Derive a4_micro.c from a4_reviewed_snapshot.c (a4.c as it was when results/*.txt were produced): the original main is renamed and a micro-benchmark main is
appended that times the primitives of the kernel for the moduli read from stdin, in the same
process as one Miller-Rabin round (mr_rounds(n, 8) / 8, as `a4 bench` measures it).

Output, one line per modulus:
  bits a c t mr1 mul sqr rsqr rmul rfix msmall mdbl jac inv     (times in ns; minimum of 5 batches)
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
s = open(os.path.join(HERE, "a4_reviewed_snapshot.c")).read()   # a4.c of 20:30 (see REPORT.md)


def once(s, old, new):
    assert s.count(old) == 1, (s.count(old), old)
    return s.replace(old, new)


s = once(s, '#include "../../grhprime/notes/frobenius/sqft3_fast.c"',
         '#include "../../../../grhprime/notes/frobenius/sqft3_fast.c"')
s = once(s, "int main(int argc, char **argv)\n{\n    int k_target = 128, i = 1;",
         "int a4_cli_main(int argc, char **argv)\n{\n    int k_target = 128, i = 1;")
s += r'''
/* ================================================================== review: micro-benchmark */

static double mb_now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC_RAW, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

#define MB_BATCH 5
#define MB_TIME(result, iters, body)                         \
    do {                                                      \
        double best_ = 1e30;                                  \
        for (int b_ = 0; b_ < MB_BATCH; b_++) {               \
            double t0_ = mb_now();                            \
            for (long it_ = 0; it_ < (iters); it_++) {        \
                body;                                         \
            }                                                 \
            double t1_ = (mb_now() - t0_) / (double)(iters);  \
            if (t1_ < best_)                                  \
                best_ = t1_;                                  \
        }                                                     \
        (result) = best_ * 1e9;                               \
    } while (0)

int main(void)
{
    char *line = NULL;
    size_t cap = 0;
    mpz_t n, t, xs[16], y;
    mpz_init(n);
    mpz_init(t);
    mpz_init(y);
    for (int i = 0; i < 16; i++)
        mpz_init(xs[i]);
    primes_init(4096);
    printf("# bits a c t mr1 mul sqr rsqr rmul rfix msmall mdbl jac inv (ns)\n");
    while (getline(&line, &cap, stdin) > 0) {
        if (mpz_set_str(n, line, 10) != 0 || mpz_cmp_ui(n, 1000) < 0)
            continue;
        int bits = (int)mpz_sizeinbase(n, 2);
        unsigned n4 = (unsigned)(mpz_getlimbn(n, 0) & 3);
        uint32_t a = 0;
        for (size_t i = 0; i < g_nprime; i++)
            if (mpz_ui_kronecker(g_prime[i], n) == -1) {
                a = g_prime[i];
                break;
            }
        long c = n4 == 3 ? -1 : (mpz_getlimbn(n, 0) & 7) == 5 ? 2 : (long)a;
        limb tf = 0;
        for (limb tt = 1; tt < 4096; tt++) {
            mpz_set_ui(t, tt * tt);
            if (c >= 0)
                mpz_sub_ui(t, t, (unsigned long)c);
            else
                mpz_add_ui(t, t, (unsigned long)(-c));
            if (mpz_jacobi(t, n) == -1) {
                tf = tt;
                break;
            }
        }
        ctx_t C;
        ctx_init(&C, n, c);
        mp_size_t k = C.k;
        limb *buf = xmalloc(sizeof(limb) * (size_t)(8 * k));
        limb *u = buf, *v = buf + k, *w = buf + 2 * k, *s1 = buf + 3 * k, *s2 = buf + 4 * k;
        elt z1, z2, z3;
        elt_alloc(&C, &z1);
        elt_alloc(&C, &z2);
        elt_alloc(&C, &z3);
        a4_uniform(&C, u, 1);
        a4_uniform(&C, v, 1);
        a4_uniform(&C, z1.e0, 1);
        a4_uniform(&C, z1.e1, 1);
        a4_uniform(&C, z2.e0, 1);
        a4_uniform(&C, z2.e1, 1);
        for (int i = 0; i < 16; i++) {
            a4_uniform(&C, w, 1);
            mpz_from_limbs(xs[i], w, k);
        }
        /* iteration counts: about 1 ms per batch */
        double est = 30.0 * (bits / 512.0) * (bits / 512.0); /* ns per multiplication, rough */
        long it = (long)(1e6 / est) + 20;
        double mr1, mul, sqr, rsqr, rmul, rfix, msmall, mdbl, jac, inv;
        {
            double best = 1e30;
            for (int b = 0; b < MB_BATCH; b++) {
                double t0 = mb_now();
                mr_rounds(n, 8, NULL, NULL, NULL);
                double t1 = (mb_now() - t0) / 8;
                if (t1 < best)
                    best = t1;
            }
            mr1 = best * 1e9;
        }
        MB_TIME(mul, it, mmul(&C, w, u, v));
        MB_TIME(sqr, it, mmul(&C, w, u, u));
        MB_TIME(rsqr, it / 2, r_sqr(&C, &z3, &z1));
        MB_TIME(rmul, it / 3, r_mul(&C, &z3, &z1, &z2));
        MB_TIME(rfix, it, r_mul_fixed(&C, &z3, &z1, tf ? tf : 1, s1, s2));
        MB_TIME(msmall, it * 4, mod_mul_small(&C, w, u, a > 2 ? a : 3));
        MB_TIME(mdbl, it * 4, mod_dbl(&C, w, u));
        volatile int sink = 0;
        MB_TIME(jac, it / 8 + 4, sink += mpz_jacobi(xs[it_ & 15], n));
        MB_TIME(inv, it / 16 + 4, sink += mpz_invert(y, xs[it_ & 15], n));
        printf("%d %u %ld %lu %.1f %.2f %.2f %.2f %.2f %.2f %.2f %.2f %.1f %.1f\n", bits, a, c, (unsigned long)tf, mr1,
               mul, sqr, rsqr, rmul, rfix, msmall, mdbl, jac, inv);
        fflush(stdout);
        elt_free(&z1);
        elt_free(&z2);
        elt_free(&z3);
        free(buf);
        ctx_clear(&C);
    }
    return 0;
}
'''
open(os.path.join(HERE, "a4_micro.c"), "w").write(s)
print("a4_micro.c written")
