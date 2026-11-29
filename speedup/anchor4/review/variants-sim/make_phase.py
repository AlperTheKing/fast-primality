#!/usr/bin/env python3
"""Derive a4_phase.c from a4_reviewed_snapshot.c (a4.c as it was when results/*.txt were produced): the same program with wall-clock timers around the phases
of a4_decide and one extra field in the -v line.  Nothing else changes (the patches are
insertions of timer calls at comment markers, checked to be unique).  Optional patches for the
defects reported by the review can be switched on with -D at compile time:

  -DFIX_T1     never use t = 1 as the fixed ring element when c = -1 (finding F1)
  -DFIX_DROPT  final plan may drop the whole torus side when that is cheaper (finding F2)
  -DVAR_V1     ring credit doubled (variant V1 of the task; exponent then NOT proved, timing only)
  -DVAR_V4     Omega >= 5 term + 8 bits (variant V4 of the task; exponent NOT proved, timing only)

Usage: make_phase.py  ->  writes a4_phase.c next to this script
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
src = open(os.path.join(HERE, "a4_reviewed_snapshot.c")).read()   # a4.c of 20:30 (see REPORT.md)


def once(s, old, new):
    assert s.count(old) == 1, (s.count(old), old)
    return s.replace(old, new)


s = src
s = once(s, '#include "../../grhprime/notes/frobenius/sqft3_fast.c"',
         '#include "../../../../grhprime/notes/frobenius/sqft3_fast.c"')

# ---- timers
s = once(s, "/* ================================================================== randomness */",
         """/* ---- review instrumentation: phase timers (wall clock, seconds) */
#define A4_NPH 12
static double a4_ph[A4_NPH];
static double a4_ph_last;
static unsigned long a4_phm[A4_NPH], a4_phs[A4_NPH], a4_ph_lastm, a4_ph_lasts; /* mul / sqr per phase */
static ctx_t *a4_ph_C;
static double ph_now(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC_RAW, &ts); /* nanosecond resolution on macOS */
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}
#define PH(i) do { double ph_t_ = ph_now(); a4_ph[i] += ph_t_ - a4_ph_last; a4_ph_last = ph_t_; \
        if (a4_ph_C) { a4_phm[i] += a4_ph_C->cnt_mul - a4_ph_lastm; a4_phs[i] += a4_ph_C->cnt_sqr - a4_ph_lasts; \
                       a4_ph_lastm = a4_ph_C->cnt_mul; a4_ph_lasts = a4_ph_C->cnt_sqr; } } while (0)

/* ================================================================== randomness */""")

s = once(s, """    memset(out, 0, sizeof(*out));
    out->why = "";
    out->bits = (int)mpz_sizeinbase(n, 2);""",
         """    memset(out, 0, sizeof(*out));
    memset(a4_ph, 0, sizeof(a4_ph));
    memset(a4_phm, 0, sizeof(a4_phm));
    memset(a4_phs, 0, sizeof(a4_phs));
    a4_ph_C = NULL;
    a4_ph_lastm = a4_ph_lasts = 0;
    a4_ph_last = ph_now();
    out->why = "";
    out->bits = (int)mpz_sizeinbase(n, 2);""")

marks = [
    ("    /* fixed scalar base: least prime with Jacobi symbol -1 */", 0),          # trial division, square
    ("    /* ---- which fixed chain first?  Estimate both plans with every proposed prime", 1),  # setup
    ("    S->tfix = tf;", 2),                                                       # chain choice, fixed element
    ("    /* ---- scalar anchors from the components of w */", 3),                  # first fixed chain
    ("    /* ---- after a scalar chain: is a separate torus chain worth its cost? */", 4),  # scalar components
    ("    /* ---- torus anchors from the components of u0^((n+1)/Fp) */", 5),       # torus chain (if separate)
    ("    /* ---- final plan with the anchors actually retained */", 6),            # torus components
    ("    /* ---- membership tables */", 7),                                        # final plan
    ("    /* ---- ring rounds */", 8),                                              # tables
    ("    /* ---- scalar rounds; t1 keeps the exponent (n-1)/dm */", 9),            # ring rounds
]
for text, i in marks:
    s = once(s, text, f"    PH({i});\n{text}")
s = once(s, """    verdict = A4_PROBABLE;
    a4_why = "";

done:""", """    PH(10);
    verdict = A4_PROBABLE;
    a4_why = "";

done:""")
s = once(s, """    free(S);
    if (verdict == A4_FALLBACK) {""", """    free(S);
    PH(11);
    if (verdict == A4_FALLBACK) {""")
s = once(s, """    ctx_init(&S->C, n, c);
    ctx_t *C = &S->C;""", """    ctx_init(&S->C, n, c);
    ctx_t *C = &S->C;
    a4_ph_C = C;""")
s = once(s, """done:
    out->verdict = verdict;""", """done:
    a4_ph_C = NULL;
    out->verdict = verdict;""")

# ---- -v line: phases in ns, and the time of one Miller-Rabin round measured as in `bench`
s = once(s, """        a4_result_t Rr;
        double t0 = now_seconds();
        a4_decide(n, k_target, &Rr);
        double t1 = now_seconds();
        printf("%s", verdict_name(Rr.verdict));""",
         """        a4_result_t Rr;
        double t0 = now_seconds();
        a4_decide(n, k_target, &Rr);
        double t1 = now_seconds();
        double ph_keep[A4_NPH];
        unsigned long phm_keep[A4_NPH], phs_keep[A4_NPH];
        memcpy(ph_keep, a4_ph, sizeof(ph_keep));
        memcpy(phm_keep, a4_phm, sizeof(phm_keep));
        memcpy(phs_keep, a4_phs, sizeof(phs_keep));
        double m0 = ph_now();
        if (a4_verbose && mpz_cmp_ui(n, 200) > 0)
            mr_rounds(n, 8, NULL, NULL, NULL);
        double m1 = ph_now();
        printf("%s", verdict_name(Rr.verdict));""")
s = once(s, """        printf("\\n");
    }
    free(line);
    mpz_clear(n);
    return 0;
}""", """        if (a4_verbose) {
            printf(" mr1_ns=%.0f ph=", (m1 - m0) * 1e9 / 8);
            for (int j = 0; j < A4_NPH; j++)
                printf("%s%.0f", j ? "," : "", ph_keep[j] * 1e9);
            printf(" phm=");
            for (int j = 0; j < A4_NPH; j++)
                printf("%s%lu", j ? "," : "", phm_keep[j]);
            printf(" phs=");
            for (int j = 0; j < A4_NPH; j++)
                printf("%s%lu", j ? "," : "", phs_keep[j]);
        }
        printf("\\n");
    }
    free(line);
    mpz_clear(n);
    return 0;
}""")

# ---- optional fixes (compile-time)
s = once(s, "        for (limb tt = 1; tt < 4096; tt++) {",
         """#ifdef FIX_T1
        /* c = -1, t = 1: conj(1+X)/(1+X) = -X has order 4, no odd torus anchor can come from it */
        for (limb tt = (c == -1 ? 2 : 1); tt < 4096; tt++) {
#else
        for (limb tt = 1; tt < 4096; tt++) {
#endif""")
s = once(s, """    double cost = best_plan(bits, S->D, S->dm, k_target, ring_cost, &R, &r);
    if (R < 0 || cost > sq_cost) {""",
         """    double cost = best_plan(bits, S->D, S->dm, k_target, ring_cost, &R, &r);
#ifdef FIX_DROPT
    if (have_u0) {
        /* the same plan without the torus side: ring round at the scalar-only cost */
        int R0, r0;
        ring_credit(S, &hm, kapm, usem, NULL, NULL, NULL, S->t3);
        double c0 = best_plan(bits, S->t3, S->dm, k_target, COST_RING, &R0, &r0);
        if (R0 >= 0 && (R < 0 || c0 < cost - 1e-9)) {
            for (int i = 0; i < hp.n; i++)
                usep[i] = 0;
            mpz_set_ui(S->dp, 1);
            mpz_set(S->D, S->t3);
            ring_cost = COST_RING;
            cost = c0;
            R = R0;
            r = r0;
        }
    }
#endif
    if (R < 0 || cost > sq_cost) {""")

# ---- hypothetical credits of the task (timing experiments only: the printed exponent of such a
#      build is NOT proved)
s = once(s, """            mpz_ui_pow_ui(t, hp->q[i], (unsigned long)kapp[i]);
            mpz_mul(D, D, t);
        }
    mpz_clear(t);
}""", """            mpz_ui_pow_ui(t, hp->q[i], (unsigned long)kapp[i]);
            mpz_mul(D, D, t);
        }
#ifdef VAR_V1
    mpz_mul_2exp(D, D, 1); /* V1: 2-part credited 2^(kappa+1) */
#endif
    mpz_clear(t);
}""")
s = once(s, """    long e5 = ilog2z(x);
    if (e5 < best)""", """    long e5 = ilog2z(x);
#ifdef VAR_V4
    e5 += 8; /* V4: 30 anchored bits instead of 32 */
#endif
    if (e5 < best)""")
s = once(s, """    double e5 = 4.0 * R * lD + 4.0 * r * ld;
    return e5 < best ? e5 : best;""", """    double e5 = 4.0 * R * lD + 4.0 * r * ld;
#ifdef VAR_V4
    e5 += 8.0;
#endif
    return e5 < best ? e5 : best;""")

open(os.path.join(HERE, "a4_phase.c"), "w").write(s)
print("a4_phase.c written,", s.count("PH("), "PH occurrences")
