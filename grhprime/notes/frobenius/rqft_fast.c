/* rqft_fast.c -- fast evaluation of the random quadratic test RQFT (rqft_spec.md, sections 2 and 5),
 * together with a literal evaluation of the same test (spec section 2) for cross-checking.
 *
 * Build:
 *     cc -O2 -o rqft_fast rqft_fast.c $(pkg-config --cflags --libs gmp)
 *
 * Fast path (spec section 5).  Q = -c, z = x^2/Q (an element of norm one), P = b^2/Q - 2 = z + 1/z.
 *   chain  : V_0 = 2, V_1 = P, V_{2i} = V_i^2 - 2, V_{2i+1} = V_i V_{i+1} - P   (1 squaring + 1 product per bit)
 *   power  : one modular power of Q with the library routine                     (1 squaring per bit)
 * The two parts are independent of each other.  All decisions are taken from (V_k, V_{k+1}), from one or
 * more earlier chain states, and from powers of Q; see qft_fast() for the two residue classes of n mod 4.
 *
 * The chain uses the library's internal reduction kernels (exported symbols of libgmp 6.3.0, the same
 * ones the library's own modular power uses): __gmpn_redc_1 below REDC_N_MIN_LIMBS limbs, __gmpn_redc_n
 * from there on.  Compile with -DPORTABLE_REDUCTION to use plain division instead (slow, for checking).
 *
 * Modes (all read decimal integers):
 *     rqft_fast pair [--core] [--literal] [--check] [--novalues]   < lines "N B C"
 *           one result line per input line:   verdict stage j w1 w0 y1 y0      ("-" = absent)
 *           --core: omit steps S1, S2.  --literal: use the literal evaluation.  --check: run both
 *           evaluations and abort on any difference.  --novalues: do not compute w and y (fast path).
 *     rqft_fast mc [--core] [--check]                               < lines "N TRIALS SEED"
 *           random pairs; one line of counts per input line.
 *     rqft_fast exhaust LO HI [--list] [--check] [--allpairs]
 *           every pair for every odd n in [LO, HI], steps S1, S2 omitted; counts per n.
 *     rqft_fast genprimes COUNT MINBITS MAXBITS SEED
 *     rqft_fast bench BITS CLASS REPS SEED        (CLASS = 1 or 3: n mod 4)
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <gmp.h>

#ifndef PORTABLE_REDUCTION
extern mp_limb_t __gmpn_redc_1(mp_ptr, mp_ptr, mp_srcptr, mp_size_t, mp_limb_t);
extern void __gmpn_redc_n(mp_ptr, mp_ptr, mp_srcptr, mp_size_t, mp_srcptr);
extern void __gmpn_binvert(mp_ptr, mp_srcptr, mp_size_t, mp_ptr);
extern mp_size_t __gmpn_binvert_itch(mp_size_t);
#endif

#define BOUND 50000            /* trial-division bound B of the source */
#define REDC_N_MIN_LIMBS 43    /* switch point of this build's own modular power */

enum { V_COMPOSITE = 0, V_PROBABLE_PRIME = 1, V_SKIP = 2 };
enum { ST_NONE = 0, ST_TRIAL, ST_SQUARE, ST_GCD, ST_SYMBOLS, ST_STEP3, ST_STEP4, ST_STEP5, ST_PASS };
static const char *verdict_name[] = {"composite", "probable_prime", "skip"};
static const char *stage_name[] = {"none", "trial", "square", "gcd", "symbols", "step3", "step4", "step5", "pass"};

typedef struct {
    int verdict, stage;
    long j;              /* on pass: -1 if x^s = 1, else j with x^(2^j s) = -1 */
    int have_values;     /* w = x^((n+1)/2) and y = x^(n+1) are filled in */
    mpz_t w1, w0, y1, y0;
} result_t;

static void result_init(result_t *r) { mpz_inits(r->w1, r->w0, r->y1, r->y0, NULL); r->have_values = 0; r->j = 0; }
static void result_clear(result_t *r) { mpz_clears(r->w1, r->w0, r->y1, r->y0, NULL); }

static double now(void) {
    struct timespec ts;
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

/* ------------------------------------------------------------------------------------------------ */
/* Steps S1, S2: trial division by the primes <= min(BOUND, sqrt n), perfect-square test.              */

static unsigned *small_primes;
static int n_small_primes;
static mpz_t primorial;        /* product of all primes <= BOUND */

static void init_tables(void) {
    char *composite = calloc(BOUND + 1, 1);
    small_primes = malloc(sizeof(unsigned) * 6000);
    for (unsigned i = 2; i <= BOUND; i++) {
        if (composite[i]) continue;
        small_primes[n_small_primes++] = i;
        for (unsigned long j = (unsigned long)i * i; j <= BOUND; j += i) composite[j] = 1;
    }
    free(composite);
    mpz_init_set_ui(primorial, 1);
    unsigned long chunk = 1;
    for (int i = 0; i < n_small_primes; i++) {
        if (chunk > (~0UL) / small_primes[i]) { mpz_mul_ui(primorial, primorial, chunk); chunk = 1; }
        chunk *= small_primes[i];
    }
    mpz_mul_ui(primorial, primorial, chunk);
}

/* returns ST_TRIAL, ST_SQUARE or ST_NONE */
static int prescreen_stage(mpz_srcptr n) {
    if (mpz_cmp_ui(n, (unsigned long)BOUND * BOUND) < 0) {
        unsigned long v = mpz_get_ui(n);
        for (int i = 0; i < n_small_primes; i++) {
            unsigned long p = small_primes[i];
            if (p * p > v) break;
            if (v % p == 0) return ST_TRIAL;
        }
    } else {                     /* here sqrt(n) >= BOUND: every prime <= BOUND is tried */
        mpz_t g;
        mpz_init(g);
        mpz_gcd(g, n, primorial);
        int hit = mpz_cmp_ui(g, 1) != 0;
        mpz_clear(g);
        if (hit) return ST_TRIAL;
    }
    if (mpz_perfect_square_p(n)) return ST_SQUARE;
    return ST_NONE;
}

/* ------------------------------------------------------------------------------------------------ */
/* Steps P2, P3 for one pair with 1 <= b, c < n: ST_GCD, ST_SYMBOLS or ST_NONE (pair qualifies).       */

static int qsymbol(mpz_srcptr a, mpz_srcptr n) { return mpz_jacobi(a, n); }   /* (a/n), n odd > 0 */

static int pair_stage(mpz_srcptr n, mpz_srcptr b, mpz_srcptr c, mpz_t t1, mpz_t t2) {
    mpz_mul(t1, b, b);
    mpz_addmul_ui(t1, c, 4);                 /* t1 = b^2 + 4c */
    int s1 = qsymbol(t1, n);
    if (s1 == 0) {                           /* gcd(b^2+4c, n) > 1: proper divisor unless n | b^2+4c */
        mpz_gcd(t2, t1, n);
        if (mpz_cmp(t2, n) != 0) return ST_GCD;
    }
    mpz_sub(t2, n, c);                       /* -c mod n */
    int s2 = qsymbol(t2, n);
    if (s2 == 0) return ST_GCD;              /* 1 <= c < n, so gcd(c, n) is a proper divisor */
    mpz_gcd(t2, b, n);
    if (mpz_cmp_ui(t2, 1) != 0) return ST_GCD;   /* 1 <= b < n, so it is a proper divisor */
    return (s1 == -1 && s2 == 1) ? ST_NONE : ST_SYMBOLS;
}

/* ------------------------------------------------------------------------------------------------ */
/* Literal evaluation of steps S3, S4, S5 in R = (Z/n)[x]/(x^2 - b x - c); u1*x + u0 is (u1, u0).     */

typedef struct { mpz_t a, d, e, h; } ring_tmp_t;

/* (r1, r0) = (u1, u0)(v1, v0); the outputs may alias the inputs */
static void ring_mul(mpz_t r1, mpz_t r0, mpz_srcptr u1, mpz_srcptr u0, mpz_srcptr v1, mpz_srcptr v0,
                     mpz_srcptr n, mpz_srcptr b, mpz_srcptr c, ring_tmp_t *T) {
    mpz_mul(T->h, u1, v1);                   /* coefficient of x^2 */
    mpz_mod(T->h, T->h, n);
    mpz_mul(T->a, u1, v0);
    mpz_addmul(T->a, u0, v1);
    mpz_addmul(T->a, b, T->h);
    mpz_mul(T->d, u0, v0);
    mpz_addmul(T->d, c, T->h);
    mpz_mod(r1, T->a, n);
    mpz_mod(r0, T->d, n);
}

static void ring_pow(mpz_t r1, mpz_t r0, mpz_srcptr u1, mpz_srcptr u0, mpz_srcptr e,
                     mpz_srcptr n, mpz_srcptr b, mpz_srcptr c, ring_tmp_t *T) {
    mpz_t p1, p0;
    mpz_init_set_ui(p1, 0);
    mpz_init_set_ui(p0, 1);
    for (long i = (long)mpz_sizeinbase(e, 2) - 1; i >= 0; i--) {
        ring_mul(p1, p0, p1, p0, p1, p0, n, b, c, T);
        if (mpz_tstbit(e, i)) ring_mul(p1, p0, p1, p0, u1, u0, n, b, c, T);
    }
    mpz_set(r1, p1);
    mpz_set(r0, p0);
    mpz_clears(p1, p0, NULL);
}

static void qft_literal(mpz_srcptr n, mpz_srcptr b, mpz_srcptr c, result_t *res) {
    ring_tmp_t T;
    mpz_t one, zero, e, u1, u0, nm1, mc;
    mpz_inits(T.a, T.d, T.e, T.h, e, u1, u0, nm1, mc, NULL);
    mpz_init_set_ui(one, 1);
    mpz_init_set_ui(zero, 0);
    mpz_sub_ui(nm1, n, 1);
    mpz_neg(mc, c);
    mpz_mod(mc, mc, n);

    /* S3 */
    mpz_add_ui(e, n, 1);
    mpz_fdiv_q_2exp(e, e, 1);
    ring_pow(res->w1, res->w0, one, zero, e, n, b, c, &T);
    ring_mul(res->y1, res->y0, res->w1, res->w0, res->w1, res->w0, n, b, c, &T);
    res->have_values = 1;
    res->j = 0;
    if (mpz_sgn(res->w1) != 0) { res->verdict = V_COMPOSITE; res->stage = ST_STEP3; goto done; }
    /* S4 */
    if (mpz_sgn(res->y1) != 0 || mpz_cmp(res->y0, mc) != 0) { res->verdict = V_COMPOSITE; res->stage = ST_STEP4; goto done; }
    /* S5 */
    mpz_mul(e, n, n);
    mpz_sub_ui(e, e, 1);
    long r = (long)mpz_scan1(e, 0);
    mpz_fdiv_q_2exp(e, e, r);
    ring_pow(u1, u0, one, zero, e, n, b, c, &T);
    if (mpz_sgn(u1) == 0 && mpz_cmp_ui(u0, 1) == 0) { res->verdict = V_PROBABLE_PRIME; res->stage = ST_PASS; res->j = -1; goto done; }
    for (long j = 0; j <= r - 2; j++) {
        if (mpz_sgn(u1) == 0 && mpz_cmp(u0, nm1) == 0) { res->verdict = V_PROBABLE_PRIME; res->stage = ST_PASS; res->j = j; goto done; }
        ring_mul(u1, u0, u1, u0, u1, u0, n, b, c, &T);
    }
    res->verdict = V_COMPOSITE;
    res->stage = ST_STEP5;
done:
    mpz_clears(T.a, T.d, T.e, T.h, e, u1, u0, nm1, mc, one, zero, NULL);
}

/* ------------------------------------------------------------------------------------------------ */
/* Residues in reduced form a*2^(64 nl) mod n, canonical in [0, n), for the chain.                    */

typedef struct {
    mp_size_t nl;
    mp_limb_t *np;       /* modulus */
    mp_limb_t ninv;      /* -1/n mod 2^64 */
    mp_limb_t *ip;       /* 1/n mod 2^(64 nl), block reduction only */
    int use_n;
    mp_limb_t *tp;       /* 2 nl + 2 limbs of scratch */
    mpz_t nz, tz;
} mctx_t;

static void mctx_init(mctx_t *M, mpz_srcptr n) {
    mp_size_t nl = mpz_size(n);
    M->nl = nl;
    M->np = malloc(sizeof(mp_limb_t) * nl);
    mpn_copyi(M->np, mpz_limbs_read(n), nl);
    mp_limb_t inv = M->np[0];
    for (int k = 0; k < 6; k++) inv *= 2 - M->np[0] * inv;
    M->ninv = -inv;
    M->ip = NULL;
    M->use_n = 0;
#ifndef PORTABLE_REDUCTION
    if (nl >= REDC_N_MIN_LIMBS) {
        M->use_n = 1;
        M->ip = malloc(sizeof(mp_limb_t) * nl);
        mp_limb_t *scratch = malloc(sizeof(mp_limb_t) * (__gmpn_binvert_itch(nl) + 2 * nl + 16));
        __gmpn_binvert(M->ip, M->np, nl, scratch);
        free(scratch);
    }
#endif
    M->tp = malloc(sizeof(mp_limb_t) * (2 * nl + 2));
    mpz_init_set(M->nz, n);
    mpz_init(M->tz);
}

static void mctx_clear(mctx_t *M) {
    free(M->np);
    free(M->ip);
    free(M->tp);
    mpz_clears(M->nz, M->tz, NULL);
}

/* r = t / 2^(64 nl) mod n, canonical; t has 2 nl limbs, t < n * 2^(64 nl); t is destroyed */
static inline void reduce(mp_limb_t *r, mp_limb_t *t, mctx_t *M) {
#ifdef PORTABLE_REDUCTION
    /* r = t * 2^(-64 nl) mod n by plain arithmetic */
    mpz_import(M->tz, 2 * M->nl, -1, sizeof(mp_limb_t), 0, 0, t);
    mpz_t rinv;
    mpz_init_set_ui(rinv, 1);
    mpz_mul_2exp(rinv, rinv, 64 * M->nl);
    mpz_invert(rinv, rinv, M->nz);
    mpz_mul(M->tz, M->tz, rinv);
    mpz_mod(M->tz, M->tz, M->nz);
    mpz_clear(rinv);
    mp_size_t sz = mpz_size(M->tz);
    mpn_copyi(r, mpz_limbs_read(M->tz), sz);
    mpn_zero(r + sz, M->nl - sz);
#else
    if (M->use_n) {
        __gmpn_redc_n(r, t, M->np, M->nl, M->ip);
    } else {
        mp_limb_t cy = __gmpn_redc_1(r, t, M->np, M->nl, M->ninv);
        if (cy || mpn_cmp(r, M->np, M->nl) >= 0) mpn_sub_n(r, r, M->np, M->nl);
    }
#endif
}

/* r = (r - k) mod n for canonical r, k */
static inline void submod(mp_limb_t *r, const mp_limb_t *k, mctx_t *M) {
    if (mpn_sub_n(r, r, k, M->nl)) mpn_add_n(r, r, M->np, M->nl);
}

static void to_reduced_form(mp_limb_t *r, mpz_srcptr a, mctx_t *M) {
    mpz_mul_2exp(M->tz, a, 64 * M->nl);
    mpz_mod(M->tz, M->tz, M->nz);
    mp_size_t sz = mpz_size(M->tz);
    mpn_copyi(r, mpz_limbs_read(M->tz), sz);
    mpn_zero(r + sz, M->nl - sz);
}

static void from_reduced_form(mpz_t out, const mp_limb_t *a, mctx_t *M) {
    mp_size_t nl = M->nl;
    mpn_copyi(M->tp, a, nl);
    mpn_zero(M->tp + nl, nl);
    mp_limb_t *w = mpz_limbs_write(out, nl);
    reduce(w, M->tp, M);
    while (nl > 0 && w[nl - 1] == 0) nl--;
    mpz_limbs_finish(out, nl);
}

/* Checkpoints taken while the chain runs through the leading bits of its exponent. */
typedef struct {
    long lt;                    /* number of leading bits that spell t */
    long imax;                  /* indices i = 0..imax are examined at exponents 2^i (2t+1) */
    mp_limb_t *Xt, *Yt;         /* (V_t, V_{t+1}) */
    const mp_limb_t *m2R, *mPR; /* reduced forms of -2 and -P */
    long minus_at;              /* the i with z^(2^i (2t+1)) = -1, or -1 if there is none */
} checkpoints_t;

static inline void checkpoint(checkpoints_t *cp, long cnt, const mp_limb_t *X, const mp_limb_t *Y, mctx_t *M) {
    if (cnt == cp->lt) {
        mpn_copyi(cp->Xt, X, M->nl);
        mpn_copyi(cp->Yt, Y, M->nl);
    } else if (cnt > cp->lt) {
        long i = cnt - cp->lt - 1;
        if (i <= cp->imax && cp->minus_at < 0 && mpn_cmp(X, cp->m2R, M->nl) == 0 && mpn_cmp(Y, cp->mPR, M->nl) == 0)
            cp->minus_at = i;
    }
}

/* On return X = V_k, Y = V_{k+1} in reduced form; k >= 1.  PR, twoR: reduced forms of P and 2. */
static void chain(mctx_t *M, mp_limb_t *X, mp_limb_t *Y, const mp_limb_t *PR, const mp_limb_t *twoR,
                  mpz_srcptr k, checkpoints_t *cp) {
    mp_size_t nl = M->nl;
    mp_limb_t *tp = M->tp;
    long L = (long)mpz_sizeinbase(k, 2);
    if (cp && cp->lt == 0) {                 /* t = 0: (V_0, V_1) = (2, P) */
        mpn_copyi(cp->Xt, twoR, nl);
        mpn_copyi(cp->Yt, PR, nl);
    }
    mpn_copyi(X, PR, nl);                    /* exponent 1: (V_1, V_2) */
    mpn_sqr(tp, PR, nl);
    reduce(Y, tp, M);
    submod(Y, twoR, M);
    long cnt = 1;
    if (cp) checkpoint(cp, cnt, X, Y, M);
    for (long i = L - 2; i >= 0; i--) {
        if (mpz_tstbit(k, i)) {              /* e -> 2e+1: (V_e V_{e+1} - P, V_{e+1}^2 - 2) */
            mpn_mul_n(tp, X, Y, nl);
            reduce(X, tp, M);
            submod(X, PR, M);
            mpn_sqr(tp, Y, nl);
            reduce(Y, tp, M);
            submod(Y, twoR, M);
        } else {                             /* e -> 2e:   (V_e^2 - 2, V_e V_{e+1} - P) */
            mpn_mul_n(tp, X, Y, nl);
            reduce(Y, tp, M);
            submod(Y, PR, M);
            mpn_sqr(tp, X, nl);
            reduce(X, tp, M);
            submod(X, twoR, M);
        }
        cnt++;
        if (cp) checkpoint(cp, cnt, X, Y, M);
    }
}

/* ------------------------------------------------------------------------------------------------ */
/* Fast evaluation of steps S3, S4, S5.  Preconditions: n odd >= 3, 1 <= b, c < n and                  */
/* gcd(b c (b^2 + 4c), n) = 1 (guaranteed after steps P2, P3).  The symbol conditions are not used.    */

static double t_chain_last, t_power_last;      /* split of the last call, for the bench mode */

static void qft_fast(mpz_srcptr n, mpz_srcptr b, mpz_srcptr c, result_t *res, int want_values) {
    mpz_t Q, cinv, P, k, t, e1, g, Vk, Vk1, Vt, Vt1, w, wb, a1, a2, two;
    mpz_inits(Q, cinv, P, k, t, e1, g, Vk, Vk1, Vt, Vt1, w, wb, a1, a2, NULL);
    mpz_init_set_ui(two, 2);
    mctx_t M;
    mctx_init(&M, n);
    mp_size_t nl = M.nl;
    mp_limb_t *buf = malloc(sizeof(mp_limb_t) * nl * 8);
    mp_limb_t *X = buf, *Y = buf + nl, *PR = buf + 2 * nl, *twoR = buf + 3 * nl;
    mp_limb_t *m2R = buf + 4 * nl, *mPR = buf + 5 * nl, *Xt = buf + 6 * nl, *Yt = buf + 7 * nl;
    int class3 = mpz_tstbit(n, 1);             /* n = 3 mod 4 */
    long rp;                                   /* r' : n + 1 = 2^r' s' (class 3), n - 1 = 2^r' s' (class 1) */
    long minus_at = -1;
    res->have_values = 0;
    res->j = 0;

    mpz_sub(Q, n, c);                          /* Q = -c */
    if (!mpz_invert(cinv, c, n)) { fprintf(stderr, "qft_fast: c is not a unit\n"); exit(2); }
    mpz_mul(P, b, b);                          /* P = b^2/Q - 2 = -(b^2/c) - 2 */
    mpz_mod(P, P, n);
    mpz_mul(P, P, cinv);
    mpz_add_ui(P, P, 2);
    mpz_neg(P, P);
    mpz_mod(P, P, n);

    if (class3) mpz_add_ui(a1, n, 1); else mpz_sub_ui(a1, n, 1);
    rp = (long)mpz_scan1(a1, 0);
    mpz_fdiv_q_2exp(t, a1, rp);                /* s' */
    mpz_fdiv_q_2exp(t, t, 1);                  /* t = (s' - 1)/2 */
    mpz_fdiv_q_2exp(k, a1, 2);                 /* k = (n +- 1)/4 = 2^(r'-2) s' */

    /* ---- chain ---- */
    double c0 = now();
    to_reduced_form(PR, P, &M);
    to_reduced_form(twoR, two, &M);
    mpz_sub_ui(a2, n, 2);
    to_reduced_form(m2R, a2, &M);
    mpz_neg(a2, P);
    mpz_mod(a2, a2, n);
    to_reduced_form(mPR, a2, &M);
    checkpoints_t cp;
    cp.lt = mpz_sgn(t) == 0 ? 0 : (long)mpz_sizeinbase(t, 2);
    cp.imax = rp - 2;
    cp.Xt = Xt;
    cp.Yt = Yt;
    cp.m2R = m2R;
    cp.mPR = mPR;
    cp.minus_at = -1;
    chain(&M, X, Y, PR, twoR, k, class3 ? &cp : NULL);
    from_reduced_form(Vk, X, &M);
    from_reduced_form(Vk1, Y, &M);
    double c1 = now();
    t_chain_last = c1 - c0;

    /* ---- powers of Q ---- */
    if (class3) {
        mpz_powm(g, Q, k, n);                  /* g = Q^((n+1)/4) */
    } else {
        mpz_powm(e1, Q, t, n);                 /* e1 = Q^t */
        mpz_mul(g, e1, e1);
        mpz_mod(g, g, n);
        mpz_mul(g, g, Q);
        mpz_mod(g, g, n);                      /* Q^s' */
        mpz_sub_ui(a2, n, 1);
        for (long i = 0; i <= rp - 2; i++) {   /* Q^(2^i s'), i = 0..r'-2 */
            if (minus_at < 0 && mpz_cmp(g, a2) == 0) minus_at = i;
            if (i < rp - 2) { mpz_mul(g, g, g); mpz_mod(g, g, n); }
        }                                      /* g = Q^((n-1)/4) */
    }
    t_power_last = now() - c1;

    /* ---- values of x^((n+1)/2) and x^(n+1), only on request (differential testing) ---- */
    if (want_values) {
        ring_tmp_t T;
        mpz_t qinv, beta, E1, E0, F1, F0, scale, m2, mb, one, zero;
        mpz_inits(T.a, T.d, T.e, T.h, qinv, beta, E1, E0, F1, F0, scale, m2, mb, NULL);
        mpz_init_set_ui(one, 1);
        mpz_init_set_ui(zero, 0);
        mpz_neg(qinv, cinv);
        mpz_mod(qinv, qinv, n);                /* 1/Q */
        mpz_mul(beta, b, qinv);
        mpz_mod(beta, beta, n);                /* b/Q;  z = beta x - 1,  1/z = -beta x + (P + 1) */
        /* E = V_{k+1} - (1/z) V_k = (beta V_k) x + (V_{k+1} - (P+1) V_k) */
        mpz_mul(E1, beta, Vk);
        mpz_mod(E1, E1, n);
        mpz_add_ui(E0, P, 1);
        mpz_mul(E0, E0, Vk);
        mpz_sub(E0, Vk1, E0);
        mpz_mod(E0, E0, n);
        /* z^k = E / (z - 1/z),  1/(z - 1/z) = (Q / (b (b^2+4c))) (2x - b) */
        mpz_set_ui(m2, 2);
        mpz_sub(mb, n, b);
        ring_mul(F1, F0, E1, E0, m2, mb, n, b, c, &T);
        mpz_mul(scale, b, b);
        mpz_addmul_ui(scale, c, 4);
        mpz_mul(scale, scale, b);
        mpz_mod(scale, scale, n);
        if (!mpz_invert(scale, scale, n)) { fprintf(stderr, "qft_fast: b(b^2+4c) is not a unit\n"); exit(2); }
        mpz_mul(scale, scale, Q);
        mpz_mul(scale, scale, g);              /* times Q^k */
        mpz_mod(scale, scale, n);
        mpz_mul(F1, F1, scale);
        mpz_mod(F1, F1, n);
        mpz_mul(F0, F0, scale);
        mpz_mod(F0, F0, n);                    /* F = Q^k z^k = x^(2k) */
        if (class3) { mpz_set(res->w1, F1); mpz_set(res->w0, F0); }
        else ring_mul(res->w1, res->w0, F1, F0, one, zero, n, b, c, &T);   /* times x */
        ring_mul(res->y1, res->y0, res->w1, res->w0, res->w1, res->w0, n, b, c, &T);
        res->have_values = 1;
        mpz_clears(T.a, T.d, T.e, T.h, qinv, beta, E1, E0, F1, F0, scale, m2, mb, one, zero, NULL);
    }

    if (class3) {
        /* S3: x^((n+1)/2) = Q^k z^k lies in Z/n  <=>  2 V_{k+1} = P V_k */
        mpz_mul_2exp(a1, Vk1, 1);
        mpz_mod(a1, a1, n);
        mpz_mul(a2, P, Vk);
        mpz_mod(a2, a2, n);
        if (mpz_cmp(a1, a2) != 0) { res->verdict = V_COMPOSITE; res->stage = ST_STEP3; goto done; }
        /* w = Q^k V_k / 2 */
        mpz_mul(w, g, Vk);
        mpz_mod(w, w, n);
        if (mpz_odd_p(w)) mpz_add(w, w, n);
        mpz_fdiv_q_2exp(w, w, 1);
        /* S4: w^2 = Q */
        mpz_mul(a1, w, w);
        mpz_mod(a1, a1, n);
        if (mpz_cmp(a1, Q) != 0) { res->verdict = V_COMPOSITE; res->stage = ST_STEP4; goto done; }
        /* S5: x^s = +-1  <=>  x z^t = +-w  <=>  V_{t+1} = V_t and V_t Q = +- w b;
               x^(2^(i+1) s) = -1  <=>  z^(2^i s') = -1, i = 0..r'-2 (checkpoints of the chain) */
        from_reduced_form(Vt, Xt, &M);
        from_reduced_form(Vt1, Yt, &M);
        if (mpz_cmp(Vt, Vt1) == 0) {
            mpz_mul(a1, Vt, Q);
            mpz_mod(a1, a1, n);
            mpz_mul(wb, w, b);
            mpz_mod(wb, wb, n);
            if (mpz_cmp(a1, wb) == 0) { res->verdict = V_PROBABLE_PRIME; res->stage = ST_PASS; res->j = -1; goto done; }
            mpz_sub(wb, n, wb);
            if (mpz_cmp(a1, wb) == 0) { res->verdict = V_PROBABLE_PRIME; res->stage = ST_PASS; res->j = 0; goto done; }
        }
        if (cp.minus_at >= 0) { res->verdict = V_PROBABLE_PRIME; res->stage = ST_PASS; res->j = cp.minus_at + 1; goto done; }
        res->verdict = V_COMPOSITE;
        res->stage = ST_STEP5;
    } else {
        /* S3: x^((n+1)/2) = Q^k x z^k lies in Z/n  <=>  V_{k+1} = V_k */
        if (mpz_cmp(Vk, Vk1) != 0) { res->verdict = V_COMPOSITE; res->stage = ST_STEP3; goto done; }
        /* then w b = Q^k V_k Q */
        mpz_mul(wb, g, Vk);
        mpz_mod(wb, wb, n);
        mpz_mul(wb, wb, Q);
        mpz_mod(wb, wb, n);
        /* S4: w^2 = Q  <=>  (w b)^2 = Q b^2 */
        mpz_mul(a1, wb, wb);
        mpz_mod(a1, a1, n);
        mpz_mul(a2, b, b);
        mpz_mod(a2, a2, n);
        mpz_mul(a2, a2, Q);
        mpz_mod(a2, a2, n);
        if (mpz_cmp(a1, a2) != 0) { res->verdict = V_COMPOSITE; res->stage = ST_STEP4; goto done; }
        /* S5: x^s = w^s' = w Q^t = +-1  <=>  (w b) Q^t = +-b;
               x^(2^(i+1) s) = Q^(2^i s') = -1 for some i = 0..r'-2 */
        mpz_mul(a1, wb, e1);
        mpz_mod(a1, a1, n);
        if (mpz_cmp(a1, b) == 0) { res->verdict = V_PROBABLE_PRIME; res->stage = ST_PASS; res->j = -1; goto done; }
        mpz_sub(a2, n, b);
        if (mpz_cmp(a1, a2) == 0) { res->verdict = V_PROBABLE_PRIME; res->stage = ST_PASS; res->j = 0; goto done; }
        if (minus_at >= 0) { res->verdict = V_PROBABLE_PRIME; res->stage = ST_PASS; res->j = minus_at + 1; goto done; }
        res->verdict = V_COMPOSITE;
        res->stage = ST_STEP5;
    }
done:
    free(buf);
    mctx_clear(&M);
    mpz_clears(Q, cinv, P, k, t, e1, g, Vk, Vk1, Vt, Vt1, w, wb, a1, a2, two, NULL);
}

/* ------------------------------------------------------------------------------------------------ */
/* One pair of the RQFT in the order of the spec: S1, S2, P2, P3, S3, S4, S5.                          */

enum { EVAL_FAST = 0, EVAL_LITERAL = 1, EVAL_CHECK = 2 };

static void results_must_agree(const result_t *a, const result_t *b, mpz_srcptr n, mpz_srcptr bb, mpz_srcptr c) {
    int bad = a->verdict != b->verdict || a->stage != b->stage || (a->stage == ST_PASS && a->j != b->j);
    if (!bad && a->have_values && b->have_values)
        bad = mpz_cmp(a->w1, b->w1) || mpz_cmp(a->w0, b->w0) || mpz_cmp(a->y1, b->y1) || mpz_cmp(a->y0, b->y0);
    if (bad) {
        gmp_fprintf(stderr, "MISMATCH fast/literal: n=%Zd b=%Zd c=%Zd fast=%s/%s/%ld literal=%s/%s/%ld\n", n, bb, c,
                    verdict_name[a->verdict], stage_name[a->stage], a->j, verdict_name[b->verdict],
                    stage_name[b->stage], b->j);
        exit(3);
    }
}

static void ring_steps(mpz_srcptr n, mpz_srcptr b, mpz_srcptr c, result_t *res, int eval, int want_values) {
    if (eval == EVAL_LITERAL) {
        qft_literal(n, b, c, res);
    } else if (eval == EVAL_FAST) {
        qft_fast(n, b, c, res, want_values);
    } else {
        result_t lit;
        result_init(&lit);
        qft_literal(n, b, c, &lit);
        qft_fast(n, b, c, res, want_values);
        results_must_agree(res, &lit, n, b, c);
        result_clear(&lit);
    }
}

static void rqft_pair(mpz_srcptr n, mpz_srcptr b, mpz_srcptr c, result_t *res, int prescreen, int eval, int want_values) {
    mpz_t t1, t2;
    res->have_values = 0;
    res->j = 0;
    if (prescreen) {
        int st = prescreen_stage(n);
        if (st != ST_NONE) { res->verdict = V_COMPOSITE; res->stage = st; return; }
    }
    mpz_inits(t1, t2, NULL);
    int st = pair_stage(n, b, c, t1, t2);
    mpz_clears(t1, t2, NULL);
    if (st == ST_GCD) { res->verdict = V_COMPOSITE; res->stage = ST_GCD; return; }
    if (st == ST_SYMBOLS) { res->verdict = V_SKIP; res->stage = ST_SYMBOLS; return; }
    ring_steps(n, b, c, res, eval, want_values);
}

static void print_result(const result_t *r) {
    printf("%s %s ", verdict_name[r->verdict], stage_name[r->stage]);
    if (r->stage == ST_PASS) printf("%ld", r->j); else printf("-");
    if (r->have_values) gmp_printf(" %Zd %Zd %Zd %Zd\n", r->w1, r->w0, r->y1, r->y0);
    else printf(" - - - -\n");
}

static int has_flag(int argc, char **argv, const char *flag) {
    for (int i = 2; i < argc; i++) if (!strcmp(argv[i], flag)) return 1;
    return 0;
}

static void check_input(mpz_srcptr n, mpz_srcptr b, mpz_srcptr c) {
    if (mpz_cmp_ui(n, 3) < 0 || mpz_even_p(n) || mpz_sgn(b) <= 0 || mpz_sgn(c) <= 0 || mpz_cmp(b, n) >= 0 || mpz_cmp(c, n) >= 0) {
        gmp_fprintf(stderr, "bad input: need odd n >= 3 and 1 <= b, c < n (n=%Zd b=%Zd c=%Zd)\n", n, b, c);
        exit(2);
    }
}

static int mode_pair(int argc, char **argv) {
    int prescreen = !has_flag(argc, argv, "--core");
    int eval = has_flag(argc, argv, "--literal") ? EVAL_LITERAL : has_flag(argc, argv, "--check") ? EVAL_CHECK : EVAL_FAST;
    int want_values = !has_flag(argc, argv, "--novalues");
    mpz_t n, b, c;
    mpz_inits(n, b, c, NULL);
    result_t res;
    result_init(&res);
    while (mpz_inp_str(n, stdin, 10) && mpz_inp_str(b, stdin, 10) && mpz_inp_str(c, stdin, 10)) {
        check_input(n, b, c);
        rqft_pair(n, b, c, &res, prescreen, eval, want_values);
        print_result(&res);
    }
    result_clear(&res);
    mpz_clears(n, b, c, NULL);
    return 0;
}

/* Random pairs for one n.  Output: n trials gcd skip qualified step3 step4 step5 pass */
static int mode_mc(int argc, char **argv) {
    int prescreen = !has_flag(argc, argv, "--core");
    int eval = has_flag(argc, argv, "--check") ? EVAL_CHECK : EVAL_FAST;
    mpz_t n, b, c, trials, seed, nm1;
    mpz_inits(n, b, c, trials, seed, nm1, NULL);
    result_t res;
    result_init(&res);
    gmp_randstate_t rs;
    gmp_randinit_mt(rs);
    while (mpz_inp_str(n, stdin, 10) && mpz_inp_str(trials, stdin, 10) && mpz_inp_str(seed, stdin, 10)) {
        if (prescreen) {
            int st = prescreen_stage(n);
            if (st != ST_NONE) { gmp_printf("%Zd prescreen %s\n", n, stage_name[st]); continue; }
        }
        gmp_randseed(rs, seed);
        mpz_sub_ui(nm1, n, 1);
        unsigned long count[ST_PASS + 1] = {0}, total = mpz_get_ui(trials), qualified = 0;
        for (unsigned long i = 0; i < total; i++) {
            mpz_urandomm(b, rs, nm1);
            mpz_add_ui(b, b, 1);
            mpz_urandomm(c, rs, nm1);
            mpz_add_ui(c, c, 1);
            rqft_pair(n, b, c, &res, 0, eval, 0);
            count[res.stage]++;
            if (res.stage >= ST_STEP3) qualified++;
            if (res.stage == ST_PASS) gmp_fprintf(stderr, "ACCEPT n=%Zd b=%Zd c=%Zd j=%ld\n", n, b, c, res.j);
        }
        gmp_printf("%Zd %lu %lu %lu %lu %lu %lu %lu %lu\n", n, total, count[ST_GCD], count[ST_SYMBOLS], qualified,
                   count[ST_STEP3], count[ST_STEP4], count[ST_STEP5], count[ST_PASS]);
        fflush(stdout);
    }
    result_clear(&res);
    mpz_clears(n, b, c, trials, seed, nm1, NULL);
    return 0;
}

/* Every pair for every odd n in [LO, HI], steps S1 and S2 omitted.
 * default      : pairs 1 <= b, c < n, through P2/P3 (the algorithm's own sample space);
 *                output: n gcd skip step3 step4 step5 pass
 * --allpairs   : pairs 0 <= b, c < n with symbols (-1, +1), no gcd exit (the counting of the source's
 *                theorem); pairs with gcd(b, n) > 1 are evaluated literally;
 *                output: n good step3 step4 step5 pass
 * --list       : also print every passing pair as "L n b c j". */
static int mode_exhaust(int argc, char **argv) {
    if (argc < 4) return 1;
    unsigned long lo = strtoul(argv[2], 0, 10), hi = strtoul(argv[3], 0, 10);
    int list = has_flag(argc, argv, "--list"), check = has_flag(argc, argv, "--check");
    int allpairs = has_flag(argc, argv, "--allpairs");
    mpz_t n, b, c, t1, t2;
    mpz_inits(n, b, c, t1, t2, NULL);
    result_t res;
    result_init(&res);
    for (unsigned long nn = lo | 1; nn <= hi; nn += 2) {
        if (nn < 3) continue;
        mpz_set_ui(n, nn);
        unsigned long count[ST_PASS + 1] = {0}, good = 0;
        for (unsigned long bb = allpairs ? 0 : 1; bb < nn; bb++) {
            mpz_set_ui(b, bb);
            for (unsigned long cc = allpairs ? 0 : 1; cc < nn; cc++) {
                mpz_set_ui(c, cc);
                if (allpairs) {
                    mpz_mul(t1, b, b);
                    mpz_addmul_ui(t1, c, 4);
                    if (qsymbol(t1, n) != -1) continue;
                    mpz_neg(t2, c);
                    mpz_mod(t2, t2, n);
                    if (qsymbol(t2, n) != 1) continue;
                    good++;
                    mpz_gcd(t1, b, n);
                    if (mpz_cmp_ui(t1, 1) != 0) qft_literal(n, b, c, &res);
                    else ring_steps(n, b, c, &res, check ? EVAL_CHECK : EVAL_FAST, check);
                } else {
                    rqft_pair(n, b, c, &res, 0, check ? EVAL_CHECK : EVAL_FAST, check);
                }
                count[res.stage]++;
                if (list && res.stage == ST_PASS) printf("L %lu %lu %lu %ld\n", nn, bb, cc, res.j);
            }
        }
        if (allpairs)
            printf("%lu %lu %lu %lu %lu %lu\n", nn, good, count[ST_STEP3], count[ST_STEP4], count[ST_STEP5], count[ST_PASS]);
        else
            printf("%lu %lu %lu %lu %lu %lu %lu\n", nn, count[ST_GCD], count[ST_SYMBOLS], count[ST_STEP3],
                   count[ST_STEP4], count[ST_STEP5], count[ST_PASS]);
        fflush(stdout);
    }
    result_clear(&res);
    mpz_clears(n, b, c, t1, t2, NULL);
    return 0;
}

static void random_prime(mpz_t p, gmp_randstate_t rs, long bits, int class4) {
    for (;;) {
        mpz_urandomb(p, rs, bits);
        mpz_setbit(p, bits - 1);
        mpz_nextprime(p, p);
        if ((long)mpz_sizeinbase(p, 2) != bits) continue;
        if (class4 == 0 || (int)mpz_fdiv_ui(p, 4) == class4) return;
    }
}

static int mode_genprimes(int argc, char **argv) {
    if (argc < 6) return 1;
    long count = atol(argv[2]), minbits = atol(argv[3]), maxbits = atol(argv[4]);
    gmp_randstate_t rs;
    gmp_randinit_mt(rs);
    gmp_randseed_ui(rs, strtoul(argv[5], 0, 10));
    mpz_t p;
    mpz_init(p);
    for (long i = 0; i < count; i++) {
        long bits = minbits + (long)gmp_urandomm_ui(rs, (unsigned long)(maxbits - minbits + 1));
        random_prime(p, rs, bits, 0);
        if (mpz_probab_prime_p(p, 40) == 0) { fprintf(stderr, "internal: nextprime returned a composite\n"); exit(2); }
        gmp_printf("%Zd\n", p);
    }
    mpz_clear(p);
    return 0;
}

/* For timing only: the doubling and the chain addition with (b, 1, c) of the source's triples
 * (spec 4.3), on residues in reduced form.  The alternating sign of the doubling is ignored; the cost
 * is the same. */
static inline void addmod(mp_limb_t *r, const mp_limb_t *a, mctx_t *M) {
    if (mpn_add_n(r, r, a, M->nl) || mpn_cmp(r, M->np, M->nl) >= 0) mpn_sub_n(r, r, M->np, M->nl);
}

static inline void halvemod(mp_limb_t *r, mctx_t *M) {
    mp_limb_t cy = 0;
    if (r[0] & 1) cy = mpn_add_n(r, r, M->np, M->nl);
    mpn_rshift(r, r, M->nl, 1);
    r[M->nl - 1] |= cy << 63;
}

static void triple_doublings(mctx_t *M, mp_limb_t *A, mp_limb_t *Bv, mp_limb_t *C, long count) {
    mp_size_t nl = M->nl;
    mp_limb_t *tp = M->tp;
    for (long i = 0; i < count; i++) {
        mpn_mul_n(tp, A, Bv, nl);            /* B_2j = A_j B_j */
        reduce(Bv, tp, M);
        mpn_sqr(tp, A, nl);                  /* A_2j = A_j^2 -+ 2 C_j */
        reduce(A, tp, M);
        submod(A, C, M);
        submod(A, C, M);
        mpn_sqr(tp, C, nl);                  /* C_2j = C_j^2 */
        reduce(C, tp, M);
    }
}

static void triple_add_one(mctx_t *M, mp_limb_t *A, mp_limb_t *Bv, mp_limb_t *C, const mp_limb_t *bR,
                           const mp_limb_t *DR, const mp_limb_t *cR, mp_limb_t *T1, mp_limb_t *T2) {
    mp_size_t nl = M->nl;
    mp_limb_t *tp = M->tp;
    mpn_mul_n(tp, A, bR, nl);                /* A_{j+1} = (b A_j + D B_j)/2 */
    reduce(T1, tp, M);
    mpn_mul_n(tp, Bv, DR, nl);
    reduce(T2, tp, M);
    addmod(T1, T2, M);
    halvemod(T1, M);
    mpn_mul_n(tp, Bv, bR, nl);               /* B_{j+1} = (A_j + b B_j)/2 */
    reduce(T2, tp, M);
    addmod(T2, A, M);
    halvemod(T2, M);
    mpn_mul_n(tp, C, cR, nl);                /* C_{j+1} = c C_j */
    reduce(C, tp, M);
    mpn_copyi(A, T1, nl);
    mpn_copyi(Bv, T2, nl);
}

/* Timing.  One "full" RQFT = S1 + S2 + four drawn pairs (three that do not qualify, then one that does)
 * + steps S3..S5 for the qualifying pair; four is the expected number of draws for a prime n. */
static int mode_bench(int argc, char **argv) {
    if (argc < 6) return 1;
    long bits = atol(argv[2]);
    int class4 = atoi(argv[3]);
    int reps = atoi(argv[4]);
    gmp_randstate_t rs;
    gmp_randinit_mt(rs);
    gmp_randseed_ui(rs, strtoul(argv[5], 0, 10));
    mpz_t n, e, a, r, nm1, t1, t2, pb[4], pc[4];
    mpz_inits(n, e, a, r, nm1, t1, t2, NULL);
    for (int i = 0; i < 4; i++) mpz_inits(pb[i], pc[i], NULL);
    random_prime(n, rs, bits, class4);
    mpz_sub_ui(nm1, n, 1);
    mpz_fdiv_q_2exp(e, nm1, 1);
    mpz_urandomm(a, rs, n);
    int nskip = 0, nqual = 0;
    while (nskip < 3 || nqual < 1) {
        mpz_urandomm(t1, rs, nm1);
        mpz_add_ui(t1, t1, 1);
        mpz_urandomm(t2, rs, nm1);
        mpz_add_ui(t2, t2, 1);
        mpz_t u1, u2;
        mpz_inits(u1, u2, NULL);
        int st = pair_stage(n, t1, t2, u1, u2);
        mpz_clears(u1, u2, NULL);
        if (st == ST_SYMBOLS && nskip < 3) { mpz_set(pb[nskip], t1); mpz_set(pc[nskip], t2); nskip++; }
        if (st == ST_NONE && nqual < 1) { mpz_set(pb[3], t1); mpz_set(pc[3], t2); nqual++; }
    }
    result_t res;
    result_init(&res);
    double best_pow = 1e9, best_full = 1e9, best_core = 1e9, best_chain = 1e9, best_qpow = 1e9, best_pre = 1e9;
    double best_pairs = 1e9, best_inv = 1e9, best_sqr = 1e9, best_mul = 1e9, best_red = 1e9, best_lit = 1e9;
    mctx_t M;
    mctx_init(&M, n);
    mp_size_t nl = M.nl;
    mp_limb_t *xa = malloc(sizeof(mp_limb_t) * nl * 3), *xb = xa + nl, *xr = xa + 2 * nl;
    to_reduced_form(xa, a, &M);
    mpz_urandomm(t1, rs, n);
    to_reduced_form(xb, t1, &M);
    mp_limb_t *tr = malloc(sizeof(mp_limb_t) * nl * 8);       /* triple A, B, C; constants b, D, c; two temporaries */
    double best_tdbl = 1e9, best_tadd = 1e9;
    for (int i = 0; i < 6; i++) {
        mpz_urandomm(t1, rs, n);
        to_reduced_form(tr + i * nl, t1, &M);
    }
    int inner = bits <= 1024 ? 2000 : bits <= 2048 ? 600 : 200;
    int ok = 1;
    for (int rep = 0; rep < reps; rep++) {
        double t0 = now();
        mpz_powm(r, a, e, n);
        double t3 = now();
        /* full RQFT */
        int st = prescreen_stage(n);
        int verdict = -1;
        if (st == ST_NONE) {
            for (int i = 0; i < 4; i++) {
                rqft_pair(n, pb[i], pc[i], &res, 0, EVAL_FAST, 0);
                if (res.verdict != V_SKIP) { verdict = res.verdict; break; }
            }
        }
        double t4 = now();
        if (verdict != V_PROBABLE_PRIME) ok = 0;
        /* core only */
        qft_fast(n, pb[3], pc[3], &res, 0);
        double t5 = now();
        if (res.verdict != V_PROBABLE_PRIME) ok = 0;
        if (t_chain_last < best_chain) best_chain = t_chain_last;
        if (t_power_last < best_qpow) best_qpow = t_power_last;
        /* prescreen only, pairs only */
        double t6 = now();
        st = prescreen_stage(n);
        double t7 = now();
        for (int i = 0; i < 4; i++) (void)pair_stage(n, pb[i], pc[i], t1, t2);
        double t8 = now();
        mpz_invert(t1, pc[3], n);
        double t9 = now();
        for (int i = 0; i < inner; i++) mpn_sqr(M.tp, xa, nl);
        double t10 = now();
        for (int i = 0; i < inner; i++) mpn_mul_n(M.tp, xa, xb, nl);
        double t11 = now();
        for (int i = 0; i < inner; i++) { mpn_mul_n(M.tp, xa, xb, nl); reduce(xr, M.tp, &M); }
        double t12 = now();
        triple_doublings(&M, tr, tr + nl, tr + 2 * nl, bits - 1);
        double t13 = now();
        for (int i = 0; i < inner / 4; i++)
            triple_add_one(&M, tr, tr + nl, tr + 2 * nl, tr + 3 * nl, tr + 4 * nl, tr + 5 * nl, tr + 6 * nl, tr + 7 * nl);
        double t14 = now();
        if (t13 - t12 < best_tdbl) best_tdbl = t13 - t12;
        if ((t14 - t13) / (inner / 4) < best_tadd) best_tadd = (t14 - t13) / (inner / 4);
        if (t3 - t0 < best_pow) best_pow = t3 - t0;
        if (t4 - t3 < best_full) best_full = t4 - t3;
        if (t5 - t4 < best_core) best_core = t5 - t4;
        if (t7 - t6 < best_pre) best_pre = t7 - t6;
        if (t8 - t7 < best_pairs) best_pairs = t8 - t7;
        if (t9 - t8 < best_inv) best_inv = t9 - t8;
        if ((t10 - t9) / inner < best_sqr) best_sqr = (t10 - t9) / inner;
        if ((t11 - t10) / inner < best_mul) best_mul = (t11 - t10) / inner;
        if ((t12 - t11) / inner < best_red) best_red = (t12 - t11) / inner;
        if (rep < 3 && bits <= 2048) {       /* literal evaluation, for scale only */
            double l0 = now();
            qft_literal(n, pb[3], pc[3], &res);
            double l1 = now();
            if (l1 - l0 < best_lit) best_lit = l1 - l0;
            if (res.verdict != V_PROBABLE_PRIME) ok = 0;
        }
    }
    best_red -= best_mul;
    gmp_printf("n = %Zd\n", n);
    printf("bits %ld class %d limbs %ld reps %d ok %d\n", bits, class4, (long)nl, reps, ok);
    printf("powm_ms %.4f\nrqft_full_ms %.4f\nrqft_core_ms %.4f\nchain_ms %.4f\nqpower_ms %.4f\n", best_pow * 1e3,
           best_full * 1e3, best_core * 1e3, best_chain * 1e3, best_qpow * 1e3);
    printf("prescreen_ms %.4f\nfour_pairs_ms %.4f\ninverse_ms %.4f\n", best_pre * 1e3, best_pairs * 1e3, best_inv * 1e3);
    printf("sqr_us %.4f\nmul_us %.4f\nreduce_us %.4f\n", best_sqr * 1e6, best_mul * 1e6, best_red * 1e6);
    printf("triple_doublings_ms %.4f\ntriple_add_one_us %.4f\n", best_tdbl * 1e3, best_tadd * 1e6);
    if (best_lit < 1e8) printf("literal_core_ms %.4f\n", best_lit * 1e3);
    printf("ratio_full %.3f\nratio_core %.3f\nratio_chain %.3f\nratio_qpower %.3f\nratio_triple_doublings %.3f\n",
           best_full / best_pow, best_core / best_pow, best_chain / best_pow, best_qpow / best_pow, best_tdbl / best_pow);
    return 0;
}

int main(int argc, char **argv) {
    if (argc < 2) {
        fprintf(stderr, "usage: rqft_fast pair|mc|exhaust|genprimes|bench ...  (see the header of rqft_fast.c)\n");
        return 1;
    }
    init_tables();
    if (!strcmp(argv[1], "pair")) return mode_pair(argc, argv);
    if (!strcmp(argv[1], "mc")) return mode_mc(argc, argv);
    if (!strcmp(argv[1], "exhaust")) return mode_exhaust(argc, argv);
    if (!strcmp(argv[1], "genprimes")) return mode_genprimes(argc, argv);
    if (!strcmp(argv[1], "bench")) return mode_bench(argc, argv);
    fprintf(stderr, "unknown mode %s\n", argv[1]);
    return 1;
}
