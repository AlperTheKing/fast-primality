/*
 * sqft3_fast.c -- SQFT and SQFT3 of IACR ePrint 2005/462, optimized evaluation with GMP.
 *
 * Specification: sqft3_spec.md (same folder); section numbers below refer to it.
 * Reference implementation with the same decisions: sqft3_ref.py.
 *
 * Build:   cc -O2 -o sqft3_fast sqft3_fast.c $(pkg-config --cflags --libs gmp)
 *
 * Arithmetic (spec 7):
 *   - residues mod n are kept in "R-form" x*R mod n, R = 2^(64k), k = limbs of n, and
 *     reduced by word-by-word REDC (one k x k product's worth of work per reduction);
 *   - an element of R(n,c) = (Z/n)[x]/(x^2 - c) is a pair (e0, e1) = e0 + e1 x;
 *   - ring square: 2 products + 2 reductions (paper, Lemma 14):
 *       P = e0 e1, Q = (e0 + e1)(e0 + c e1);  x-part 2P, constant part Q - (c+1) P;
 *   - ring product: 3 products + 3 reductions (3-product formula of Lemma 14);
 *   - the long power z^floor(s/8) uses a sliding window of odd powers of z.
 *
 * Modes (each prints a final line "RESULT <mode>: ..."):
 *   selftest
 *   decide            stdin lines "n_hex seed t test c_rule"  (test sqft|sqft3, rule least|random)
 *   rounds            stdin lines "n c eps0 eps1 e30 e31 z0 z1" (hex; c decimal)
 *   startup           stdin lines "n_hex": start-up values with the rule 'least' for c
 *   genprimes SEED PER_CELL MINBITS MAXBITS NSTRESS   -> decide-input lines for primes
 *   mc N_HEX C TRIALS SEED                 Monte Carlo of one round, all anchor classes
 *   mcfull N_HEX TRIALS SEED               complete SQFT3 and SQFT decisions, t = 1
 *   exhaust N C                            every z of R(n,c), small n
 *   bench BITS REPS SEED                   timing against one full-width mpz_powm
 *   micro BITS ITERS                       time per call of the basic operations
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <gmp.h>

typedef mp_limb_t limb;

#ifdef GMP_INTERNAL_REDC
/* Optional (-DGMP_INTERNAL_REDC): GMP's own reductions, exported by libgmp 6.3.0 but not
   part of its documented interface.  Same results as the default loop (checked by the
   self test); used only to compare timings with mpz_powm on equal terms. */
mp_limb_t __gmpn_redc_1(mp_ptr, mp_ptr, mp_srcptr, mp_size_t, mp_limb_t);
mp_limb_t __gmpn_redc_2(mp_ptr, mp_ptr, mp_srcptr, mp_size_t, mp_srcptr);
void __gmpn_redc_n(mp_ptr, mp_ptr, mp_srcptr, mp_size_t, mp_srcptr);
void __gmpn_binvert(mp_ptr, mp_srcptr, mp_size_t, mp_ptr);
mp_size_t __gmpn_binvert_itch(mp_size_t);
#ifndef REDC_2_FROM
#define REDC_2_FROM 12   /* limbs; below: redc_1 */
#endif
#ifndef REDC_N_FROM
#define REDC_N_FROM 40   /* limbs; from here: redc_n */
#endif
#endif

static void die(const char *msg)
{
    fprintf(stderr, "fatal: %s\n", msg);
    exit(2);
}

static void *xmalloc(size_t sz)
{
    void *p = malloc(sz ? sz : 1);
    if (!p)
        die("out of memory");
    return p;
}

/* ------------------------------------------------------------------------------------
 * 1. deterministic generator, identical to SplitMix64 in sqft3_ref.py
 * ---------------------------------------------------------------------------------- */
typedef struct {
    uint64_t s;
} rng_t;

static uint64_t rng_next(rng_t *r)
{
    uint64_t z = (r->s += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

/* uniform x in [0, m), m >= 1: rejection on strings of bitlen(m) bits, low word first */
static void rng_below(rng_t *r, mpz_t x, const mpz_t m)
{
    size_t k = mpz_sizeinbase(m, 2);
    size_t words = (k + 63) / 64;
    uint64_t *buf = xmalloc(words * sizeof(uint64_t));
    for (;;) {
        for (size_t i = 0; i < words; i++)
            buf[i] = rng_next(r);
        mpz_import(x, words, -1, sizeof(uint64_t), 0, 0, buf);
        mpz_fdiv_r_2exp(x, x, k);
        if (mpz_cmp(x, m) < 0)
            break;
    }
    free(buf);
}

static uint64_t rng_below_u64(rng_t *r, uint64_t m)
{
    int k = 64 - __builtin_clzll(m);
    for (;;) {
        uint64_t x = rng_next(r);
        if (k < 64)
            x &= (((uint64_t)1) << k) - 1;
        if (x < m)
            return x;
    }
}

/* ------------------------------------------------------------------------------------
 * 2. the quadratic-residue symbol (a/n), n odd > 0
 * ---------------------------------------------------------------------------------- */
static int qr_u64(uint64_t a, uint64_t n)
{
    int t = 1;
    a %= n;
    while (a) {
        int z = __builtin_ctzll(a);
        a >>= z;
        if ((z & 1) && ((n & 7) == 3 || (n & 7) == 5))
            t = -t;
        if ((a & 3) == 3 && (n & 3) == 3)
            t = -t;
        uint64_t r = n % a;
        n = a;
        a = r;
    }
    return n == 1 ? t : 0;
}

static int qr_mpz(const mpz_t a0, const mpz_t n0)
{
    if (mpz_sizeinbase(n0, 2) <= 64) {
        uint64_t n = mpz_get_ui(n0);
        return qr_u64(mpz_fdiv_ui(a0, n), n);
    }
    mpz_t a, n;
    mpz_init(a);
    mpz_init_set(n, n0);
    mpz_mod(a, a0, n0);
    int t = 1;
    while (mpz_sgn(a)) {
        mp_bitcnt_t z = mpz_scan1(a, 0);
        mpz_tdiv_q_2exp(a, a, z);
        limb n8 = mpz_getlimbn(n, 0) & 7;
        if ((z & 1) && (n8 == 3 || n8 == 5))
            t = -t;
        if ((mpz_getlimbn(a, 0) & 3) == 3 && (n8 & 3) == 3)
            t = -t;
        mpz_mod(n, n, a);
        mpz_swap(a, n); /* a <- n mod a, n <- a */
        if (mpz_sizeinbase(n, 2) <= 64) {
            uint64_t nn = mpz_get_ui(n);
            t *= qr_u64(mpz_get_ui(a), nn);
            mpz_clear(a);
            mpz_clear(n);
            return t;
        }
    }
    int res = (mpz_cmp_ui(n, 1) == 0) ? t : 0;
    mpz_clear(a);
    mpz_clear(n);
    return res;
}

/* ------------------------------------------------------------------------------------
 * 3. residues mod n in R-form
 * ---------------------------------------------------------------------------------- */
typedef struct {
    mp_size_t k;
    limb *n, *one, *mone, *r2;
    limb ninv;     /* -1/n mod 2^64 */
    int nsh;       /* leading zero bits of the top limb of n */
    limb ntop;     /* top 64 bits of n << nsh */
    long c;        /* -1, or c >= 2 */
#ifdef GMP_INTERNAL_REDC
    int kind;      /* 1, 2 or 3 (= n) */
    limb inv2[2];  /* -1/n mod B^2 */
    limb *invn;    /* 1/n mod B^k */
#endif
    limb *T;       /* 2k product buffer */
    limb *sm;      /* k+1 buffer for small products */
    limb *s1, *s2, *p, *q, *x1, *x2, *x3; /* k-limb scratch */
    mpz_t nz;
    /* counters for the cost model */
    unsigned long cnt_mul, cnt_sqr, cnt_redc;
} ctx_t;

static void limbs_from_mpz(limb *r, mp_size_t k, const mpz_t a)
{
    mp_size_t s = mpz_size(a);
    if (s > k)
        die("limbs_from_mpz: too large");
    const limb *p = mpz_limbs_read(a);
    for (mp_size_t i = 0; i < s; i++)
        r[i] = p[i];
    for (mp_size_t i = s; i < k; i++)
        r[i] = 0;
}

static void mpz_from_limbs(mpz_t a, const limb *r, mp_size_t k)
{
    mp_size_t s = k;
    while (s > 0 && r[s - 1] == 0)
        s--;
    limb *p = mpz_limbs_write(a, s ? s : 1);
    for (mp_size_t i = 0; i < s; i++)
        p[i] = r[i];
    mpz_limbs_finish(a, s);
}

static void ctx_init(ctx_t *C, const mpz_t n, long c)
{
    mp_size_t k = mpz_size(n);
    C->k = k;
    C->c = c;
    mpz_init_set(C->nz, n);
    limb *buf = xmalloc(sizeof(limb) * (4 * k + 2 * k + 2 + (k + 1) + 7 * k));
    C->n = buf;
    C->one = buf + k;
    C->mone = buf + 2 * k;
    C->r2 = buf + 3 * k;
    C->T = buf + 4 * k;
    C->sm = buf + 6 * k + 2;
    C->s1 = C->sm + k + 1;
    C->s2 = C->s1 + k;
    C->p = C->s2 + k;
    C->q = C->p + k;
    C->x1 = C->q + k;
    C->x2 = C->x1 + k;
    C->x3 = C->x2 + k;
    limbs_from_mpz(C->n, k, n);
    limb n0 = C->n[0], inv = n0;
    for (int i = 0; i < 6; i++)
        inv *= 2 - n0 * inv;
    C->ninv = -inv;
    mpz_t t;
    mpz_init(t);
    mpz_set_ui(t, 0);
    mpz_setbit(t, 64 * k);
    mpz_mod(t, t, n);
    limbs_from_mpz(C->one, k, t);
    mpz_set_ui(t, 0);
    mpz_setbit(t, 128 * k);
    mpz_mod(t, t, n);
    limbs_from_mpz(C->r2, k, t);
    mpz_clear(t);
    mpn_sub_n(C->mone, C->n, C->one, k);
    limb top = C->n[k - 1];
    C->nsh = __builtin_clzll(top);
    C->ntop = top << C->nsh;
    if (C->nsh && k >= 2)
        C->ntop |= C->n[k - 2] >> (64 - C->nsh);
    C->cnt_mul = C->cnt_sqr = C->cnt_redc = 0;
#ifdef GMP_INTERNAL_REDC
    C->kind = k < REDC_2_FROM ? 1 : k < REDC_N_FROM ? 2 : 3;
    if (k < 2 && C->kind == 2)
        C->kind = 1;
    C->invn = xmalloc(sizeof(limb) * (k + 2));
    limb *scr = xmalloc(sizeof(limb) * (__gmpn_binvert_itch(k) + 2));
    __gmpn_binvert(C->invn, C->n, k, scr);
    if (k >= 2) {
        limb i2[2];
        __gmpn_binvert(i2, C->n, 2, scr);
        C->inv2[0] = -i2[0];
        C->inv2[1] = ~i2[1];
    }
    free(scr);
#endif
}

static void ctx_clear(ctx_t *C)
{
    free(C->n);
#ifdef GMP_INTERNAL_REDC
    free(C->invn);
#endif
    mpz_clear(C->nz);
}

static inline void mod_add(const ctx_t *C, limb *r, const limb *a, const limb *b)
{
    limb cy = mpn_add_n(r, a, b, C->k);
    if (cy || mpn_cmp(r, C->n, C->k) >= 0)
        mpn_sub_n(r, r, C->n, C->k);
}

static inline void mod_sub(const ctx_t *C, limb *r, const limb *a, const limb *b)
{
    if (mpn_sub_n(r, a, b, C->k))
        mpn_add_n(r, r, C->n, C->k);
}

static inline void mod_neg(const ctx_t *C, limb *r, const limb *a)
{
    if (mpn_zero_p(a, C->k))
        mpn_zero(r, C->k);
    else
        mpn_sub_n(r, C->n, a, C->k);
}

static inline void mod_dbl(const ctx_t *C, limb *r, const limb *a)
{
    mod_add(C, r, a, a);
}

static void mod_half(const ctx_t *C, limb *r, const limb *a)
{
    mp_size_t k = C->k;
    if ((a[0] & 1) == 0) {
        mpn_rshift(r, a, k, 1);
    } else {
        limb cy = mpn_add_n(r, a, C->n, k);
        mpn_rshift(r, r, k, 1);
        r[k - 1] |= cy << 63;
    }
}

/* r = a * c mod n for a < n and 1 <= c < 2^32: one product by a word, a quotient
   estimated in floating point from the top 128 bits (off by at most a few units), then
   corrected in either direction */
static void mod_mul_small(ctx_t *C, limb *r, const limb *a, limb c)
{
    mp_size_t k = C->k;
    limb *t = C->sm;
    t[k] = mpn_mul_1(t, a, k, c);
    limb hi = t[k], l1 = t[k - 1], l2 = (k >= 2) ? t[k - 2] : 0, v1, v0;
    int s = C->nsh;
    if (s) {
        v1 = (hi << s) | (l1 >> (64 - s));
        v0 = (l1 << s) | (l2 >> (64 - s));
    } else {
        v1 = hi;
        v0 = l1;
    }
    double q = (18446744073709551616.0 * (double)v1 + (double)v0) / (double)C->ntop;
    limb qh = (limb)q;
    limb top = t[k] - mpn_submul_1(t, C->n, k, qh);
    while ((int64_t)top < 0)
        top += mpn_add_n(t, t, C->n, k);
    while (top != 0 || mpn_cmp(t, C->n, k) >= 0)
        top -= mpn_sub_n(t, t, C->n, k);
    mpn_copyi(r, t, k);
}

/* r = t / R mod n for t < n R (2k limbs, destroyed) */
static void redc(ctx_t *C, limb *r, limb *t)
{
    mp_size_t k = C->k;
#ifdef GMP_INTERNAL_REDC
    limb cy0 = 0;
    if (C->kind == 1)
        cy0 = __gmpn_redc_1(r, t, C->n, k, C->ninv);
    else if (C->kind == 2)
        cy0 = __gmpn_redc_2(r, t, C->n, k, C->inv2);
    else
        __gmpn_redc_n(r, t, C->n, k, C->invn);
    if (cy0 || mpn_cmp(r, C->n, k) >= 0)
        mpn_sub_n(r, r, C->n, k);
    C->cnt_redc++;
    return;
#endif
    for (mp_size_t i = 0; i < k; i++) {
        limb q = t[i] * C->ninv;
        t[i] = mpn_addmul_1(t + i, C->n, k, q); /* t[i] is now 0: keep the carry there */
    }
    limb cy = mpn_add_n(r, t + k, t, k);
    if (cy || mpn_cmp(r, C->n, k) >= 0)
        mpn_sub_n(r, r, C->n, k);
    C->cnt_redc++;
}

static inline void mmul(ctx_t *C, limb *r, const limb *a, const limb *b)
{
    if (a == b) {
        mpn_sqr(C->T, a, C->k);
        C->cnt_sqr++;
    } else {
        mpn_mul_n(C->T, a, b, C->k);
        C->cnt_mul++;
    }
    redc(C, r, C->T);
}

static void to_form(ctx_t *C, limb *r, const limb *a)
{
    mmul(C, r, a, C->r2);
}

static void from_form(ctx_t *C, limb *r, const limb *a)
{
    mpn_copyi(C->T, a, C->k);
    mpn_zero(C->T + C->k, C->k);
    redc(C, r, C->T);
}

static inline int limbs_eq(const ctx_t *C, const limb *a, const limb *b)
{
    return mpn_cmp(a, b, C->k) == 0;
}

/* ------------------------------------------------------------------------------------
 * 4. the ring R(n,c); elements in R-form
 * ---------------------------------------------------------------------------------- */
typedef struct {
    limb *e0, *e1;
} elt;

static void elt_alloc(const ctx_t *C, elt *z)
{
    z->e0 = xmalloc(sizeof(limb) * 2 * C->k);
    z->e1 = z->e0 + C->k;
}

static void elt_free(elt *z)
{
    free(z->e0);
}

static inline void r_copy(const ctx_t *C, elt *r, const elt *a)
{
    if (r != a) {
        mpn_copyi(r->e0, a->e0, C->k);
        mpn_copyi(r->e1, a->e1, C->k);
    }
}

static inline void r_set_one(const ctx_t *C, elt *r)
{
    mpn_copyi(r->e0, C->one, C->k);
    mpn_zero(r->e1, C->k);
}

static inline int r_eq(const ctx_t *C, const elt *a, const elt *b)
{
    return limbs_eq(C, a->e0, b->e0) && limbs_eq(C, a->e1, b->e1);
}

static inline void r_conj(const ctx_t *C, elt *r, const elt *a)
{
    if (r != a)
        mpn_copyi(r->e0, a->e0, C->k);
    mod_neg(C, r->e1, a->e1);
}

static inline void r_neg(const ctx_t *C, elt *r, const elt *a)
{
    mod_neg(C, r->e0, a->e0);
    mod_neg(C, r->e1, a->e1);
}

/* r = a0 + c a1 */
static void add_c(ctx_t *C, limb *r, const limb *a0, const limb *a1)
{
    if (C->c == -1) {
        mod_sub(C, r, a0, a1);
    } else if (C->c == -3) {
        mod_mul_small(C, C->x3, a1, 3); mod_sub(C, r, a0, C->x3);
    } else if (C->c == 2) {
        mod_dbl(C, C->x3, a1);
        mod_add(C, r, a0, C->x3);
    } else {
        mod_mul_small(C, C->x3, a1, (limb)C->c);
        mod_add(C, r, a0, C->x3);
    }
}

/* r = a^2: P = a0 a1, Q = (a0 + a1)(a0 + c a1); r = (Q - (c+1) P) + 2P x */
static void r_sqr(ctx_t *C, elt *r, const elt *a)
{
    mp_size_t k = C->k;
    mod_add(C, C->s1, a->e0, a->e1);
    add_c(C, C->s2, a->e0, a->e1);
    mpn_mul_n(C->T, a->e0, a->e1, k);
    C->cnt_mul++;
    redc(C, C->p, C->T);
    mpn_mul_n(C->T, C->s1, C->s2, k);
    C->cnt_mul++;
    redc(C, C->q, C->T);
    if (C->c == -1) {
        mpn_copyi(r->e0, C->q, k);
    } else if (C->c == -3) {
        mod_dbl(C, C->x1, C->p); mod_add(C, r->e0, C->q, C->x1);
    } else if (C->c == 2) {
        mod_dbl(C, C->x1, C->p);
        mod_add(C, C->x1, C->x1, C->p);
        mod_sub(C, r->e0, C->q, C->x1);
    } else {
        mod_mul_small(C, C->x1, C->p, (limb)(C->c + 1));
        mod_sub(C, r->e0, C->q, C->x1);
    }
    mod_dbl(C, r->e1, C->p);
}

/* r = a b: M1 = a1 b0, M2 = a0 b1, M3 = (a0 + c a1)(b0 + b1);
   r = (M3 - c M1 - M2) + (M1 + M2) x */
static void r_mul(ctx_t *C, elt *r, const elt *a, const elt *b)
{
    mp_size_t k = C->k;
    mpn_mul_n(C->T, a->e1, b->e0, k);
    C->cnt_mul++;
    redc(C, C->p, C->T);
    mpn_mul_n(C->T, a->e0, b->e1, k);
    C->cnt_mul++;
    redc(C, C->q, C->T);
    add_c(C, C->s1, a->e0, a->e1);
    mod_add(C, C->s2, b->e0, b->e1);
    mpn_mul_n(C->T, C->s1, C->s2, k);
    C->cnt_mul++;
    redc(C, C->x2, C->T);
    if (C->c == -1) {
        mod_add(C, C->x1, C->x2, C->p);
    } else if (C->c == -3) {
        mod_mul_small(C, C->x1, C->p, 3); mod_add(C, C->x1, C->x2, C->x1);
    } else if (C->c == 2) {
        mod_dbl(C, C->x1, C->p);
        mod_sub(C, C->x1, C->x2, C->x1);
    } else {
        mod_mul_small(C, C->x1, C->p, (limb)C->c);
        mod_sub(C, C->x1, C->x2, C->x1);
    }
    mod_sub(C, r->e0, C->x1, C->q);
    mod_add(C, r->e1, C->p, C->q);
}

/* s = N(a) = a0^2 - c a1^2 (a residue in R-form) */
static void r_norm(ctx_t *C, limb *s, const elt *a)
{
    mmul(C, C->x1, a->e0, a->e0);
    mmul(C, C->x2, a->e1, a->e1);
    if (C->c == -1) {
        mod_add(C, s, C->x1, C->x2);
    } else if (C->c == -3) {
        mod_mul_small(C, C->x3, C->x2, 3); mod_add(C, s, C->x1, C->x3);
    } else if (C->c == 2) {
        mod_dbl(C, C->x2, C->x2);
        mod_sub(C, s, C->x1, C->x2);
    } else {
        mod_mul_small(C, C->x3, C->x2, (limb)C->c);
        mod_sub(C, s, C->x1, C->x3);
    }
}

/* r = s a for a residue s */
static void r_scal(ctx_t *C, elt *r, const limb *s, const elt *a)
{
    mmul(C, r->e0, s, a->e0);
    mmul(C, r->e1, s, a->e1);
}

static void elt_to_form(ctx_t *C, elt *r, const mpz_t e0, const mpz_t e1)
{
    limbs_from_mpz(C->x1, C->k, e0);
    to_form(C, r->e0, C->x1);
    limbs_from_mpz(C->x1, C->k, e1);
    to_form(C, r->e1, C->x1);
}

static void elt_to_mpz(ctx_t *C, mpz_t e0, mpz_t e1, const elt *a)
{
    from_form(C, C->x1, a->e0);
    mpz_from_limbs(e0, C->x1, C->k);
    from_form(C, C->x1, a->e1);
    mpz_from_limbs(e1, C->x1, C->k);
}

/* ------------------------------------------------------------------------------------
 * 5. the round with one long exponentiation (spec 4)
 * ---------------------------------------------------------------------------------- */
enum { C_PASS = 0, C_CONJ = 1, C_EIGHTH = 2, C_PHI3 = 3, C_EPS3 = 4,
       C_TRIAL = 5, C_SQUARE = 6, C_CGCD = 7, C_MR2 = 8, C_ZGCD = 9 };
static const char *reason_name[] = {"pass", "conj", "eighth", "phi3", "eps3",
                                    "trial", "square", "cgcd", "mr2", "zgcd"};

typedef struct {
    int sigma, u, delta, smod8, w, ntab, learn_eighth;
    mpz_t s, E;     /* m = n - sigma = 3^u s; E = floor(s/8) */
    int fifth_mode, fifth_rem, fifth_allocated; mpz_t fifth_E; elt fifth_point, fifth_roots[4];
    elt S[4];       /* eps, -eps, eps^3, -eps^3 */
    elt *tab;       /* z^(2j+1) */
    elt z2, z4, z6, T0, T, T2, T4, T8, X, Y, Wc, Pv, one;
    limb *sc1, *sc2;
} round_t;

static int window_width(size_t bits)
{
    if (bits <= 128)
        return 4;
    if (bits <= 400)
        return 5;
    if (bits <= 1200)
        return 6;
    if (bits <= 3500)
        return 7;
    return 8;
}

/* the anchor set eps, -eps, eps^3, -eps^3 */
static void set_anchor(ctx_t *C, round_t *P, const elt *eps)
{
    r_copy(C, &P->S[0], eps);
    r_neg(C, &P->S[1], eps);
    r_sqr(C, &P->S[2], eps);
    r_mul(C, &P->S[2], &P->S[2], eps);
    r_neg(C, &P->S[3], &P->S[2]);
}

static void fifth_begin(ctx_t *C, round_t *P)
{
    mpz_init(P->fifth_E);
    elt_alloc(C,&P->fifth_point);
    P->fifth_allocated=1;
}
static void fifth_release(round_t *P)
{
    if (!P->fifth_allocated) return;
    if (P->fifth_allocated==2)
        for (int j=0;j<4;++j) elt_free(&P->fifth_roots[j]);
    elt_free(&P->fifth_point);
    mpz_clear(P->fifth_E);
    P->fifth_allocated=0;
}

static void round_init(ctx_t *C, round_t *P, const elt *eps)
{
    mpz_t m;
    mpz_init(m);
    P->learn_eighth = 0; P->fifth_mode=0; P->fifth_allocated=0;
    mpz_init(P->s);
    mpz_init(P->E);
    P->sigma = (mpz_fdiv_ui(C->nz, 3) == 1) ? 1 : -1;
    if (P->sigma == 1)
        mpz_sub_ui(m, C->nz, 1);
    else
        mpz_add_ui(m, C->nz, 1);
    P->delta = (int)mpz_fdiv_ui(m, 8);
    P->u = 0;
    mpz_set(P->s, m);
    while (mpz_divisible_ui_p(P->s, 3)) {
        mpz_divexact_ui(P->s, P->s, 3);
        P->u++;
    }
    P->smod8 = (int)mpz_fdiv_ui(P->s, 8);
    mpz_fdiv_q_2exp(P->E, P->s, 3);
    P->w = window_width(mpz_sizeinbase(P->E, 2));
    P->ntab = 1 << (P->w - 1);
    P->tab = xmalloc(sizeof(elt) * P->ntab);
    for (int j = 0; j < P->ntab; j++)
        elt_alloc(C, &P->tab[j]);
    elt *list[] = {&P->z2, &P->z4, &P->z6, &P->T0, &P->T, &P->T2, &P->T4, &P->T8,
                   &P->X, &P->Y, &P->Wc, &P->Pv, &P->one};
    for (unsigned j = 0; j < sizeof(list) / sizeof(list[0]); j++)
        elt_alloc(C, list[j]);
    for (int j = 0; j < 4; j++)
        elt_alloc(C, &P->S[j]);
    P->sc1 = xmalloc(sizeof(limb) * 2 * C->k);
    P->sc2 = P->sc1 + C->k;
    r_set_one(C, &P->one);
    set_anchor(C, P, eps);
    mpz_clear(m);
}

static void round_clear(round_t *P)
{
    for (int j = 0; j < P->ntab; j++)
        elt_free(&P->tab[j]);
    free(P->tab);
    elt *list[] = {&P->z2, &P->z4, &P->z6, &P->T0, &P->T, &P->T2, &P->T4, &P->T8,
                   &P->X, &P->Y, &P->Wc, &P->Pv, &P->one};
    for (unsigned j = 0; j < sizeof(list) / sizeof(list[0]); j++)
        elt_free(list[j]);
    for (int j = 0; j < 4; j++)
        elt_free(&P->S[j]);
    free(P->sc1);
    fifth_release(P);
    mpz_clear(P->s);
    mpz_clear(P->E);
}

/* res = z^E from the table of odd powers, left-to-right sliding window */
static void r_pow_window(ctx_t *C, round_t *P, elt *res, const mpz_t E)
{
    if (mpz_sgn(E) == 0) {
        r_set_one(C, res);
        return;
    }
    long i = (long)mpz_sizeinbase(E, 2) - 1;
    int started = 0;
    while (i >= 0) {
        if (!mpz_tstbit(E, i)) {
            if (started)
                r_sqr(C, res, res);
            i--;
            continue;
        }
        long l = i - P->w + 1;
        if (l < 0)
            l = 0;
        while (!mpz_tstbit(E, l))
            l++;
        unsigned long val = 0;
        for (long j = i; j >= l; j--)
            val = (val << 1) | (unsigned long)mpz_tstbit(E, j);
        if (started) {
            for (long j = i; j >= l; j--)
                r_sqr(C, res, res);
            r_mul(C, res, res, &P->tab[(val - 1) / 2]);
        } else {
            r_copy(C, res, &P->tab[(val - 1) / 2]);
            started = 1;
        }
        i = l - 1;
    }
}

/* z^j for 0 <= j <= 7 (needs the table and z2, z4, z6) */
static const elt *zpow(round_t *P, int j)
{
    switch (j) {
    case 0: return &P->one;
    case 1: return &P->tab[0];
    case 2: return &P->z2;
    case 3: return &P->tab[1];
    case 4: return &P->z4;
    case 5: return &P->tab[2];
    case 6: return &P->z6;
    default: return &P->tab[3];
    }
}

/* One round for the unit z (R-form) with state st.  third = 0: SQFT round (stops after
   step 3).  On a pass with want_out, *out receives the new state.  *iout receives the
   index i of step 5 (-1 when not reached).  If wout != NULL and step 2 passed, *wout
   receives z^((n^2-1)/8) itself (one inversion when sigma = -1, delta = 0). */
static int round_eval(ctx_t *C, round_t *P, const elt *z, const elt *st, int third,
                      int want_out, elt *out, int *iout, elt *wout)
{
    int u = P->u, delta = P->delta;
    *iout = -1;
    /* table of odd powers z, z^3, ..., and z^2, z^4, z^6 */
    r_copy(C, &P->tab[0], z);
    r_sqr(C, &P->z2, z);
    for (int j = 1; j < P->ntab; j++)
        r_mul(C, &P->tab[j], &P->tab[j - 1], &P->z2);
    r_sqr(C, &P->z4, &P->z2);
    r_sqr(C, &P->z6, &P->tab[1]);
    /* the long exponentiation T0 = z^floor(s/8), then u corrected cubings */
    if (P->fifth_mode) {
        /* N+1=15L, T=z^floor(L/8), j=L mod 8. Here P->s=5L. */
        r_pow_window(C,P,&P->T0,P->fifth_E);
        r_sqr(C,&P->T2,&P->T0);
        r_sqr(C,&P->T4,&P->T2);
        r_sqr(C,&P->T8,&P->T4);
        int j=P->fifth_rem;
        if (j) r_mul(C,&P->T8,&P->T8,zpow(P,j));
        /* B=(T^8 z^j)^3=z^(3L). */
        r_sqr(C,&P->fifth_point,&P->T8);
        r_mul(C,&P->fifth_point,&P->fifth_point,&P->T8);
        /* Original T0=z^floor(5L/8) = T^5 z^floor(5j/8). */
        r_mul(C,&P->T0,&P->T4,&P->T0);
        if (5*j/8) r_mul(C,&P->T0,&P->T0,zpow(P,5*j/8));
    } else {
        r_pow_window(C,P,&P->T0,P->E);
    }

    r_copy(C, &P->T, &P->T0);
    int rho = P->smod8;
    for (int j = 0; j < u; j++) {
        r_sqr(C, &P->X, &P->T);
        r_mul(C, &P->T, &P->X, &P->T);
        int kk = (3 * rho) / 8;
        if (kk)
            r_mul(C, &P->T, &P->T, zpow(P, kk));
        rho = (3 * rho) % 8;
    }
    r_sqr(C, &P->T2, &P->T);
    r_sqr(C, &P->T4, &P->T2);
    r_sqr(C, &P->T8, &P->T4);
    /* step 2 */
    int have_d = 0; /* when 1, P->sc2 holds D and the test is D*w in D*S */
    if (P->sigma == 1) {
        r_mul(C, &P->X, &P->T8, zpow(P, delta + 1));
        r_conj(C, &P->Y, z);
        if (!r_eq(C, &P->X, &P->Y))
            return C_CONJ;
        /* w = N(T) T^delta z^(delta(delta+2)/8) */
        r_norm(C, P->sc1, &P->T);
        const elt *td = delta == 0 ? &P->one : delta == 2 ? &P->T2 : &P->T4;
        r_scal(C, &P->X, P->sc1, td);
        if (delta == 6)
            r_mul(C, &P->X, &P->X, &P->T2);
        int zq = delta * (delta + 2) / 8;
        if (zq)
            r_mul(C, &P->X, &P->X, zpow(P, zq));
    } else {
        r_mul(C, &P->X, &P->T8, zpow(P, delta));
        r_norm(C, P->sc1, z);
        if (!limbs_eq(C, P->X.e0, P->sc1) || !mpn_zero_p(P->X.e1, C->k))
            return C_CONJ;
        r_conj(C, &P->Y, &P->T);
        if (delta == 0) {
            /* w = conj(T)/T: test conj(T)^2 against N(T) * S */
            r_sqr(C, &P->X, &P->Y);
            r_norm(C, P->sc2, &P->T);
            have_d = 1;
        } else {
            /* w = conj(T) T^(delta-1) z^(delta(delta-2)/8) */
            if (delta == 2) {
                r_mul(C, &P->X, &P->Y, &P->T);
            } else if (delta == 4) {
                r_mul(C, &P->X, &P->Y, &P->T2);
                r_mul(C, &P->X, &P->X, &P->T);
                r_mul(C, &P->X, &P->X, zpow(P, 1));
            } else {
                r_mul(C, &P->X, &P->Y, &P->T4);
                r_mul(C, &P->X, &P->X, &P->T);
                r_mul(C, &P->X, &P->X, zpow(P, 3));
            }
        }
    }
    if (wout) {
        r_copy(C, wout, &P->X);
        if (have_d) {
            mpz_t a;
            mpz_init(a);
            from_form(C, C->x1, P->sc2);
            mpz_from_limbs(a, C->x1, C->k);
            if (!mpz_invert(a, a, C->nz))
                die("N(T) not invertible");
            limbs_from_mpz(C->x1, C->k, a);
            to_form(C, C->x2, C->x1);
            r_scal(C, wout, C->x2, wout);
            mpz_clear(a);
        }
    }
    /* step 3 */
    int match = 0;
    if (P->learn_eighth) {
        /* wout holds the literal z^((n^2-1)/8), after the Frobenius check. */
        r_sqr(C, &P->Y, wout);
        if (P->learn_eighth == 1) {
            if (!mpn_zero_p(P->Y.e0,C->k) ||
                (!limbs_eq(C,P->Y.e1,C->one) && !limbs_eq(C,P->Y.e1,C->mone)))
                return C_EIGHTH;
        } else {
            r_sqr(C,&P->Y,&P->Y);
            if (!limbs_eq(C,P->Y.e0,C->mone) || !mpn_zero_p(P->Y.e1,C->k))
                return C_EIGHTH;
        }
        set_anchor(C,P,wout);
        P->learn_eighth=0;
        match=1;
    }
    for (int j = 0; j < 4 && !match; j++) {
        if (have_d) {
            r_scal(C, &P->Y, P->sc2, &P->S[j]);
            match = r_eq(C, &P->X, &P->Y);
        } else {
            match = r_eq(C, &P->X, &P->S[j]);
        }
    }
    if (!match)
        return C_EIGHTH;
    if (!third)
        return C_PASS;
    /* steps 4 to 10: W0 = z^s = T0^8 z^(s mod 8) */
    r_sqr(C, &P->Wc, &P->T0);
    r_sqr(C, &P->Wc, &P->Wc);
    r_sqr(C, &P->Wc, &P->Wc);
    if (P->smod8)
        r_mul(C, &P->Wc, &P->Wc, zpow(P, P->smod8));
    int st_one = r_eq(C, st, &P->one);
    int i = 0;
    if (P->sigma == 1) {
        /* z^(3^j r) = N(W0)^(3^j), a residue */
        limb *y = P->sc1, *prev = P->sc2;
        r_norm(C, y, &P->Wc);
        while (!limbs_eq(C, y, C->one)) {
            if (i == u)
                die("internal: z^(n^2-1) != 1");
            mpn_copyi(prev, y, C->k);
            mmul(C, C->x2, y, y);
            mmul(C, y, C->x2, prev);
            i++;
        }
        *iout = i;
        if (i == 0) {
            if (want_out)
                r_copy(C, out, st);
            return C_PASS;
        }
        if (st_one) {
            mmul(C, C->x2, prev, prev);
            mod_add(C, C->x2, C->x2, prev);
            mod_add(C, C->x2, C->x2, C->one);
            if (!mpn_zero_p(C->x2, C->k))
                return C_PHI3;
        } else {
            mpn_copyi(P->X.e0, prev, C->k);
            mpn_zero(P->X.e1, C->k);
            r_sqr(C, &P->Y, st);
            if (!r_eq(C, &P->X, st) && !r_eq(C, &P->X, &P->Y))
                return C_EPS3;
        }
        if (want_out) {
            mpn_copyi(out->e0, prev, C->k);
            mpn_zero(out->e1, C->k);
        }
        return C_PASS;
    }
    /* sigma = -1: z^(3^j r) = conj(W_j)/W_j, W_j = W0^(3^j); it is 1 iff W_j has no x part */
    while (!mpn_zero_p(P->Wc.e1, C->k)) {
        if (i == u)
            die("internal: z^(n^2-1) != 1");
        r_copy(C, &P->Pv, &P->Wc);
        r_sqr(C, &P->X, &P->Wc);
        r_mul(C, &P->Wc, &P->X, &P->Pv);
        i++;
    }
    *iout = i;
    if (i == 0) {
        if (want_out)
            r_copy(C, out, st);
        return C_PASS;
    }
    /* eps3' = conj(Pv)/Pv with Pv = a + b x;  Phi_3(eps3') = 0 iff 3a^2 + c b^2 = 0 */
    if (st_one) {
        mmul(C, C->x1, P->Pv.e0, P->Pv.e0);
        mmul(C, C->x2, P->Pv.e1, P->Pv.e1);
        mod_dbl(C, P->sc1, C->x1);
        mod_add(C, P->sc1, P->sc1, C->x1);
        if (C->c == -1) {
            mod_sub(C, P->sc1, P->sc1, C->x2);
        } else if (C->c == 2) {
            mod_add(C, P->sc1, P->sc1, C->x2);
            mod_add(C, P->sc1, P->sc1, C->x2);
        } else {
            mod_mul_small(C, C->x3, C->x2, (limb)C->c);
            mod_add(C, P->sc1, P->sc1, C->x3);
        }
        if (!mpn_zero_p(P->sc1, C->k))
            return C_PHI3;
    } else {
        /* eps3' in {st, st^2}  iff  conj(Pv) = st Pv or conj(Pv) = st^2 Pv */
        r_conj(C, &P->X, &P->Pv);
        r_mul(C, &P->Y, st, &P->Pv);
        int ok = r_eq(C, &P->X, &P->Y);
        if (!ok) {
            r_mul(C, &P->Y, st, &P->Y);
            ok = r_eq(C, &P->X, &P->Y);
        }
        if (!ok)
            return C_EPS3;
    }
    if (want_out) {
        mpz_t a;
        mpz_init(a);
        r_norm(C, P->sc1, &P->Pv);
        from_form(C, C->x1, P->sc1);
        mpz_from_limbs(a, C->x1, C->k);
        if (!mpz_invert(a, a, C->nz))
            die("N(W) not invertible");
        limbs_from_mpz(C->x1, C->k, a);
        to_form(C, P->sc1, C->x1);
        r_conj(C, &P->X, &P->Pv);
        r_sqr(C, &P->X, &P->X);
        r_scal(C, out, P->sc1, &P->X);
        mpz_clear(a);
    }
    return C_PASS;
}

/* B = z^((n+1)/5). Frobenius gives conj(B)/B = z^((n^2-1)/5).
   Mode 1 learns this generator, mode 2 tests against its full global subgroup. */
static int fifth_endpoint(ctx_t *C,round_t *P)
{
    elt *B=&P->fifth_point;
    r_conj(C,&P->X,B);
    if (r_eq(C,&P->X,B)) {
        if (P->fifth_mode==1) { P->fifth_mode=0; fifth_release(P); }
        return C_PASS;
    }
    if (P->fifth_mode==2) {
        for (int j=0;j<4;++j) {
            r_mul(C,&P->Y,B,&P->fifth_roots[j]);
            if (r_eq(C,&P->X,&P->Y)) return C_PASS;
        }
        return C_EPS3;
    }
    mpz_t den;
    mpz_init(den);
    r_norm(C,P->sc1,B);
    from_form(C,C->x1,P->sc1);
    mpz_from_limbs(den,C->x1,C->k);
    if (!mpz_invert(den,den,C->nz)) { mpz_clear(den);return C_ZGCD; }
    limbs_from_mpz(C->x1,C->k,den);
    to_form(C,P->sc1,C->x1);
    r_sqr(C,&P->Y,&P->X);
    for (int j=0;j<4;++j) elt_alloc(C,&P->fifth_roots[j]);
    P->fifth_allocated=2;
    r_scal(C,&P->fifth_roots[0],P->sc1,&P->Y);
    mod_sub(C,P->sc2,P->fifth_roots[0].e0,C->one);
    from_form(C,C->x1,P->sc2);
    mpz_from_limbs(den,C->x1,C->k);
    mpz_gcd(den,den,C->nz);
    int ok=mpz_cmp_ui(den,1)==0;
    mpz_clear(den);
    if (!ok) return C_ZGCD;
    r_sqr(C,&P->fifth_roots[1],&P->fifth_roots[0]);
    r_mul(C,&P->fifth_roots[2],&P->fifth_roots[1],&P->fifth_roots[0]);
    r_sqr(C,&P->fifth_roots[3],&P->fifth_roots[1]);
    P->fifth_mode=2;
    return C_PASS;
}

/* ------------------------------------------------------------------------------------
 * 6. start-up MR2 (spec 3.1), trial division, choice of c, sampling of z
 * ---------------------------------------------------------------------------------- */
static const unsigned PRIMES200[] = {
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83,
    89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149, 151, 157, 163, 167, 173, 179,
    181, 191, 193, 197, 199};

/* (c, 0) on success; (0, reason) if a factor of n was met */
static long choose_c(const mpz_t n, int rule_random, rng_t *rng, int *reason)
{
    mpz_t cz;
    mpz_init(cz);
    long res = 0;
    *reason = 0;
    if (rule_random) {
        size_t L = mpz_sizeinbase(n, 2);
        uint64_t cap = (uint64_t)L * L;
        if (cap < 64)
            cap = 64;
        for (int k = 0; k < 100; k++) {
            uint64_t c = 3 + rng_below_u64(rng, cap - 2);
            mpz_set_ui(cz, c);
            int j = qr_mpz(cz, n);
            if (j == -1) {
                res = (long)c;
                goto done;
            }
            if (j == 0) {
                *reason = C_CGCD;
                goto done;
            }
        }
    }
    for (long c = 3;; c++) {
        mpz_set_ui(cz, (unsigned long)c);
        int j = qr_mpz(cz, n);
        if (j == -1) {
            res = c;
            break;
        }
        if (j == 0) {
            *reason = C_CGCD;
            break;
        }
    }
done:
    mpz_clear(cz);
    return res;
}

/* MR2 exponentiation with a word base b: alpha = b^e (R-form) */
static void small_base_pow(ctx_t *C, limb *acc, limb b, const mpz_t e)
{
    mod_mul_small(C, acc, C->one, b);
    for (long i = (long)mpz_sizeinbase(e, 2) - 2; i >= 0; i--) {
        mmul(C, acc, acc, acc);
        if (mpz_tstbit(e, i)) {
            if (b == 2)
                mod_dbl(C, acc, acc);
            else
                mod_mul_small(C, acc, acc, b);
        }
    }
}

/* returns 0 and sets alpha (R-form) and eps, or C_MR2 */
static int mr2_run(ctx_t *C, limb *alpha, elt *eps)
{
    mpz_t e;
    mpz_init(e);
    limb r8 = mpz_getlimbn(C->nz, 0) & 7;
    int res = 0;
    if ((r8 & 3) == 3) {
        mpz_sub_ui(e, C->nz, 3);
        mpz_fdiv_q_2exp(e, e, 2);
        small_base_pow(C, alpha, 2, e);
        mmul(C, C->x1, alpha, alpha);
        mod_dbl(C, C->x1, C->x1);
        if (!limbs_eq(C, C->x1, C->one) && !limbs_eq(C, C->x1, C->mone))
            res = C_MR2;
        mpn_copyi(eps->e0, alpha, C->k);
        mpn_copyi(eps->e1, alpha, C->k);
    } else if (r8 == 5) {
        mpz_sub_ui(e, C->nz, 1);
        mpz_fdiv_q_2exp(e, e, 2);
        small_base_pow(C, alpha, 2, e);
        mmul(C, C->x1, alpha, alpha);
        if (!limbs_eq(C, C->x1, C->mone))
            res = C_MR2;
        mpn_zero(eps->e0, C->k);
        mod_add(C, C->x1, C->one, alpha);
        mod_half(C, eps->e1, C->x1);
    } else {
        mpz_sub_ui(e, C->nz, 1);
        mpz_fdiv_q_2exp(e, e, 3);
        small_base_pow(C, alpha, (limb)C->c, e);
        mmul(C, C->x1, alpha, alpha);
        mmul(C, C->x1, C->x1, C->x1);
        if (!limbs_eq(C, C->x1, C->mone))
            res = C_MR2;
        mpn_copyi(eps->e0, alpha, C->k);
        mpn_zero(eps->e1, C->k);
    }
    mpz_clear(e);
    return res;
}

/* z uniform among nonzero elements with (N(z)/n) = -1; C_ZGCD if the symbol is 0 */
static int sample_z(const mpz_t n, long c, rng_t *rng, mpz_t z0, mpz_t z1, mpz_t tmp)
{
    if (mpz_sizeinbase(n, 2) <= 62) {
        uint64_t nn = mpz_get_ui(n);
        for (;;) {
            uint64_t a = rng_below_u64(rng, nn), b = rng_below_u64(rng, nn);
            if (a == 0 && b == 0)
                continue;
            unsigned __int128 a2 = (unsigned __int128)a * a % nn;
            unsigned __int128 b2 = (unsigned __int128)b * b % nn;
            uint64_t cb2, nm;
            if (c == -1) {
                nm = (uint64_t)((a2 + b2) % nn);
            } else {
                cb2 = (uint64_t)((unsigned __int128)b2 * (uint64_t)c % nn);
                nm = (uint64_t)((a2 + nn - cb2) % nn);
            }
            int j = qr_u64(nm, nn);
            if (j == 1)
                continue;
            if (j == 0)
                return C_ZGCD;
            mpz_set_ui(z0, a);
            mpz_set_ui(z1, b);
            return 0;
        }
    }
    for (;;) {
        rng_below(rng, z0, n);
        rng_below(rng, z1, n);
        if (mpz_sgn(z0) == 0 && mpz_sgn(z1) == 0)
            continue;
        mpz_mul(tmp, z1, z1);
        if (c == -1)
            mpz_neg(tmp, tmp);
        else
            mpz_mul_ui(tmp, tmp, (unsigned long)c);
        mpz_submul(tmp, z0, z0);
        mpz_neg(tmp, tmp); /* z0^2 - c z1^2 */
        mpz_mod(tmp, tmp, n);
        int j = qr_mpz(tmp, n);
        if (j == 1)
            continue;
        if (j == 0)
            return C_ZGCD;
        return 0;
    }
}

/* ------------------------------------------------------------------------------------
 * 7. the complete tests (spec 3.5)
 * ---------------------------------------------------------------------------------- */
typedef struct {
    int verdict_prime, reason;
    long c;
    int nrounds;
    char *trace; /* text "z0:z1:code:i" per round */
    size_t tlen, tcap;
} decision_t;

static void trace_add(decision_t *D, const char *s)
{
    size_t l = strlen(s);
    if (D->tlen + l + 2 > D->tcap) {
        D->tcap = 2 * (D->tlen + l + 2);
        D->trace = realloc(D->trace, D->tcap);
        if (!D->trace)
            die("out of memory");
    }
    if (D->tlen)
        D->trace[D->tlen++] = ' ';
    memcpy(D->trace + D->tlen, s, l + 1);
    D->tlen += l;
}

/* test = 1 (SQFT) or 3 (SQFT3); record != 0 keeps a trace of the rounds */
static int decide(const mpz_t n, int t, int test, int rule_random, rng_t *rng,
                  decision_t *D, int record)
{
    D->verdict_prime = 0;
    D->c = 0;
    D->nrounds = 0;
    if (test == 3 && (mpz_cmp_ui(n, 200) <= 0 || mpz_even_p(n)))
        die("SQFT3 is defined for odd n > 200");
    if (test == 1 && mpz_cmp_ui(n, 20) <= 0)
        die("SQFT is defined for n > 20");
    unsigned limit = test == 3 ? 200 : 20;
    for (unsigned j = 0; j < sizeof(PRIMES200) / sizeof(PRIMES200[0]) && PRIMES200[j] < limit; j++)
        if (mpz_divisible_ui_p(n, PRIMES200[j]))
            return D->reason = C_TRIAL;
    long c;
    limb r8 = mpz_getlimbn(n, 0) & 7;
    if ((r8 & 3) == 3) {
        c = -1;
    } else if (r8 == 5) {
        c = 2;
    } else {
        if (mpz_perfect_square_p(n))
            return D->reason = C_SQUARE;
        int why;
        c = choose_c(n, rule_random, rng, &why);
        if (!c)
            return D->reason = why;
    }
    ctx_t C;
    ctx_init(&C, n, c);
    elt eps, st, out, z;
    elt_alloc(&C, &eps);
    elt_alloc(&C, &st);
    elt_alloc(&C, &out);
    elt_alloc(&C, &z);
    limb *alpha = xmalloc(sizeof(limb) * C.k);
    int res = mr2_run(&C, alpha, &eps);
    round_t P;
    mpz_t z0, z1, tmp;
    mpz_init(z0);
    mpz_init(z1);
    mpz_init(tmp);
    if (res) {
        D->reason = res;
        goto finish;
    }
    D->c = c;
    round_init(&C, &P, &eps);
    r_set_one(&C, &st);
    for (int k = 0; k < t; k++) {
        int zr = sample_z(n, c, rng, z0, z1, tmp);
        if (zr) {
            res = zr;
            break;
        }
        elt_to_form(&C, &z, z0, z1);
        int i;
        int code = round_eval(&C, &P, &z, &st, test == 3, test == 3 && k + 1 < t, &out, &i, NULL);
        D->nrounds++;
        if (record) {
            char *s0 = mpz_get_str(NULL, 16, z0), *s1 = mpz_get_str(NULL, 16, z1);
            char *buf = xmalloc(strlen(s0) + strlen(s1) + 40);
            sprintf(buf, "%s:%s:%d:%d", s0, s1, code, i);
            trace_add(D, buf);
            free(buf);
            free(s0);
            free(s1);
        }
        if (code != C_PASS) {
            res = code;
            break;
        }
        if (test == 3 && k + 1 < t)
            r_copy(&C, &st, &out);
    }
    round_clear(&P);
    D->reason = res;
    if (!res)
        D->verdict_prime = 1;
finish:
    mpz_clear(z0);
    mpz_clear(z1);
    mpz_clear(tmp);
    free(alpha);
    elt_free(&eps);
    elt_free(&st);
    elt_free(&out);
    elt_free(&z);
    ctx_clear(&C);
    return D->reason;
}

/* ------------------------------------------------------------------------------------
 * 8. modes
 * ---------------------------------------------------------------------------------- */
static int read_line(char **buf, size_t *cap, FILE *f)
{
    ssize_t r = getline(buf, cap, f);
    return r > 0;
}

static int mode_decide(void)
{
    char *line = NULL;
    size_t cap = 0;
    long count = 0;
    mpz_t n;
    mpz_init(n);
    char nh[70000], test[16], rule[16];
    unsigned long long seed;
    int t;
    decision_t D = {0};
    while (read_line(&line, &cap, stdin)) {
        if (sscanf(line, "%69999s %llu %d %15s %15s", nh, &seed, &t, test, rule) != 5)
            continue;
        mpz_set_str(n, nh, 16);
        rng_t rng = {seed};
        D.tlen = 0;
        if (D.trace)
            D.trace[0] = 0;
        decide(n, t, strcmp(test, "sqft3") == 0 ? 3 : 1, strcmp(rule, "random") == 0, &rng, &D, 1);
        printf("%s %s %ld%s%s\n", D.verdict_prime ? "prime" : "composite", reason_name[D.reason],
               D.c, D.tlen ? " " : "", D.tlen ? D.trace : "");
        count++;
    }
    printf("RESULT decide: %ld lines\n", count);
    free(line);
    free(D.trace);
    mpz_clear(n);
    return 0;
}

static void print_elt(ctx_t *C, const elt *a, mpz_t t0, mpz_t t1)
{
    elt_to_mpz(C, t0, t1, a);
    gmp_printf(" %Zx %Zx", t0, t1);
}

/* stdin lines "n_hex" (odd n > 200): "pass c alpha eps0 eps1" or "fail reason c" with
   the rule 'least' for c */
static int mode_startup(void)
{
    char *line = NULL;
    size_t cap = 0;
    long count = 0;
    mpz_t n, t0, t1;
    mpz_init(n);
    mpz_init(t0);
    mpz_init(t1);
    static char nh[70000];
    while (read_line(&line, &cap, stdin)) {
        if (sscanf(line, "%69999s", nh) != 1)
            continue;
        mpz_set_str(n, nh, 16);
        count++;
        long c;
        limb r8 = mpz_getlimbn(n, 0) & 7;
        if ((r8 & 3) == 3) {
            c = -1;
        } else if (r8 == 5) {
            c = 2;
        } else {
            if (mpz_perfect_square_p(n)) {
                printf("fail square 0\n");
                continue;
            }
            int why;
            c = choose_c(n, 0, NULL, &why);
            if (!c) {
                printf("fail %s 0\n", reason_name[why]);
                continue;
            }
        }
        ctx_t C;
        ctx_init(&C, n, c);
        elt eps;
        elt_alloc(&C, &eps);
        limb *alpha = xmalloc(sizeof(limb) * C.k);
        int res = mr2_run(&C, alpha, &eps);
        if (res) {
            printf("fail mr2 %ld\n", c);
        } else {
            from_form(&C, C.x1, alpha);
            mpz_from_limbs(t0, C.x1, C.k);
            gmp_printf("pass %ld %Zx", c, t0);
            print_elt(&C, &eps, t0, t1);
            printf("\n");
        }
        free(alpha);
        elt_free(&eps);
        ctx_clear(&C);
    }
    printf("RESULT startup: %ld lines\n", count);
    free(line);
    return 0;
}

static int mode_rounds(void)
{
    char *line = NULL;
    size_t cap = 0;
    long count = 0;
    mpz_t n, a[6], t0, t1;
    mpz_init(n);
    mpz_init(t0);
    mpz_init(t1);
    for (int j = 0; j < 6; j++)
        mpz_init(a[j]);
    static char f[8][70000];
    long c;
    while (read_line(&line, &cap, stdin)) {
        if (sscanf(line, "%69999s %ld %69999s %69999s %69999s %69999s %69999s %69999s", f[0], &c,
                   f[2], f[3], f[4], f[5], f[6], f[7]) != 8)
            continue;
        mpz_set_str(n, f[0], 16);
        for (int j = 0; j < 6; j++)
            mpz_set_str(a[j], f[2 + j], 16);
        ctx_t C;
        ctx_init(&C, n, c);
        elt eps, st, z, out;
        elt_alloc(&C, &eps);
        elt_alloc(&C, &st);
        elt_alloc(&C, &z);
        elt_alloc(&C, &out);
        elt_to_form(&C, &eps, a[0], a[1]);
        elt_to_form(&C, &st, a[2], a[3]);
        elt_to_form(&C, &z, a[4], a[5]);
        round_t P;
        round_init(&C, &P, &eps);
        int i;
        int code = round_eval(&C, &P, &z, &st, 1, 1, &out, &i, NULL);
        int sq = code == C_CONJ || code == C_EIGHTH ? code : 0;
        printf("%d %d", code, i);
        if (code == C_PASS)
            print_elt(&C, &out, t0, t1);
        else
            printf(" - -");
        print_elt(&C, &P.T0, t0, t1);
        print_elt(&C, &P.T, t0, t1);
        printf(" %d\n", sq);
        round_clear(&P);
        elt_free(&eps);
        elt_free(&st);
        elt_free(&z);
        elt_free(&out);
        ctx_clear(&C);
        count++;
    }
    printf("RESULT rounds: %ld lines\n", count);
    free(line);
    return 0;
}

/* random prime of `bits` bits in the class a mod q (fresh candidate each try) */
static void random_prime_class(mpz_t p, rng_t *rng, int bits, unsigned a, unsigned q)
{
    mpz_t lo, span;
    mpz_init(lo);
    mpz_init(span);
    mpz_setbit(lo, bits - 1);
    mpz_set(span, lo);
    for (;;) {
        rng_below(rng, p, span);
        mpz_add(p, p, lo);
        unsigned long r = mpz_fdiv_ui(p, q);
        mpz_sub_ui(p, p, r);
        mpz_add_ui(p, p, a);
        if (mpz_sizeinbase(p, 2) != (size_t)bits)
            continue;
        if (mpz_probab_prime_p(p, 30))
            break;
    }
    mpz_clear(lo);
    mpz_clear(span);
}

static int mode_genprimes(int argc, char **argv)
{
    if (argc < 7)
        die("genprimes SEED PER_CELL MINBITS MAXBITS NSTRESS");
    rng_t rng = {strtoull(argv[2], 0, 10)};
    int per = atoi(argv[3]), lo = atoi(argv[4]), hi = atoi(argv[5]), nstress = atoi(argv[6]);
    static const unsigned cls[8] = {1, 5, 7, 11, 13, 17, 19, 23};
    mpz_t p;
    mpz_init(p);
    long count = 0;
    for (int b = lo; b <= hi; b++)
        for (int j = 0; j < 8; j++)
            for (int r = 0; r < per; r++) {
                random_prime_class(p, &rng, b, cls[j], 24);
                gmp_printf("%Zx\n", p);
                count++;
            }
    /* primes k 2^a 3^b +- 1 with large powers of 2 and 3 in n^2 - 1 */
    for (int s = 0; s < nstress;) {
        int a = 3 + (int)rng_below_u64(&rng, 120), e3 = 1 + (int)rng_below_u64(&rng, 120);
        mpz_ui_pow_ui(p, 3, e3);
        mpz_mul_2exp(p, p, a);
        mpz_mul_ui(p, p, 1 + rng_below_u64(&rng, 1000));
        if (rng_next(&rng) & 1)
            mpz_add_ui(p, p, 1);
        else
            mpz_sub_ui(p, p, 1);
        size_t L = mpz_sizeinbase(p, 2);
        if (L < 20 || L > 600 || !mpz_probab_prime_p(p, 30))
            continue;
        gmp_printf("%Zx\n", p);
        s++;
        count++;
    }
    fprintf(stderr, "RESULT genprimes: %ld primes\n", count);
    mpz_clear(p);
    return 0;
}

/* canonical label of the class {w, -w, w^3, -w^3}: the smallest member (e0 then e1) */
static void class_label(ctx_t *C, const elt *w, mpz_t b0, mpz_t b1)
{
    elt v[4];
    for (int j = 0; j < 4; j++)
        elt_alloc(C, &v[j]);
    r_copy(C, &v[0], w);
    r_neg(C, &v[1], w);
    r_sqr(C, &v[2], w);
    r_mul(C, &v[2], &v[2], w);
    r_neg(C, &v[3], &v[2]);
    mpz_t a0, a1;
    mpz_init(a0);
    mpz_init(a1);
    for (int j = 0; j < 4; j++) {
        elt_to_mpz(C, a0, a1, &v[j]);
        int cmp = j == 0 ? -1 : mpz_cmp(a0, b0);
        if (cmp == 0)
            cmp = mpz_cmp(a1, b1);
        if (j == 0 || cmp < 0) {
            mpz_set(b0, a0);
            mpz_set(b1, a1);
        }
    }
    mpz_clear(a0);
    mpz_clear(a1);
    for (int j = 0; j < 4; j++)
        elt_free(&v[j]);
}

typedef struct {
    mpz_t l0, l1;
    unsigned long sqft, sqft3, i0;
} cls_t;

typedef struct {
    cls_t *v;
    int n, cap;
} tally_t;

static cls_t *tally_get(tally_t *T, const mpz_t l0, const mpz_t l1)
{
    for (int j = 0; j < T->n; j++)
        if (mpz_cmp(T->v[j].l0, l0) == 0 && mpz_cmp(T->v[j].l1, l1) == 0)
            return &T->v[j];
    if (T->n == T->cap) {
        T->cap = T->cap ? 2 * T->cap : 16;
        T->v = realloc(T->v, sizeof(cls_t) * T->cap);
        if (!T->v)
            die("out of memory");
    }
    cls_t *e = &T->v[T->n++];
    mpz_init_set(e->l0, l0);
    mpz_init_set(e->l1, l1);
    e->sqft = e->sqft3 = e->i0 = 0;
    return e;
}

/* the class of every w = z^((n^2-1)/8) with w^4 = -1 that passes step 2, and the
   third-root outcome with eps3 = 1; the anchor is "any member of that class" */
typedef struct {
    unsigned long trials, zgcd, conj_pass, w4, sqft_pass, sqft3_pass;
} mcstat_t;

static int classify(ctx_t *C, round_t *P, const elt *z, tally_t *T, mcstat_t *M, elt *w,
                    mpz_t l0, mpz_t l1, int *third_code)
{
    /* run the round with a dummy anchor equal to w itself: first evaluate up to w */
    int i;
    int code = round_eval(C, P, z, &P->one, 0, 0, NULL, &i, w);
    if (code == C_CONJ)
        return 0;
    M->conj_pass++;
    /* w^4 = -1 ? */
    elt q;
    elt_alloc(C, &q);
    r_sqr(C, &q, w);
    r_sqr(C, &q, &q);
    int ok = limbs_eq(C, q.e0, C->mone) && mpn_zero_p(q.e1, C->k);
    elt_free(&q);
    if (!ok)
        return 0;
    M->w4++;
    class_label(C, w, l0, l1);
    cls_t *e = tally_get(T, l0, l1);
    e->sqft++;
    M->sqft_pass++;
    /* third-root part with eps3 = 1: rerun with the class itself as the anchor */
    set_anchor(C, P, w);
    code = round_eval(C, P, z, &P->one, 1, 0, NULL, &i, NULL);
    if (code == C_CONJ || code == C_EIGHTH)
        die("internal: class anchor rejected its own z");
    *third_code = code;
    if (code == C_PASS) {
        e->sqft3++;
        M->sqft3_pass++;
        if (i == 0)
            e->i0++;
    }
    return 1;
}

static int mode_mc(int argc, char **argv)
{
    if (argc < 6)
        die("mc N_HEX C TRIALS SEED");
    mpz_t n, z0, z1, tmp, l0, l1;
    mpz_init(n);
    mpz_init(z0);
    mpz_init(z1);
    mpz_init(tmp);
    mpz_init(l0);
    mpz_init(l1);
    mpz_set_str(n, argv[2], 16);
    long c = atol(argv[3]);
    unsigned long trials = strtoul(argv[4], 0, 10);
    rng_t rng = {strtoull(argv[5], 0, 10)};
    ctx_t C;
    ctx_init(&C, n, c);
    elt dummy, z, w;
    elt_alloc(&C, &dummy);
    elt_alloc(&C, &z);
    elt_alloc(&C, &w);
    r_set_one(&C, &dummy);
    round_t P;
    round_init(&C, &P, &dummy);
    /* the anchor MR2 would output (if it passes with this c) */
    limb *alpha = xmalloc(sizeof(limb) * C.k);
    elt eps;
    elt_alloc(&C, &eps);
    int mr = mr2_run(&C, alpha, &eps);
    mpz_t m0, m1;
    mpz_init(m0);
    mpz_init(m1);
    if (!mr)
        class_label(&C, &eps, m0, m1);
    tally_t T = {0};
    mcstat_t M = {0};
    int tc;
    for (unsigned long k = 0; k < trials; k++) {
        M.trials++;
        if (sample_z(n, c, &rng, z0, z1, tmp)) {
            M.zgcd++;
            continue;
        }
        elt_to_form(&C, &z, z0, z1);
        classify(&C, &P, &z, &T, &M, &w, l0, l1, &tc);
    }
    gmp_printf("MC n=%Zd c=%ld trials=%lu zgcd=%lu conj_pass=%lu w4=%lu classes_seen=%d "
               "sqft_pass_all=%lu sqft3_pass_all=%lu mr2=%s",
               n, c, M.trials, M.zgcd, M.conj_pass, M.w4, T.n, M.sqft_pass, M.sqft3_pass,
               mr ? "fail" : "pass");
    unsigned long msq = 0, ms3 = 0, best1 = 0, best3 = 0;
    for (int j = 0; j < T.n; j++) {
        if (T.v[j].sqft > best1)
            best1 = T.v[j].sqft;
        if (T.v[j].sqft3 > best3)
            best3 = T.v[j].sqft3;
        if (!mr && mpz_cmp(T.v[j].l0, m0) == 0 && mpz_cmp(T.v[j].l1, m1) == 0) {
            msq = T.v[j].sqft;
            ms3 = T.v[j].sqft3;
        }
    }
    printf(" max_class_sqft=%lu max_class_sqft3=%lu mr2_class_sqft=%lu mr2_class_sqft3=%lu\n",
           best1, best3, msq, ms3);
    for (int j = 0; j < T.n; j++)
        gmp_printf("  class %Zx:%Zx sqft=%lu sqft3=%lu i0=%lu%s\n", T.v[j].l0, T.v[j].l1,
                   T.v[j].sqft, T.v[j].sqft3, T.v[j].i0,
                   (!mr && mpz_cmp(T.v[j].l0, m0) == 0 && mpz_cmp(T.v[j].l1, m1) == 0) ? " (MR2 anchor)" : "");
    printf("RESULT mc: done\n");
    return 0;
}

static int mode_mcfull(int argc, char **argv)
{
    if (argc < 5)
        die("mcfull N_HEX TRIALS SEED");
    mpz_t n;
    mpz_init(n);
    mpz_set_str(n, argv[2], 16);
    unsigned long trials = strtoul(argv[3], 0, 10);
    rng_t rng = {strtoull(argv[4], 0, 10)};
    unsigned long acc3 = 0, acc1 = 0, reasons3[10] = {0}, reasons1[10] = {0};
    decision_t D = {0};
    for (unsigned long k = 0; k < trials; k++) {
        decide(n, 1, 3, 0, &rng, &D, 0);
        acc3 += D.verdict_prime;
        reasons3[D.reason]++;
        decide(n, 1, 1, 0, &rng, &D, 0);
        acc1 += D.verdict_prime;
        reasons1[D.reason]++;
    }
    gmp_printf("MCFULL n=%Zd trials=%lu sqft3_prime=%lu sqft_prime=%lu |", n, trials, acc3, acc1);
    for (int j = 0; j < 10; j++)
        if (reasons3[j])
            printf(" sqft3:%s=%lu", reason_name[j], reasons3[j]);
    for (int j = 0; j < 10; j++)
        if (reasons1[j])
            printf(" sqft:%s=%lu", reason_name[j], reasons1[j]);
    printf("\nRESULT mcfull: done\n");
    return 0;
}

/* a^2 - c b^2 mod n for n < 2^63 */
static uint64_t norm_u64(uint64_t a, uint64_t b, long c, uint64_t n)
{
    uint64_t a2 = (uint64_t)((unsigned __int128)a * a % n);
    uint64_t b2 = (uint64_t)((unsigned __int128)b * b % n);
    uint64_t cm = c >= 0 ? (uint64_t)c % n : n - ((uint64_t)(-c) % n);
    uint64_t cb2 = (uint64_t)((unsigned __int128)cm * b2 % n);
    return (a2 + (n - cb2)) % n;
}

/* every z of R(n,c) for small n: counts per class of the first round, and of a second
   round for every state eps3 produced by a first round */
static int mode_exhaust(int argc, char **argv)
{
    if (argc < 4)
        die("exhaust N C [MAX_STATES]");
    int max_states = argc > 4 ? atoi(argv[4]) : 3;
    mpz_t n, z0, z1, l0, l1;
    mpz_init(n);
    mpz_init(z0);
    mpz_init(z1);
    mpz_init(l0);
    mpz_init(l1);
    mpz_set_str(n, argv[2], 10);
    long c = atol(argv[3]);
    if (mpz_sizeinbase(n, 2) > 20)
        die("exhaust: n too large");
    uint64_t nn = mpz_get_ui(n);
    ctx_t C;
    ctx_init(&C, n, c);
    elt dummy, z, w, out;
    elt_alloc(&C, &dummy);
    elt_alloc(&C, &z);
    elt_alloc(&C, &w);
    elt_alloc(&C, &out);
    r_set_one(&C, &dummy);
    round_t P;
    round_init(&C, &P, &dummy);
    tally_t T = {0};
    mcstat_t M = {0};
    unsigned long units_m1 = 0;
    /* states produced: (class index, eps3') pairs */
    int nst = 0, capst = 64;
    mpz_t *st0 = xmalloc(sizeof(mpz_t) * capst), *st1 = xmalloc(sizeof(mpz_t) * capst);
    int *stcls = xmalloc(sizeof(int) * capst);
    for (uint64_t a = 0; a < nn; a++)
        for (uint64_t b = 0; b < nn; b++) {
            if (a == 0 && b == 0)
                continue;
            if (qr_u64(norm_u64(a, b, c, nn), nn) != -1)
                continue;
            units_m1++;
            mpz_set_ui(z0, a);
            mpz_set_ui(z1, b);
            elt_to_form(&C, &z, z0, z1);
            int tc;
            if (!classify(&C, &P, &z, &T, &M, &w, l0, l1, &tc))
                continue;
            if (tc != C_PASS)
                continue;
            /* the produced state for this class (classify left the class as anchor) */
            int i;
            round_eval(&C, &P, &z, &P.one, 1, 1, &out, &i, NULL);
            if (i == 0)
                continue;
            mpz_t e0, e1;
            mpz_init(e0);
            mpz_init(e1);
            elt_to_mpz(&C, e0, e1, &out);
            int idx = (int)(tally_get(&T, l0, l1) - T.v);
            int found = 0;
            for (int j = 0; j < nst; j++)
                if (stcls[j] == idx && mpz_cmp(st0[j], e0) == 0 && mpz_cmp(st1[j], e1) == 0)
                    found = 1;
            if (!found) {
                if (nst == capst) {
                    capst *= 2;
                    st0 = realloc(st0, sizeof(mpz_t) * capst);
                    st1 = realloc(st1, sizeof(mpz_t) * capst);
                    stcls = realloc(stcls, sizeof(int) * capst);
                }
                mpz_init_set(st0[nst], e0);
                mpz_init_set(st1[nst], e1);
                stcls[nst] = idx;
                nst++;
            }
            mpz_clear(e0);
            mpz_clear(e1);
        }
    gmp_printf("EXHAUST n=%Zd c=%ld units_m1=%lu conj_pass=%lu w4=%lu classes=%d\n", n, c,
               units_m1, M.conj_pass, M.w4, T.n);
    for (int j = 0; j < T.n; j++)
        gmp_printf("  class %Zx:%Zx sqft=%lu sqft3=%lu i0=%lu\n", T.v[j].l0, T.v[j].l1,
                   T.v[j].sqft, T.v[j].sqft3, T.v[j].i0);
    /* second round for the first max_states produced states */
    for (int s = 0; s < nst && s < max_states; s++) {
        cls_t *e = &T.v[stcls[s]];
        mpz_t w0, w1;
        mpz_init_set(w0, e->l0);
        mpz_init_set(w1, e->l1);
        elt_to_form(&C, &w, w0, w1);
        set_anchor(&C, &P, &w);
        elt stv;
        elt_alloc(&C, &stv);
        elt_to_form(&C, &stv, st0[s], st1[s]);
        unsigned long pass2 = 0;
        for (uint64_t a = 0; a < nn; a++)
            for (uint64_t b = 0; b < nn; b++) {
                if (a == 0 && b == 0)
                    continue;
                if (qr_u64(norm_u64(a, b, c, nn), nn) != -1)
                    continue;
                mpz_set_ui(z0, a);
                mpz_set_ui(z1, b);
                elt_to_form(&C, &z, z0, z1);
                int i;
                if (round_eval(&C, &P, &z, &stv, 1, 0, NULL, &i, NULL) == C_PASS)
                    pass2++;
            }
        gmp_printf("  state class=%Zx:%Zx eps3=%Zx:%Zx second_round_pass=%lu\n", w0, w1,
                   st0[s], st1[s], pass2);
        elt_free(&stv);
        mpz_clear(w0);
        mpz_clear(w1);
    }
    printf("RESULT exhaust: done\n");
    return 0;
}

static double thread_seconds(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts);
    return ts.tv_sec + 1e-9 * ts.tv_nsec;
}

static int cmp_double(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return x < y ? -1 : x > y;
}

static int mode_bench(int argc, char **argv)
{
    if (argc < 5)
        die("bench BITS REPS SEED");
    int bits = atoi(argv[2]), reps = atoi(argv[3]);
    rng_t rng = {strtoull(argv[4], 0, 10)};
    static const unsigned cls8[4] = {1, 3, 5, 7};
    mpz_t n, a, e, r;
    mpz_init(n);
    mpz_init(a);
    mpz_init(e);
    mpz_init(r);
    /* columns: complete SQFT3 (t = 1), mpz_powm full-width base, mpz_powm base 2,
       start-up alone (context + MR2), one round alone (table, power, chain, tests),
       sampling of z alone */
    enum { NCOL = 6 };
    static const char *col[NCOL] = {"sqft3", "powm", "powm_base2", "startup", "round", "sample"};
    double *tm[NCOL];
    for (int j = 0; j < NCOL; j++)
        tm[j] = xmalloc(sizeof(double) * reps);
    mpz_t two, z0, z1, tmp;
    mpz_init_set_ui(two, 2);
    mpz_init(z0);
    mpz_init(z1);
    mpz_init(tmp);
    for (int j = 0; j < 4; j++) {
        random_prime_class(n, &rng, bits, cls8[j], 8);
        mpz_sub_ui(e, n, 1);
        mpz_fdiv_q_2exp(e, e, 1);
        decision_t D = {0};
        /* a context for the separate round timing */
        long c;
        limb r8 = mpz_getlimbn(n, 0) & 7;
        int why;
        c = (r8 & 3) == 3 ? -1 : r8 == 5 ? 2 : choose_c(n, 0, NULL, &why);
        ctx_t C;
        ctx_init(&C, n, c);
        elt eps, st, z;
        elt_alloc(&C, &eps);
        elt_alloc(&C, &st);
        elt_alloc(&C, &z);
        limb *alpha = xmalloc(sizeof(limb) * C.k);
        if (mr2_run(&C, alpha, &eps))
            die("bench: start-up rejected a prime");
        round_t P;
        round_init(&C, &P, &eps);
        r_set_one(&C, &st);
        for (int k = 0; k < reps; k++) {
            rng_t rr = {rng_next(&rng)};
            double t0 = thread_seconds();
            decide(n, 1, 3, 0, &rr, &D, 0);
            double t1 = thread_seconds();
            if (!D.verdict_prime)
                die("bench: prime rejected");
            rng_below(&rng, a, n);
            double t2 = thread_seconds();
            mpz_powm(r, a, e, n);
            double t3 = thread_seconds();
            mpz_powm(r, two, e, n);
            double t4 = thread_seconds();
            {
                ctx_t C2;
                elt eps2;
                ctx_init(&C2, n, c);
                elt_alloc(&C2, &eps2);
                if (mr2_run(&C2, alpha, &eps2))
                    die("bench: start-up rejected a prime");
                elt_free(&eps2);
                ctx_clear(&C2);
            }
            double t5 = thread_seconds();
            if (sample_z(n, c, &rr, z0, z1, tmp))
                die("bench: sampling");
            elt_to_form(&C, &z, z0, z1);
            double t6 = thread_seconds();
            int i;
            if (round_eval(&C, &P, &z, &st, 1, 0, NULL, &i, NULL) != C_PASS)
                die("bench: round rejected a prime");
            double t7 = thread_seconds();
            double v[NCOL] = {t1 - t0, t3 - t2, t4 - t3, t5 - t4, t7 - t6, t6 - t5};
            for (int q = 0; q < NCOL; q++)
                tm[q][k] = v[q];
        }
        for (int q = 0; q < NCOL; q++)
            qsort(tm[q], reps, sizeof(double), cmp_double);
        printf("BENCH bits=%d n_mod_8=%u reps=%d", bits, cls8[j], reps);
        for (int q = 0; q < NCOL; q++)
            printf(" %s_min_us=%.1f %s_med_us=%.1f", col[q], 1e6 * tm[q][0], col[q], 1e6 * tm[q][reps / 2]);
        printf(" ratio_min=%.3f ratio_med=%.3f\n", tm[0][0] / tm[1][0], tm[0][reps / 2] / tm[1][reps / 2]);
        fflush(stdout);
        round_clear(&P);
        free(alpha);
        elt_free(&eps);
        elt_free(&st);
        elt_free(&z);
        ctx_clear(&C);
    }
    printf("RESULT bench: done\n");
    return 0;
}

/* thread CPU time per call of the basic operations at one size (cost-model calibration) */
static int mode_micro(int argc, char **argv)
{
    int bits = argc > 2 ? atoi(argv[2]) : 1024;
    long iters = argc > 3 ? atol(argv[3]) : 200000;
    rng_t rng = {99};
    mpz_t n, t;
    mpz_init(n);
    mpz_init(t);
    random_prime_class(n, &rng, bits, 3, 4);
    ctx_t C;
    ctx_init(&C, n, -1);
    mp_size_t k = C.k;
    limb *a = xmalloc(sizeof(limb) * 6 * k), *b = a + k, *r = b + k, *tt = r + k;
    rng_below(&rng, t, n);
    limbs_from_mpz(a, k, t);
    rng_below(&rng, t, n);
    limbs_from_mpz(b, k, t);
    double best[6] = {1e9, 1e9, 1e9, 1e9, 1e9, 1e9};
    elt za, zb;
    elt_alloc(&C, &za);
    elt_alloc(&C, &zb);
    mpn_copyi(za.e0, a, k);
    mpn_copyi(za.e1, b, k);
    mpn_copyi(zb.e0, b, k);
    mpn_copyi(zb.e1, a, k);
    for (int rep = 0; rep < 5; rep++) {
        double t0 = thread_seconds();
        for (long i = 0; i < iters; i++)
            mpn_mul_n(tt, a, b, k);
        double t1 = thread_seconds();
        for (long i = 0; i < iters; i++)
            mpn_sqr(tt, a, k);
        double t2 = thread_seconds();
        for (long i = 0; i < iters; i++) {
            mpn_mul_n(tt, a, b, k);
            redc(&C, r, tt);
        }
        double t3 = thread_seconds();
        for (long i = 0; i < iters; i++)
            r_sqr(&C, &za, &za);
        double t4 = thread_seconds();
        for (long i = 0; i < iters; i++)
            r_mul(&C, &za, &za, &zb);
        double t5 = thread_seconds();
        for (long i = 0; i < iters; i++)
            mod_mul_small(&C, r, a, 7);
        double t6 = thread_seconds();
        double v[6] = {t1 - t0, t2 - t1, t3 - t2, t4 - t3, t5 - t4, t6 - t5};
        for (int j = 0; j < 6; j++)
            if (v[j] < best[j])
                best[j] = v[j];
    }
    double u = 1e9 / iters;
    printf("MICRO bits=%d limbs=%ld ns/call: mul_n=%.1f sqr=%.1f mul+redc=%.1f (redc=%.1f) "
           "ring_sqr=%.1f ring_mul=%.1f word_mul_mod=%.1f | sqr/mul=%.3f redc/mul=%.3f\n",
           bits, (long)k, best[0] * u, best[1] * u, best[2] * u, (best[2] - best[0]) * u,
           best[3] * u, best[4] * u, best[5] * u, best[1] / best[0], (best[2] - best[0]) / best[0]);
    printf("RESULT micro: done\n");
    return 0;
}

/* ------------------------------------------------------------------------------------
 * 9. self test of the arithmetic against mpz
 * ---------------------------------------------------------------------------------- */
static int mode_selftest(void)
{
    rng_t rng = {12345};
    mpz_t n, a, b, x, y, t, u, v;
    mpz_init(n);
    mpz_init(a);
    mpz_init(b);
    mpz_init(x);
    mpz_init(y);
    mpz_init(t);
    mpz_init(u);
    mpz_init(v);
    long checks = 0;
    for (int it = 0; it < 3000; it++) {
        int bits = 20 + (int)rng_below_u64(&rng, 1200);
        mpz_set_ui(t, 0);
        mpz_setbit(t, bits);
        rng_below(&rng, n, t);
        mpz_setbit(n, bits - 1);
        mpz_setbit(n, 0);
        if (mpz_divisible_ui_p(n, 3))
            mpz_add_ui(n, n, 2);
        long cs[3] = {-1, 2, 3 + (long)rng_below_u64(&rng, 5000)};
        long c = cs[it % 3];
        ctx_t C;
        ctx_init(&C, n, c);
        rng_below(&rng, a, n);
        rng_below(&rng, b, n);
        limb *la = xmalloc(sizeof(limb) * C.k * 4), *lb = la + C.k, *lr = lb + C.k, *lf = lr + C.k;
        limbs_from_mpz(la, C.k, a);
        limbs_from_mpz(lb, C.k, b);
        /* mul_small */
        limb cc = 1 + rng_below_u64(&rng, 0xffffffffULL);
        mod_mul_small(&C, lr, la, cc);
        mpz_from_limbs(x, lr, C.k);
        mpz_mul_ui(y, a, cc);
        mpz_mod(y, y, n);
        if (mpz_cmp(x, y))
            die("selftest: mod_mul_small");
        /* R-form product */
        to_form(&C, lf, la);
        to_form(&C, lr, lb);
        mmul(&C, lr, lf, lr);
        from_form(&C, lr, lr);
        mpz_from_limbs(x, lr, C.k);
        mpz_mul(y, a, b);
        mpz_mod(y, y, n);
        if (mpz_cmp(x, y))
            die("selftest: mmul");
        /* ring product and square against schoolbook mpz */
        elt za, zb, zr;
        elt_alloc(&C, &za);
        elt_alloc(&C, &zb);
        elt_alloc(&C, &zr);
        mpz_t a1, b1;
        mpz_init(a1);
        mpz_init(b1);
        rng_below(&rng, a1, n);
        rng_below(&rng, b1, n);
        elt_to_form(&C, &za, a, a1);
        elt_to_form(&C, &zb, b, b1);
        r_mul(&C, &zr, &za, &zb);
        elt_to_mpz(&C, x, y, &zr);
        mpz_mul(t, a, b);
        mpz_mul(u, a1, b1);
        mpz_mul_si(u, u, c);
        mpz_add(t, t, u);
        mpz_mod(t, t, n);
        mpz_mul(u, a, b1);
        mpz_addmul(u, a1, b);
        mpz_mod(u, u, n);
        if (mpz_cmp(x, t) || mpz_cmp(y, u))
            die("selftest: r_mul");
        r_sqr(&C, &zr, &za);
        elt_to_mpz(&C, x, y, &zr);
        mpz_mul(t, a, a);
        mpz_mul(u, a1, a1);
        mpz_mul_si(u, u, c);
        mpz_add(t, t, u);
        mpz_mod(t, t, n);
        mpz_mul(u, a, a1);
        mpz_mul_2exp(u, u, 1);
        mpz_mod(u, u, n);
        if (mpz_cmp(x, t) || mpz_cmp(y, u))
            die("selftest: r_sqr");
        /* norm */
        r_norm(&C, lr, &za);
        from_form(&C, lr, lr);
        mpz_from_limbs(x, lr, C.k);
        mpz_mul(t, a, a);
        mpz_mul(u, a1, a1);
        mpz_mul_si(u, u, c);
        mpz_sub(t, t, u);
        mpz_mod(t, t, n);
        if (mpz_cmp(x, t))
            die("selftest: r_norm");
        /* symbol: mpz version against the word version on small moduli and against a
           power for prime moduli */
        if (bits <= 62) {
            if (qr_mpz(a, n) != qr_u64(mpz_get_ui(a), mpz_get_ui(n)))
                die("selftest: symbol (word)");
        }
        if (mpz_probab_prime_p(n, 20)) {
            mpz_sub_ui(t, n, 1);
            mpz_fdiv_q_2exp(t, t, 1);
            mpz_powm(x, a, t, n);
            int j = mpz_sgn(a) == 0 ? 0 : (mpz_cmp_ui(x, 1) == 0 ? 1 : -1);
            if (qr_mpz(a, n) != j)
                die("selftest: symbol (prime)");
        }
        mpz_clear(a1);
        mpz_clear(b1);
        elt_free(&za);
        elt_free(&zb);
        elt_free(&zr);
        free(la);
        ctx_clear(&C);
        checks++;
    }
    /* symbol multiplicativity in the modulus for composite moduli */
    for (int it = 0; it < 20000; it++) {
        uint64_t p = 3 + 2 * rng_below_u64(&rng, 1 << 20), q = 3 + 2 * rng_below_u64(&rng, 1 << 20);
        uint64_t aa = rng_next(&rng);
        if (qr_u64(aa, p * q) != qr_u64(aa, p) * qr_u64(aa, q))
            die("selftest: symbol multiplicativity");
        mpz_set_ui(a, aa);
        mpz_set_ui(n, p);
        mpz_mul_ui(n, n, q);
        mpz_mul(n, n, n); /* odd square > 2^64 for large p, q: exercises the mpz loop */
        mpz_mul_ui(n, n, p);
        int j3 = qr_u64(aa, p);
        j3 = j3 * j3 * j3 * qr_u64(aa, q) * qr_u64(aa, q);
        if (qr_mpz(a, n) != j3)
            die("selftest: symbol (mpz loop)");
    }
    printf("RESULT selftest: PASS (%ld arithmetic checks)\n", checks);
    return 0;
}

int main(int argc, char **argv)
{
    if (argc < 2) {
        fprintf(stderr, "modes: selftest decide rounds genprimes mc mcfull exhaust bench\n");
        return 1;
    }
    const char *m = argv[1];
    if (!strcmp(m, "selftest"))
        return mode_selftest();
    if (!strcmp(m, "decide"))
        return mode_decide();
    if (!strcmp(m, "rounds"))
        return mode_rounds();
    if (!strcmp(m, "startup"))
        return mode_startup();
    if (!strcmp(m, "genprimes"))
        return mode_genprimes(argc, argv);
    if (!strcmp(m, "mc"))
        return mode_mc(argc, argv);
    if (!strcmp(m, "mcfull"))
        return mode_mcfull(argc, argv);
    if (!strcmp(m, "exhaust"))
        return mode_exhaust(argc, argv);
    if (!strcmp(m, "bench"))
        return mode_bench(argc, argv);
    if (!strcmp(m, "micro"))
        return mode_micro(argc, argv);
    fprintf(stderr, "unknown mode %s\n", m);
    return 1;
}
