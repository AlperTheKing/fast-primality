/*
 * a4v2.c -- anchored primality test "A4", second version
 *
 * Decision for one odd integer n with a certified one-sided error: a prime is never
 * rejected; a fixed composite is reported "probable-prime" with probability at most
 * 2^-e, where e is the exponent printed with the verdict (e >= the requested k).
 *
 * Outline (statement and proofs: ../PROOF.md and PROOF-v2.md; ref/ holds the exhaustive
 * checks of the counting lemmas on small moduli)
 *
 *   1. trial division; the same pass lists the small primes of n-1 and n+1
 *   2. fixed scalar chain: a = least prime with (a/n) = -1, w = a^((n-1)/F).  The first
 *      value taken from it is a^((n-1)/2), which must be -1: a composite without small
 *      factors is normally rejected here, after one power with a word base.  The other
 *      prime-power components give elements of known exact order modulo every prime
 *      divisor of n ("anchors"), or prove n composite
 *   3. optional fixed torus chain: the same for the norm-one group of
 *      R = (Z/n)[X]/(X^2 - c), from the fixed element t + X (a Lucas ladder on traces)
 *   4. ring rounds: z uniform among the units of R whose norm has Jacobi symbol -1;
 *      z^n = conj(z) and the projections of z lie in the anchored cyclic groups
 *   5. scalar rounds: b uniform; b^(n-1) = 1 and its projections lie in the anchored
 *      cyclic groups
 *
 * Differences from a4.c (version 1, kept unchanged next to this directory):
 *   - default order of work: the scalar chain always comes first (v1 started with a ring
 *     chain on about a third of the inputs, 2.6 times the cost before the first test of
 *     n).  -P restores the order of v1 for inputs that are expected to be prime
 *   - one terminal test per fixed chain, the component of 2 first, no final correction
 *     in the membership test (three changes from Codex's "early-components" study)
 *   - anchors of partial order ("lifted" membership), the 2-part of n^2-1 as ring credit
 *     for n = 1 mod 4, one more scalar anchor learnt from the first ring round (Codex's
 *     studies "partial", "dyadic", "partial/learn"; proofs in PROOF-v2.md)
 *   - the separate torus chain is a ladder on traces, one square and one product per bit,
 *     instead of a chain in R with two products per bit (after Codex's "joint-ladder" study)
 *   - the prime table is a compile-time table (primes_gap.h); no sieve per process
 *
 * The long powers use the scalar Montgomery kernel of the reference SQFT3
 * implementation (same file, same compiler flags), so that operation counts and
 * timings are directly comparable with Miller-Rabin and SQFT3 in that arithmetic.
 *
 * Usage:  a4v2 [-k 128] [-v] [N ...]          decide decimal integers (stdin if none)
 *         a4v2 [-k 128] bench FILE REPS [FULL] time A4, Miller-Rabin and SQFT3 per line
 *         a4v2 [-k 40] count N                 exact acceptance counts for a small n
 *         a4v2 selftest
 * Options: -P (the input is expected to be prime: allow the ring chain first, as in v1)
 * Options for experiments: -B bound (at most 2^20), -S (scalar side only), -J (always
 *         both sides), --no-sqft3 (never hand over to SQFT3), --no-trial (keep going when
 *         a small prime divides n: exercises the algebra on small composites),
 *         --no-lift, --no-dyadic, --no-learn, --no-ladder (switch one refinement off),
 *         --seeded (reproducible coins; the error bound needs the OS generator),
 *         -a A and -t T (fixed base and fixed ring element t + X instead of the least
 *         admissible ones), --no-fallback (keep the anchored rounds whatever they cost),
 *         --force-dyadic (use the 2-part of n^2-1 whenever it is admissible);
 *         for "count": --all-bases (every admissible base below 4096 or --base-limit L),
 *         --probe (print the plan only)
 */
#define main a4_kernel_unused_main
#include "../../../grhprime/notes/frobenius/sqft3_fast.c"
#undef main

#include <math.h>
#include <limits.h>
#include <stdbool.h>
#if defined(__APPLE__) || defined(__FreeBSD__) || defined(__OpenBSD__)
#define A4_HAVE_ARC4 1
#else
#include <sys/random.h>
#endif

/* ================================================================== randomness */

static int a4_os_random = 1;
static rng_t a4_seeded = {0x243F6A8885A308D3ULL};

static void a4_random_bytes(void *buf, size_t len)
{
    if (!a4_os_random) {
        unsigned char *p = buf;
        while (len) {
            uint64_t x = rng_next(&a4_seeded);
            size_t take = len < 8 ? len : 8;
            memcpy(p, &x, take);
            p += take;
            len -= take;
        }
        return;
    }
#ifdef A4_HAVE_ARC4
    arc4random_buf(buf, len);
#else
    unsigned char *p = buf;
    while (len) {
        ssize_t got = getrandom(p, len, 0);
        if (got <= 0)
            die("getrandom failed");
        p += got;
        len -= (size_t)got;
    }
#endif
}

/* uniform residue in [lo, n) as k plain limbs, lo in {0, 1}; rejection on bit strings */
static void a4_uniform(const ctx_t *C, limb *r, int lo)
{
    mp_size_t k = C->k;
    limb mask = C->nsh ? (~(limb)0 >> C->nsh) : ~(limb)0;
    for (;;) {
        a4_random_bytes(r, (size_t)k * sizeof(limb));
        r[k - 1] &= mask;
        if (mpn_cmp(r, C->n, k) >= 0)
            continue;
        if (lo && mpn_zero_p(r, k))
            continue;
        return;
    }
}

/* ================================================================== small primes */

#include "primes_gap.h"

/* the odd primes below 2^20 in increasing order, from the compile-time table */
typedef struct {
    uint32_t p, i;
} pit_t;

static inline void pit_start(pit_t *it)
{
    it->p = 3;
    it->i = 0;
}

/* advance; returns 0 after the last prime of the table */
static inline int pit_next(pit_t *it)
{
    if (it->i + 1 >= A4_ODD_PRIMES)
        return 0;
    it->p += 2u * A4_HALF_GAP[it->i++];
    return 1;
}

/* ================================================================== arithmetic helpers */

/* r = x^e, 64-bit exponent, binary; r may equal x; tmp is one residue of scratch */
static void m_pow_u64(ctx_t *C, limb *r, const limb *x, uint64_t e, limb *tmp)
{
    if (e == 0) {
        mpn_copyi(r, C->one, C->k);
        return;
    }
    mpn_copyi(tmp, x, C->k);
    int top = 63 - __builtin_clzll(e);
    mpn_copyi(r, tmp, C->k);
    for (int i = top - 1; i >= 0; i--) {
        mmul(C, r, r, r);
        if ((e >> i) & 1)
            mmul(C, r, r, tmp);
    }
}

typedef struct {
    limb *tab; /* 128 residues */
    limb *sq, *acc;
} spow_t;

/* out = base^e, sliding window as in the reference scalar power; out != base */
static void m_pow_window(ctx_t *C, spow_t *W, limb *out, const limb *base, const mpz_t e)
{
    mp_size_t k = C->k;
    if (mpz_sgn(e) == 0) {
        mpn_copyi(out, C->one, k);
        return;
    }
    long bit = (long)mpz_sizeinbase(e, 2) - 1;
    int w = window_width((size_t)bit + 1);
    if (w > bit + 1)
        w = (int)bit + 1;
    int count = 1 << (w - 1);
    limb *tab = W->tab, *acc = W->acc;
    mpn_copyi(tab, base, k);
    if (count > 1) {
        mmul(C, W->sq, tab, tab);
        for (int j = 1; j < count; j++)
            mmul(C, tab + j * k, tab + (j - 1) * k, W->sq);
    }
    int started = 0;
    while (bit >= 0) {
        if (!mpz_tstbit(e, bit)) {
            mmul(C, acc, acc, acc);
            --bit;
            continue;
        }
        long lo = bit - w + 1;
        if (lo < 0)
            lo = 0;
        while (!mpz_tstbit(e, lo))
            ++lo;
        unsigned digit = 0;
        for (long j = bit; j >= lo; --j)
            digit = 2 * digit + (unsigned)mpz_tstbit(e, j);
        limb *b = tab + ((digit - 1) / 2) * k;
        if (started) {
            for (long j = bit; j >= lo; --j)
                mmul(C, acc, acc, acc);
            mmul(C, acc, acc, b);
        } else {
            mpn_copyi(acc, b, k);
            started = 1;
        }
        bit = lo - 1;
    }
    mpn_copyi(out, acc, k);
}

static void r_pow_u64(ctx_t *C, elt *r, const elt *x, uint64_t e, elt *tmp)
{
    if (e == 0) {
        r_set_one(C, r);
        return;
    }
    r_copy(C, tmp, x);
    int top = 63 - __builtin_clzll(e);
    r_copy(C, r, tmp);
    for (int i = top - 1; i >= 0; i--) {
        r_sqr(C, r, r);
        if ((e >> i) & 1)
            r_mul(C, r, r, tmp);
    }
}

/* r = x^e for a short multi-precision exponent, binary; r != x */
static void r_pow_bin(ctx_t *C, elt *r, const elt *x, const mpz_t e)
{
    if (mpz_sgn(e) == 0) {
        r_set_one(C, r);
        return;
    }
    r_copy(C, r, x);
    for (long i = (long)mpz_sizeinbase(e, 2) - 2; i >= 0; i--) {
        r_sqr(C, r, r);
        if (mpz_tstbit(e, i))
            r_mul(C, r, r, x);
    }
}

/* r = a * (t + X) = (t a0 + c a1) + (a0 + t a1) X for a word t >= 1; r may equal a */
static void r_mul_fixed(ctx_t *C, elt *r, const elt *a, limb t, limb *s1, limb *s2)
{
    mp_size_t k = C->k;
    if (t == 1) {
        mpn_copyi(s1, a->e0, k);
        mpn_copyi(s2, a->e1, k);
    } else {
        mod_mul_small(C, s1, a->e0, t);
        mod_mul_small(C, s2, a->e1, t);
    }
    /* c a1 */
    if (C->c == -1) {
        mod_sub(C, s1, s1, a->e1);
    } else if (C->c == 2) {
        mod_dbl(C, C->x3, a->e1);
        mod_add(C, s1, s1, C->x3);
    } else {
        mod_mul_small(C, C->x3, a->e1, (limb)C->c);
        mod_add(C, s1, s1, C->x3);
    }
    mod_add(C, s2, s2, a->e0);
    mpn_copyi(r->e0, s1, k);
    mpn_copyi(r->e1, s2, k);
}

/* r = (t + X)^e by squarings and products with the fixed element; e >= 0 */
static void r_pow_fixed(ctx_t *C, elt *r, limb t, const mpz_t e, limb *s1, limb *s2)
{
    mp_size_t k = C->k;
    if (mpz_sgn(e) == 0) {
        r_set_one(C, r);
        return;
    }
    /* r = t + X in R-form */
    mpn_copyi(r->e0, C->one, k);
    if (t != 1)
        mod_mul_small(C, r->e0, r->e0, t);
    mpn_copyi(r->e1, C->one, k);
    for (long i = (long)mpz_sizeinbase(e, 2) - 2; i >= 0; i--) {
        r_sqr(C, r, r);
        if (mpz_tstbit(e, i))
            r_mul_fixed(C, r, r, t, s1, s2);
    }
}

/* ---- the torus power of the fixed element by a ladder on traces

   z0 = t + X, d = t^2 - c = Norm(z0), h = t^2 + c, u = conj(z0)/z0 = (h - 2tX)/d.
   V_i = u^i + u^-i satisfies V_1 = P = 2h/d and
       V_2i = V_i^2 - 2,   V_(2i+1) = V_i V_(i+1) - P,   V_(2i+2) = V_(i+1)^2 - 2,
   so the pair (V_i, V_(i+1)) is carried through the bits of the exponent with one square
   and one product per bit (the chain in R costs two products per bit).  At the end
   u^e = V_e/2 + ((h V_e - d V_(e+1))/(4ct)) X.  P is a ratio of two words and 4ct is a
   word: the two divisions are exact divisions of a residue by a word.  All identities
   hold in R for every n for which d and 4ct are units, so the result is u^e exactly, also
   for composite n.  (Codex's study odd-order/comparison/fable-a4/joint-ladder introduced
   a ladder for this power, with two squares and a word division per bit.) */

typedef struct {
    limb b, ninv; /* divisor and -1/n mod b */
} wdiv_t;

enum { LADDER_OK = 1, LADDER_UNUSABLE = 0, LADDER_NONUNIT = -1 };

static int wdiv_init(wdiv_t *v, const ctx_t *C, limb b)
{
    v->b = b;
    v->ninv = 0;
    if (b == 1)
        return LADDER_OK;
    if (b == 0 || b > UINT32_MAX)
        return LADDER_UNUSABLE;
    /* inverse of n modulo the word b by the extended Euclidean algorithm */
    int64_t r0 = (int64_t)b, r1 = (int64_t)mpn_mod_1(C->n, C->k, b), s0 = 0, s1 = 1;
    while (r1) {
        int64_t qq = r0 / r1, r2 = r0 - qq * r1, s2 = s0 - qq * s1;
        r0 = r1;
        r1 = r2;
        s0 = s1;
        s1 = s2;
    }
    if (r0 != 1)
        return LADDER_NONUNIT; /* gcd(n, b) > 1 */
    if (s0 < 0)
        s0 += (int64_t)b;
    v->ninv = b - (limb)s0; /* s0 = 1/n mod b lies in [1, b-1] */
    return LADDER_OK;
}

/* x <- x / b for a canonical residue x in R-form: (x + j n) / b with j = -x/n mod b */
static void wdiv_apply(ctx_t *C, limb *x, const wdiv_t *v)
{
    limb b = v->b;
    if (b == 1)
        return;
    if (b == 2) {
        mod_half(C, x, x);
        return;
    }
    limb j = mpn_mod_1(x, C->k, b) * v->ninv % b; /* both factors are below 2^32 */
    limb *t = C->sm;
    mpn_copyi(t, x, C->k);
    t[C->k] = mpn_addmul_1(t, C->n, C->k, j);
    mpn_divexact_1(t, t, C->k + 1, b);
    mpn_copyi(x, t, C->k);
}

/* out = x * w for a signed word w with |w| < 2^32; out may be x */
static void lscale(ctx_t *C, limb *out, const limb *x, long w)
{
    limb m = (limb)labs(w);
    if (m == 0)
        mpn_zero(out, C->k);
    else if (m == 1)
        mpn_copyi(out, x, C->k);
    else if (m == 2)
        mod_dbl(C, out, x);
    else
        mod_mul_small(C, out, x, m);
    if (w < 0)
        mod_neg(C, out, out);
}

/* out = (conj(z0)/z0)^e for z0 = t + X and e >= 1; work holds six residues.
   LADDER_NONUNIT: one of the two word divisors shares a factor with n. */
static int ladder_oriented(ctx_t *C, elt *out, limb t, const mpz_t e, limb *work)
{
    mp_size_t k = C->k;
    if (mpz_sgn(e) <= 0 || t == 0 || t > 4096 || C->c == 0 || labs(C->c) > 4096)
        return LADDER_UNUSABLE;
    long sq = (long)t * (long)t, d = sq - C->c, h = sq + C->c;
    if (d == 0)
        return LADDER_UNUSABLE;
    /* P = 2h/d = pp/qq in lowest terms, qq > 0 */
    limb g = (limb)labs(d), gb = 2 * (limb)labs(h);
    while (gb) {
        limb gr = g % gb;
        g = gb;
        gb = gr;
    }
    long pp = (2 * h) / (long)g, qq = d / (long)g;
    if (qq < 0) {
        qq = -qq;
        pp = -pp;
    }
    long od = 4 * C->c * (long)t;
    wdiv_t den, ori;
    int st;
    if ((st = wdiv_init(&den, C, (limb)qq)) != LADDER_OK || (st = wdiv_init(&ori, C, (limb)labs(od))) != LADDER_OK)
        return st;
    limb *x = work, *y = x + k, *p = y + k, *two = p + k, *s1 = two + k, *s2 = s1 + k;
    mod_dbl(C, two, C->one);
    lscale(C, p, C->one, pp); /* P */
    wdiv_apply(C, p, &den);
    mpn_copyi(x, p, k);       /* V_1 */
    mmul(C, y, p, p);         /* V_2 = P^2 - 2 */
    mod_sub(C, y, y, two);
    for (mp_bitcnt_t i = mpz_sizeinbase(e, 2) - 1; i; --i) {
        if (mpz_tstbit(e, i - 1)) {
            /* (V_i, V_i+1) -> (V_2i+1, V_2i+2) */
            mmul(C, x, x, y);
            mod_sub(C, x, x, p);
            mmul(C, y, y, y);
            mod_sub(C, y, y, two);
        } else {
            /* (V_i, V_i+1) -> (V_2i, V_2i+1) */
            mmul(C, y, x, y);
            mod_sub(C, y, y, p);
            mmul(C, x, x, x);
            mod_sub(C, x, x, two);
        }
    }
    mod_half(C, out->e0, x);
    lscale(C, s1, x, h);
    lscale(C, s2, y, d);
    mod_sub(C, out->e1, s1, s2);
    wdiv_apply(C, out->e1, &ori);
    if (od < 0)
        mod_neg(C, out->e1, out->e1);
    return LADDER_OK;
}

static inline elt elt_view(limb *base, mp_size_t k, size_t j)
{
    elt z;
    z.e0 = base + 2 * (size_t)k * j;
    z.e1 = z.e0 + k;
    return z;
}

/* ================================================================== anchors */

#define A4_MAX_ANCHOR 48
#define A4_LINEAR_MAX 48 /* up to this prime: plain table of all q powers */
#define A4_MAX_ROUNDS 40
#define A4_MAX_RING 12

typedef struct {
    uint32_t q;
    int v;      /* order exponent of the root g: q^v exactly divides n-1 (scalar) or n+1
                   (torus), or less for an anchor of partial order (then gap > 0) */
    int kap;    /* tested level, 1..v */
    uint64_t Q; /* q^kap */
    int gap;       /* valuation of n-1 (n+1) at q minus v; 0 for a full anchor */
    uint64_t projection; /* the power of q by which the projection of a witness is separated:
                            q^kap for a full anchor, the full power q^(v+gap) for a partial one */
    int src;    /* index of the component in the fixed chain */
    int use;
    /* scalar: residues; torus: ring elements (2 residues each) */
    limb *h;     /* exact order q^kap at every prime of n */
    limb *hinv;  /* kap entries: (h^-1)^(q^i) */
    uint32_t T;  /* baby steps */
    limb *baby;  /* h1^j, h1 = h^(q^(kap-1)) */
    limb *giant; /* h1^(-T) */
    uint32_t *slot;
    uint32_t mask;
} anchor_t;

typedef struct projection_step {
    int dst;
    mpz_t times;
    struct projection_step *next;
} projection_step_t;

typedef struct {
    mpz_t row[2][2];
    projection_step_t *steps;
    int shared, from_plus;
} projection_plan_t;

typedef struct {
    projection_plan_t *projection;
    mpz_t n, nm1, np1, dm, dp, em, ep, D, E, Es, t1, t2, t3;
    ctx_t C;
    long c;
    uint32_t a;
    limb tfix;          /* fixed ring element t + X */
    int bits;
    int ns, nt;         /* anchors in use on each side */
    anchor_t sa[A4_MAX_ANCHOR], ta[A4_MAX_ANCHOR];
    int ring_rounds, scalar_rounds;
    long exponent;
    int joint_two, gaussian_order, merged_eighth;
    limb *merge_norm;
    unsigned gaussian_digit;
    limb *fixed_half, *joint_inverse;
    mpz_t joint_odd, joint_odd_half;
    unsigned learn_now;
    limb *learn_root;
    limb *lift;         /* two quadratic elements, disjoint from membership scratch */
    size_t slot_cap;
    limb *pool;         /* all residues */
    size_t pool_used, pool_cap;
    uint32_t *slots;
    spow_t W;
    limb *s1, *s2, *s3, *s4, *s5, *s6, *comp;
    elt z, v, A, B, U, r1, r2, r3, tab[128];
    limb *tcomp;
    unsigned long dlp_steps;
    int chain;
    int ladder;         /* the torus chain was the trace ladder */
    char sa_str[1024], ta_str[1024];
} a4_t;

enum { A4_COMPOSITE = 0, A4_PRIME = 1, A4_PROBABLE = 2, A4_FALLBACK = 3, A4_TOO_LARGE = 4, A4_COUNTED = 5, A4_SKIPPED = 6 };
#define A4_MAX_BITS ((size_t)1 << 26) /* larger inputs are refused: bit counts are kept in int */

static limb *pool_get(a4_t *S, size_t residues)
{
    size_t n = residues * (size_t)S->C.k;
    if (S->pool_used + n > S->pool_cap)
        die("pool exhausted");
    limb *p = S->pool + S->pool_used;
    S->pool_used += n;
    return p;
}

static inline uint32_t hash_limb(limb x, uint32_t mask)
{
    return (uint32_t)((x * 0x9E3779B97F4A7C15ULL) >> 32) & mask;
}

/* ---- scalar side ---- */

static long s_digit(a4_t *S, anchor_t *A, const limb *e)
{
    ctx_t *C = &S->C;
    mp_size_t k = C->k;
    if (A->q <= A4_LINEAR_MAX) {
        for (uint32_t j = 0; j < A->q; j++)
            if (mpn_cmp(A->baby + (size_t)j * k, e, k) == 0)
                return (long)j;
        return -1;
    }
    limb *y = S->s3;
    mpn_copyi(y, e, k);
    uint64_t steps = (A->q + (uint64_t)A->T - 1) / A->T;
    for (uint64_t i = 0; i <= steps; i++) {
        uint32_t pos = hash_limb(y[0], A->mask);
        while (A->slot[pos]) {
            uint32_t j = A->slot[pos] - 1;
            if (mpn_cmp(A->baby + (size_t)j * k, y, k) == 0)
                return (long)(i * A->T + j);
            pos = (pos + 1) & A->mask;
        }
        mmul(C, y, y, A->giant);
        S->dlp_steps++;
    }
    return -1;
}

/* t in <h>?  With primitive != 0 additionally t must generate <h> up to the first
   level, i.e. the lowest digit is nonzero (used for q = 2 in ring rounds). */
static bool s_member(a4_t *S, anchor_t *A, const limb *t, int primitive)
{
    ctx_t *C = &S->C;
    mp_size_t k = C->k;
    limb *cur = S->s1, *e = S->s2;
    mpn_copyi(cur, t, k);
    for (int i = 0; i < A->kap; i++) {
        mpn_copyi(e, cur, k);
        for (int j = 0; j < A->kap - 1 - i; j++)
            m_pow_u64(C, e, e, A->q, S->s4);
        long c = s_digit(S, A, e);
        if (c < 0)
            return false;
        if (i == 0 && primitive && c == 0)
            return false;
        if (i + 1 == A->kap)
            return true;
        if (c) {
            m_pow_u64(C, e, A->hinv + (size_t)i * k, (uint64_t)c, S->s4);
            mmul(C, cur, cur, e);
        }
    }
    return mpn_cmp(cur, C->one, k) == 0;
}

/* out[i] = base^(prod_{j != i} e_j) for i in [lo, hi) */
static void s_components(a4_t *S, const uint64_t *e, limb *out, int lo, int hi, const limb *base, limb *scratch)
{
    ctx_t *C = &S->C;
    mp_size_t k = C->k;
    if (hi - lo == 1) {
        mpn_copyi(out + (size_t)lo * k, base, k);
        return;
    }
    int mid = (lo + hi) / 2;
    limb *left = scratch, *right = scratch + k;
    mpn_copyi(left, base, k);
    for (int j = mid; j < hi; j++)
        m_pow_u64(C, left, left, e[j], S->s4);
    mpn_copyi(right, base, k);
    for (int j = lo; j < mid; j++)
        m_pow_u64(C, right, right, e[j], S->s4);
    s_components(S, e, out, lo, mid, left, scratch + 2 * k);
    s_components(S, e, out, mid, hi, right, scratch + 2 * k);
}

/* The first component always belongs to 2. Its last nontrivial power must be -1. */
static bool passes_euler(a4_t *S, const limb *component, int valuation, limb *work)
{
    ctx_t *C = &S->C;
    mpn_copyi(work, component, C->k);
    for (int i = 1; i < valuation; ++i)
        mmul(C, work, work, work);
    return mpn_cmp(work, C->mone, C->k) == 0;
}

/* Same component tree as s_components on [0,hi). Postpone each right sibling
   until the leftmost leaf has passed the mandatory Euler equality. */
static bool fixed_components(a4_t *S, const uint64_t *orders, limb *out, int hi,
                             const limb *base, limb *scratch, int valuation, limb *work)
{
    ctx_t *C = &S->C;
    mp_size_t k = C->k;
    if (hi == 1) {
        mpn_copyi(out, base, k);
        return passes_euler(S, base, valuation, work);
    }
    int mid = hi / 2;
    limb *left = scratch, *right = scratch + k;
    mpn_copyi(left, base, k);
    for (int j = mid; j < hi; ++j)
        m_pow_u64(C, left, left, orders[j], S->s4);
    if (!fixed_components(S, orders, out, mid, left, scratch + 2*k, valuation, work))
        return false;
    mpn_copyi(right, base, k);
    for (int j = 0; j < mid; ++j)
        m_pow_u64(C, right, right, orders[j], S->s4);
    s_components(S, orders, out, mid, hi, right, scratch + 2*k);
    return true;
}

/* Y = b^((n-1)/em), em = product of the projections: the condition of every scalar anchor
   (each implies b^(n-1) = 1) */
static bool lifted_scalar(a4_t *, anchor_t *, const limb *, int);

static bool scalar_membership(a4_t *S, const limb *Y, int primitive2)
{
    if (!S->ns)
        return true;
    uint64_t e[A4_MAX_ANCHOR];
    for (int i = 0; i < S->ns; i++)
        e[i] = S->sa[i].projection;
    s_components(S, e, S->comp, 0, S->ns, Y, S->s5);
    for (int i = 0; i < S->ns; i++)
        if (!lifted_scalar(S, &S->sa[i], S->comp + (size_t)i * S->C.k, primitive2 && S->sa[i].q == 2))
            return false;
    return true;
}

/* ---- torus side (ring elements of norm one) ---- */

static long t_digit(a4_t *S, anchor_t *A, const elt *e)
{
    ctx_t *C = &S->C;
    mp_size_t k = C->k;
    if (A->q <= A4_LINEAR_MAX) {
        for (uint32_t j = 0; j < A->q; j++)
            if (mpn_cmp(A->baby + 2 * (size_t)j * k, e->e0, 2 * k) == 0)
                return (long)j;
        return -1;
    }
    elt y = S->r3, g = elt_view(A->giant, k, 0);
    r_copy(C, &y, e);
    uint64_t steps = (A->q + (uint64_t)A->T - 1) / A->T;
    for (uint64_t i = 0; i <= steps; i++) {
        uint32_t pos = hash_limb(y.e0[0] ^ (y.e1[0] << 1), A->mask);
        while (A->slot[pos]) {
            uint32_t j = A->slot[pos] - 1;
            if (mpn_cmp(A->baby + 2 * (size_t)j * k, y.e0, 2 * k) == 0)
                return (long)(i * A->T + j);
            pos = (pos + 1) & A->mask;
        }
        r_mul(C, &y, &y, &g);
        S->dlp_steps += 3;
    }
    return -1;
}

static bool t_member(a4_t *S, anchor_t *A, const elt *t, int primitive)
{
    ctx_t *C = &S->C;
    mp_size_t k = C->k;
    elt cur = S->r1, e = S->r2;
    r_copy(C, &cur, t);
    for (int i = 0; i < A->kap; i++) {
        r_copy(C, &e, &cur);
        for (int j = 0; j < A->kap - 1 - i; j++)
            r_pow_u64(C, &e, &e, A->q, &S->r3);
        long c = t_digit(S, A, &e);
        if (c < 0)
            return false;
        if (i == 0 && primitive && c == 0)
            return false;
        if (i + 1 == A->kap)
            return true;
        if (c) {
            elt hi = elt_view(A->hinv, k, (size_t)i);
            r_pow_u64(C, &e, &hi, (uint64_t)c, &S->r3);
            r_mul(C, &cur, &cur, &e);
        }
    }
    return mpn_cmp(cur.e0, C->one, k) == 0 && mpn_zero_p(cur.e1, k);
}

/* y is the q-primary projection before truncating to the fixed root order Q.
   At positive excess height test a primitive power of the fixed root. */
static bool lifted_scalar(a4_t *S, anchor_t *A, const limb *y, int primitive)
{
    if (A->gap == 0)
        return s_member(S, A, y, primitive);
    ctx_t *C = &S->C;
    limb *top = S->lift, *adjusted = top + C->k;
    m_pow_u64(C, top, y, A->Q, S->s4);
    mpn_copyi(adjusted, y, C->k);
    int height = 0;
    while (mpn_cmp(top, C->one, C->k) != 0) {
        if (height == A->gap)
            return false;
        m_pow_u64(C, top, top, A->q, S->s4);
        m_pow_u64(C, adjusted, adjusted, A->q, S->s4);
        height++;
    }
    return s_member(S, A, adjusted, primitive || height > 0);
}

static bool torus_identity(ctx_t *C, const elt *z)
{
    return mpn_cmp(z->e0, C->one, C->k) == 0 && mpn_zero_p(z->e1, C->k);
}

static bool lifted_torus(a4_t *S, anchor_t *A, const elt *y, int primitive)
{
    if (A->gap == 0)
        return t_member(S, A, y, primitive);
    ctx_t *C = &S->C;
    elt top = elt_view(S->lift, C->k, 0);
    elt adjusted = elt_view(S->lift, C->k, 1);
    r_pow_u64(C, &top, y, A->Q, &S->r3);
    r_copy(C, &adjusted, y);
    int height = 0;
    while (!torus_identity(C, &top)) {
        if (height == A->gap)
            return false;
        r_pow_u64(C, &top, &top, A->q, &S->r3);
        r_pow_u64(C, &adjusted, &adjusted, A->q, &S->r3);
        height++;
    }
    return t_member(S, A, &adjusted, primitive || height > 0);
}

static void t_components(a4_t *S, const uint64_t *e, limb *out, int lo, int hi, const elt *base, limb *scratch)
{
    ctx_t *C = &S->C;
    mp_size_t k = C->k;
    if (hi - lo == 1) {
        elt o = elt_view(out, k, (size_t)lo);
        r_copy(C, &o, base);
        return;
    }
    int mid = (lo + hi) / 2;
    elt left = elt_view(scratch, k, 0), right = elt_view(scratch, k, 1), tmp = elt_view(scratch, k, 2);
    r_copy(C, &left, base);
    for (int j = mid; j < hi; j++)
        r_pow_u64(C, &left, &left, e[j], &tmp);
    r_copy(C, &right, base);
    for (int j = lo; j < mid; j++)
        r_pow_u64(C, &right, &right, e[j], &tmp);
    t_components(S, e, out, lo, mid, &left, scratch + 6 * k);
    t_components(S, e, out, mid, hi, &right, scratch + 6 * k);
}

/* ================================================================== certified exponent */

/* Damgard-Frandsen Lemma 36 for odd non-square n and (c/n) = -1:
   F = |H|/|R^*| <= 2^two * n^(-num/den) when n has Om prime factors counted with
   multiplicity, om of them distinct. */
static const struct {
    int Om, om, two, num, den;
} DF_ROW[] = {
    {2, 2, 1, 2, 3}, {3, 1, 0, 4, 3}, {3, 2, 0, 2, 3}, {3, 3, 1, 2, 5},
    {4, 2, 1, 10, 9}, {4, 3, 1, 2, 3}, {4, 4, 1, 2, 15},
};

static long ilog2z(const mpz_t x)
{
    return (long)mpz_sizeinbase(x, 2) - 1;
}

/* Lower bound e with Pr[accept composite] <= 2^-e for R ring rounds with credited order
   D and r scalar rounds with tested order d (n >= 2^(bits-1); all roundings downwards):
     ring round    <= F * D^(1-omega), and <= D^(1-Omega)
     scalar round  <= d^(1-Omega)
*/
static long certified_exponent(int bits, const mpz_t D, int R, const mpz_t d, int r)
{
    mpz_t x, y;
    mpz_init(x);
    mpz_init(y);
    long best = -1;
    for (size_t i = 0; i < sizeof(DF_ROW) / sizeof(DF_ROW[0]); i++) {
        int Om = DF_ROW[i].Om, om = DF_ROW[i].om;
        mpz_pow_ui(x, D, (unsigned long)(R * (om - 1)));
        mpz_pow_ui(y, d, (unsigned long)(r * (Om - 1)));
        mpz_mul(x, x, y);
        long df = (long)(((long)DF_ROW[i].num * (bits - 1)) / DF_ROW[i].den) - DF_ROW[i].two;
        if (df < 0)
            df = 0;
        long e = R * df + ilog2z(x);
        if (best < 0 || e < best)
            best = e;
    }
    mpz_pow_ui(x, D, (unsigned long)(4 * R));
    mpz_pow_ui(y, d, (unsigned long)(4 * r));
    mpz_mul(x, x, y);
    long e5 = ilog2z(x);
    if (e5 < best)
        best = e5;
    mpz_clear(x);
    mpz_clear(y);
    return best;
}

/* cost model of the planner, in Miller-Rabin rounds */
#define COST_RING 2.65        /* ring round, scalar anchors only */
#define COST_RING_JOINT 3.0   /* ring round with anchors on both sides */
#define COST_SCALAR 1.0
#define COST_FIXED_SCALAR 0.84
#define COST_FIXED_RING 2.15  /* one ring chain with the fixed element, both sides */
#define COST_TORUS_CHAIN 2.15 /* separate chain in R for the torus side */
#define COST_TORUS_LADDER 1.85 /* the same power by the trace ladder: one square and one product per bit */

/* the same quantity in floating point, for the search only (lD, ld = log2 of D, d) */
static double approx_exponent(int bits, double lD, int R, double ld, int r)
{
    double best = -1;
    for (size_t i = 0; i < sizeof(DF_ROW) / sizeof(DF_ROW[0]); i++) {
        long df = (long)(((long)DF_ROW[i].num * (bits - 1)) / DF_ROW[i].den) - DF_ROW[i].two;
        if (df < 0)
            df = 0;
        double e = R * (double)df + R * (DF_ROW[i].om - 1) * lD + r * (DF_ROW[i].Om - 1) * ld;
        if (best < 0 || e < best)
            best = e;
    }
    double e5 = 4.0 * R * lD + 4.0 * r * ld;
    return e5 < best ? e5 : best;
}

static double log2z(const mpz_t x)
{
    long e;
    double m = mpz_get_d_2exp(&e, x);
    return (double)e + log2(m);
}

/* least-cost (R, r) whose certified exponent is at least k; the search runs in floating
   point and the result is confirmed with the exact integer bound.  Returns the cost, or
   a huge value with R = -1 when no plan within the limits exists. */
static double best_plan(int bits, const mpz_t D, const mpz_t d, int k_target, double cost_ring, int *Rout, int *rout)
{
    double lD = log2z(D), ld = log2z(d);
    double best = 1e30;
    *Rout = *rout = -1;
    for (int R = 1; R <= A4_MAX_RING; R++) {
        if (cost_ring * R >= best)
            break;
        for (int r = 0; r <= A4_MAX_ROUNDS; r++) {
            double cost = cost_ring * R + COST_SCALAR * r;
            if (cost >= best)
                break;
            if (approx_exponent(bits, lD, R, ld, r) >= k_target - 1e-6 &&
                certified_exponent(bits, D, R, d, r) >= k_target) {
                best = cost;
                *Rout = R;
                *rout = r;
                break;
            }
            if (ld < 0.5)
                break; /* scalar rounds give nothing */
        }
    }
    return best;
}

/* ================================================================== parameters */

static uint32_t anchor_bound(int bits)
{
    double b = (double)bits * bits / 48.0;
    if (b < 2048)
        b = 2048;
    if (b > 1048576)
        b = 1048576;
    return (uint32_t)b;
}

static uint32_t a4_bound_override = 0;
static int a4_verbose = 0;
static int a4_no_trial = 0; /* tests only: keep going when a small prime divides n */
static int a4_mode = 0;     /* 0 automatic, 1 scalar side only, 2 always both sides */
static int a4_no_sqft3 = 0; /* experiments: never hand over to SQFT3 */
static int a4_prime_first = 0; /* -P: the ring chain may come first, as in version 1 */
static int a4_counting = 0;    /* count N: enumerate every witness instead of sampling */
static uint32_t a4_force_a = 0, a4_force_t = 0; /* experiments: fixed base, fixed ring element */
static int a4_count_all = 0;   /* count: every admissible base instead of the least one */
static int a4_no_fallback = 0; /* experiments: keep the anchored rounds whatever they cost */
static int a4_force_dyadic = 0; /* experiments: double the 2-part whenever it is admissible */
static int a4_probe = 0;       /* count: print the plan only, enumerate nothing */
static unsigned long a4_base_limit = 4095; /* count --all-bases: largest base */
static int a4_no_lift = 0, a4_no_dyadic = 0, a4_no_learn = 0, a4_no_ladder = 0; /* experiments */

/* tested level: q^kap <= 2^20 (2^16 for q = 2), at least 1 */
static int tested_level(uint32_t q, int v, uint64_t *Qout)
{
    uint64_t Q = q, cap = q == 2 ? (1u << 16) : (1u << 20);
    int kk = 1;
    while (kk < v && Q * q <= cap) {
        Q *= q;
        kk++;
    }
    *Qout = Q;
    return kk;
}

/* ================================================================== Miller-Rabin */

/* `rounds` uniform bases in [1, n-1]; error at most 4^-rounds on every odd composite */
static int mr_rounds(const mpz_t n, int rounds, unsigned long *cm, unsigned long *cs, unsigned long *cr)
{
    ctx_t C;
    ctx_init(&C, n, -1);
    mp_size_t k = C.k;
    limb *buf = xmalloc(sizeof(limb) * (size_t)(132 * k));
    spow_t W = {buf, buf + 128 * k, buf + 129 * k};
    limb *x = buf + 130 * k, *b = buf + 131 * k;
    mpz_t m;
    mpz_init(m);
    mpz_sub_ui(m, n, 1);
    unsigned long s = mpz_scan1(m, 0);
    mpz_fdiv_q_2exp(m, m, s);
    int ok = 1;
    for (int i = 0; i < rounds && ok; i++) {
        a4_uniform(&C, x, 1);
        to_form(&C, b, x);
        m_pow_window(&C, &W, x, b, m);
        if (mpn_cmp(x, C.one, k) == 0 || mpn_cmp(x, C.mone, k) == 0)
            continue;
        ok = 0;
        for (unsigned long j = 1; j < s; j++) {
            mmul(&C, x, x, x);
            if (mpn_cmp(x, C.mone, k) == 0) {
                ok = 1;
                break;
            }
            if (mpn_cmp(x, C.one, k) == 0)
                break;
        }
    }
    if (cm) {
        *cm = C.cnt_mul;
        *cs = C.cnt_sqr;
        *cr = C.cnt_redc;
    }
    mpz_clear(m);
    free(buf);
    ctx_clear(&C);
    return ok;
}

/* ================================================================== SQFT3 fallback */

/* Rounds of SQFT3 needed for 2^-k: Seysen, Proposition 20, gives 16 / 331776^t. */
static int sqft3_rounds(int k_target)
{
    return (int)ceil((k_target + 4) / log2(331776.0) - 1e-12);
}

/* estimated cost of that test in Miller-Rabin rounds (start + t rounds) */
static double sqft3_cost(int bits, int k_target)
{
    return 0.9 + sqft3_rounds(k_target) * (2.45 + 300.0 / bits);
}

/* The reference SQFT3 decision (same start, same rounds, linked cubic state) with the
   samples drawn from the OS generator.  n odd > 200.  Returns 1 = passes, 0 = composite. */
static int sqft3_from_fixed(const mpz_t n, int t, unsigned long *cm, unsigned long *cs, unsigned long *cr,
                            const limb *saved_alpha, long saved_c, int learn, int *used)
{
    if (learn<0 || learn>5)
        die("unknown Frobenius startup mode");
    if (learn==3 || learn==4 || learn==5) {
        if ((t!=8 && t!=15) || mpz_sgn(n)<=0 || mpz_even_p(n) ||
            mpz_sizeinbase(n,2)<512 || mpz_fdiv_ui(n,15)!=14 ||
            mpz_fdiv_ui(n,9)==8 || mpz_fdiv_ui(n,25)==24 ||
            (learn>=4 && mpz_fdiv_ui(n,120)!=59) || (learn==5 && t!=8))
            die("unsupported adaptive fifth schedule or modulus");
    }
    for (unsigned j = 0; j < sizeof(PRIMES200) / sizeof(PRIMES200[0]); j++)
        if (mpz_divisible_ui_p(n, PRIMES200[j]))
            return 0;
    long c;
    limb r8 = mpz_getlimbn(n, 0) & 7;
    if (learn == 4 || learn == 5) {
        c=-1;
    } else if (learn >= 2) {
        c = -3;
    } else if ((r8 & 3) == 3) {
        c = -1;
    } else if (r8 == 5) {
        c = 2;
    } else {
        if (mpz_perfect_square_p(n))
            return 0;
        int why;
        c = choose_c(n, 0, NULL, &why);
        if (!c)
            return 0;
    }
    ctx_t C;
    ctx_init(&C, n, c);
    mp_size_t k = C.k;
    elt eps, st, out, z;
    elt_alloc(&C, &eps);
    elt_alloc(&C, &st);
    elt_alloc(&C, &out);
    elt_alloc(&C, &z);
    limb *alpha = xmalloc(sizeof(limb) * 4 * (size_t)k), *p0 = alpha + k, *p1 = alpha + 2 * k, *nm = alpha + 3 * k;
    mpz_t tz;
    mpz_init(tz);
    int reached=0;
    int res = 0;
    if (learn == 4 || learn == 5) {
        if (learn == 5) {
            mpz_sub_ui(tz,n,3);
            mpz_fdiv_q_2exp(tz,tz,2);
            small_base_pow(&C,alpha,2,tz);
            mmul(&C,C.x1,alpha,alpha);
            mod_dbl(&C,C.x1,C.x1);
            if (!limbs_eq(&C,C.x1,C.mone)) {
                res=C_MR2;
            } else {
                mpn_copyi(eps.e0,alpha,k);
                mpn_copyi(eps.e1,alpha,k);
            }
        }
        if (!res) {
            mpz_add_ui(tz,n,1);
            mpz_fdiv_q_2exp(tz,tz,2);
            small_base_pow(&C,alpha,3,tz);
        }
        if (!res) {
            mmul(&C,C.x1,alpha,alpha);
            mod_mul_small(&C,C.x2,C.one,3);
            if (!limbs_eq(&C,C.x1,C.x2)) res=C_MR2;
            saved_alpha=alpha;
        }
        if (learn != 5) r_set_one(&C,&eps);
    } else if (learn) {
        r_set_one(&C,&eps); /* First witness authenticates the eighth root. */
    } else if (!saved_alpha || c != saved_c) {
        res = mr2_run(&C, alpha, &eps);
    } else {
        /* The fixed chain supplied the exact power in mr2_run. Check its endpoint
           again and construct the same oriented eighth root for the first round. */
        mpn_copyi(alpha, saved_alpha, k);
        mmul(&C, C.x1, alpha, alpha);
        if (r8 == 3) {
            mod_dbl(&C, C.x1, C.x1);
            if (!limbs_eq(&C, C.x1, C.one) && !limbs_eq(&C, C.x1, C.mone))
                res = C_MR2;
            mpn_copyi(eps.e0, alpha, k);
            mpn_copyi(eps.e1, alpha, k);
        } else if (r8 == 5) {
            if (!limbs_eq(&C, C.x1, C.mone))
                res = C_MR2;
            mpn_zero(eps.e0, k);
            mod_add(&C, C.x1, C.one, alpha);
            mod_half(&C, eps.e1, C.x1);
        } else if (r8 == 1) {
            mmul(&C, C.x1, C.x1, C.x1);
            if (!limbs_eq(&C, C.x1, C.mone))
                res = C_MR2;
            mpn_copyi(eps.e0, alpha, k);
            mpn_zero(eps.e1, k);
        } else {
            die("unexpected residue in saved SQFT3 startup");
        }
    }
    if (!res) {
        round_t P;
        round_init(&C, &P, &eps);
        if (learn) {
            P.learn_eighth = learn==5 ? 0 : (learn==1 || learn==4) ? 1 : 2;
            if (learn==3 || learn==4 || learn==5) {
                fifth_begin(&C,&P);
                P.fifth_mode=1;
                mpz_fdiv_q_ui(P.fifth_E,P.s,40);
                P.fifth_rem=(int)mpz_fdiv_ui(P.s,40)/5;
            }
            mod_half(&C,st.e0,C.mone);
            mod_half(&C,st.e1,(learn == 1 || learn >= 4) ? saved_alpha : C.one);
        } else { r_set_one(&C, &st); }
        if (learn==5) t=7;
        for (int r = 0; r < t && !res; r++) {
            reached=r+1;
            for (;;) {
                a4_uniform(&C, p0, 0);
                a4_uniform(&C, p1, 0);
                if (mpn_zero_p(p0, k) && mpn_zero_p(p1, k))
                    continue;
                to_form(&C, z.e0, p0);
                to_form(&C, z.e1, p1);
                r_norm(&C, nm, &z);
                from_form(&C, p0, nm);
                mpz_from_limbs(tz, p0, k);
                int j = mpz_jacobi(tz, n);
                if (j == 0)
                    res = C_ZGCD;
                if (j <= 0)
                    break;
            }
            if (res)
                break;
            int i;
            int code = round_eval(&C, &P, &z, &st, 1, !learn && r + 1 < t, &out, &i, P.learn_eighth ? &eps : NULL);
            if (code == C_PASS && P.fifth_mode) {
                code=fifth_endpoint(&C,&P);
                if (r==0 && code==C_PASS && P.fifth_mode==2)
                    {
                        if (learn==5 && t==7) t=5;
                        else if (t==8) t=6;
                        else if (t==15) t=10;
                        else die("unsupported adaptive fifth continuation");
                    }
            }
            if (code != C_PASS)
                res = code;
            else if (!learn && r + 1 < t)
                r_copy(&C, &st, &out);
        }
        round_clear(&P);
    }
    if (cm) {
        *cm = C.cnt_mul;
        *cs = C.cnt_sqr;
        *cr = C.cnt_redc;
    }
    mpz_clear(tz);
    free(alpha);
    elt_free(&eps);
    elt_free(&st);
    elt_free(&out);
    elt_free(&z);
    ctx_clear(&C);
    if (used) *used=reached;
    return res == 0;
}

/* ================================================================== the decision */

static int sqft3_os(const mpz_t n, int t, unsigned long *cm, unsigned long *cs, unsigned long *cr)
{
    return sqft3_from_fixed(n, t, cm, cs, cr, NULL, 0, 0, NULL);
}

typedef struct {
    int verdict;
    long exponent;
    int ring_rounds, scalar_rounds, ns, nt, bits, gaussian3;
    uint32_t a;
    long c;
    char dm[512], dp[512];
    const char *why;
    int fallback;
    int chain;              /* fixed chain: 0 scalar, 1 ring (both sides), 2 scalar then torus */
    int ladder;             /* the torus chain of chain 2 was the trace ladder */
    int trunc;              /* listed primes whose power in n-1 or n+1 exceeds the cap of the tested level */
    unsigned long tfix;     /* fixed ring element t + X (0 if unused) */
    char D[1024];           /* ring credit */
    char sa[1024], ta[1024]; /* anchors in use as q^kappa lists, scalar and torus side */
    unsigned long mul, sqr, redc, dlp_steps;
} a4_result_t;

typedef struct {
    uint32_t q[A4_MAX_ANCHOR];
    int v[A4_MAX_ANCHOR];
    int n;
} hits_t;

/* Keep all ring rounds and their old credit. On a prime the norm has uniform
   odd q-coordinate despite conditioning on its quadratic character. */
static unsigned select_learning_axis(a4_t *S, const hits_t *axes, const int *used,
                                     int target, int rings, int scalars, int *new_count)
{
    if (!rings || !scalars || S->nt || S->ns >= A4_MAX_ANCHOR)
        return 0;
    unsigned best_q = 0, best_numer = 0;
    for (int i = 0; i < axes->n; i++) {
        unsigned q = axes->q[i];
        if (q == 2 || q > 47 || used[i] || axes->v[i] != 1)
            continue;
        mpz_mul_ui(S->t2, S->dm, q);
        int r = scalars;
        while (r && certified_exponent(S->bits, S->D, rings, S->t2, r-1) >= target)
            r--;
        unsigned numer = (unsigned)(scalars-r) * (q-1);
        /* Expected number of scalar rounds saved is numer/q. */
        if (numer && (!best_q || numer * best_q > best_numer * q)) {
            best_numer = numer;
            best_q = q;
            *new_count = r;
        }
    }
    return best_q;
}

/* The prefix and the configured ring predicate have already passed. */
static int learned_order(a4_t *S, unsigned q)
{
    ctx_t *C = &S->C;
    if (!mpn_cmp(S->learn_root, C->one, C->k))
        return 0;
    m_pow_u64(C, S->s1, S->learn_root, q, S->s4);
    if (mpn_cmp(S->s1, C->one, C->k))
        return -1;
    mod_sub(C, S->s1, S->learn_root, C->one);
    mpz_from_limbs(S->t2, S->s1, C->k);
    mpz_gcd(S->t2, S->t2, S->n);
    return mpz_cmp_ui(S->t2, 1) == 0 ? 1 : -1;
}

/* allocate and fill the membership tables of one anchor from its component g of exact
   order q^v.  ring = 0: residues; ring = 1: ring elements of norm one. */
static void anchor_build(a4_t *S, anchor_t *A, const limb *g, int ring, int uses, size_t *slot_used)
{
    ctx_t *C = &S->C;
    mp_size_t k = C->k;
    size_t w = ring ? 2 : 1;
    if (A->q <= A4_LINEAR_MAX) {
        A->T = A->q;
        A->mask = 0;
    } else {
        double steps = sqrt(0.5 * (double)A->q * uses * A->kap);
        A->T = (uint32_t)steps + 1;
        if (A->T > A->q)
            A->T = A->q;
        uint32_t sz = 4;
        while (sz < 2 * A->T)
            sz <<= 1;
        A->mask = sz - 1;
    }
    A->h = pool_get(S, w);
    A->hinv = pool_get(S, w * (size_t)A->kap);
    A->baby = pool_get(S, w * (size_t)A->T);
    A->giant = pool_get(S, w);
    if (!ring) {
        mpn_copyi(A->h, g, k);
        for (int e = 0; e < A->v - A->kap; e++)
            m_pow_u64(C, A->h, A->h, A->q, S->s4);
        if (A->kap > 1)
            m_pow_u64(C, A->hinv, A->h, A->Q - 1, S->s4);
        for (int e = 1; e + 1 < A->kap; e++)
            m_pow_u64(C, A->hinv + (size_t)e * k, A->hinv + (size_t)(e - 1) * k, A->q, S->s4);
        limb *h1 = S->s1;
        mpn_copyi(h1, A->h, k);
        for (int e = 0; e < A->kap - 1; e++)
            m_pow_u64(C, h1, h1, A->q, S->s4);
        mpn_copyi(A->baby, C->one, k);
        if (A->T > 1)
            mpn_copyi(A->baby + k, h1, k);
        for (uint32_t i = 2; i < A->T; i++)
            mmul(C, A->baby + (size_t)i * k, A->baby + (size_t)(i - 1) * k, h1);
        if (A->q > A4_LINEAR_MAX) {
            if (*slot_used + (size_t)A->mask + 1 > S->slot_cap)
                die("slot table exhausted");
            A->slot = S->slots + *slot_used;
            *slot_used += (size_t)A->mask + 1;
            for (uint32_t i = 0; i < A->T; i++) {
                uint32_t pos = hash_limb(A->baby[(size_t)i * k], A->mask);
                while (A->slot[pos])
                    pos = (pos + 1) & A->mask;
                A->slot[pos] = i + 1;
            }
            m_pow_u64(C, A->giant, h1, (uint64_t)A->q - A->T, S->s4);
        }
        return;
    }
    elt h = elt_view(A->h, k, 0), gg, h1 = S->r1, tmp = S->r3;
    gg.e0 = (limb *)g;
    gg.e1 = (limb *)g + k;
    r_copy(C, &h, &gg);
    for (int e = 0; e < A->v - A->kap; e++)
        r_pow_u64(C, &h, &h, A->q, &tmp);
    /* inverse of a norm-one element is its conjugate */
    elt hi0 = elt_view(A->hinv, k, 0);
    if (A->kap > 1)
        r_conj(C, &hi0, &h);
    for (int e = 1; e + 1 < A->kap; e++) {
        elt hi = elt_view(A->hinv, k, (size_t)e), hp = elt_view(A->hinv, k, (size_t)(e - 1));
        r_pow_u64(C, &hi, &hp, A->q, &tmp);
    }
    r_copy(C, &h1, &h);
    for (int e = 0; e < A->kap - 1; e++)
        r_pow_u64(C, &h1, &h1, A->q, &tmp);
    elt b0 = elt_view(A->baby, k, 0);
    r_set_one(C, &b0);
    if (A->T > 1) {
        elt b1 = elt_view(A->baby, k, 1);
        r_copy(C, &b1, &h1);
    }
    for (uint32_t i = 2; i < A->T; i++) {
        elt bi = elt_view(A->baby, k, i), bp = elt_view(A->baby, k, i - 1);
        r_mul(C, &bi, &bp, &h1);
    }
    if (A->q > A4_LINEAR_MAX) {
        if (*slot_used + (size_t)A->mask + 1 > S->slot_cap)
            die("slot table exhausted");
        A->slot = S->slots + *slot_used;
        *slot_used += (size_t)A->mask + 1;
        for (uint32_t i = 0; i < A->T; i++) {
            elt bi = elt_view(A->baby, k, i);
            uint32_t pos = hash_limb(bi.e0[0] ^ (bi.e1[0] << 1), A->mask);
            while (A->slot[pos])
                pos = (pos + 1) & A->mask;
            A->slot[pos] = i + 1;
        }
        elt gi = elt_view(A->giant, k, 0);
        r_pow_u64(C, &gi, &h1, (uint64_t)A->T, &tmp);
        r_conj(C, &gi, &gi);
    }
}

static const char *a4_why = "";

/* z uniform among the nonzero elements of R whose norm has Jacobi symbol -1.
   Returns 0, or 1 when a nonzero non-unit was met (n is composite). */
static int sample_negative(a4_t *S, elt *z)
{
    ctx_t *C = &S->C;
    mp_size_t k = C->k;
    for (;;) {
        limb *p0 = S->s1, *p1 = S->s2;
        a4_uniform(C, p0, 0);
        a4_uniform(C, p1, 0);
        if (mpn_zero_p(p0, k) && mpn_zero_p(p1, k))
            continue;
        to_form(C, z->e0, p0);
        to_form(C, z->e1, p1);
        r_norm(C, S->s3, z);
        from_form(C, S->s4, S->s3);
        mpz_from_limbs(S->t1, S->s4, k);
        int j = mpz_jacobi(S->t1, S->n);
        if (j == 0)
            return 1;
        if (j < 0)
            return 0;
    }
}

/* For N = 1 mod 4, c=a and X^2=a.  The original scalar 2-root is
   g=a^u (u odd); G=hX, h=a^((u-1)/2), satisfies G^2=g. */
static bool setup_joint_root(a4_t *S, const mpz_t F, int depth, const limb *g)
{
    ctx_t *C = &S->C;
    mpz_fdiv_q_2exp(S->t1, F, depth);
    mpz_fdiv_q_2exp(S->t2, S->t1, 1);
    m_pow_window(C, &S->W, S->s1, S->fixed_half, S->t1);
    if (mpz_sgn(S->t2))
        small_base_pow(C, S->s2, S->a, S->t2);
    else
        mpn_copyi(S->s2, C->one, C->k);
    mmul(C, S->s1, S->s1, S->s2);       /* scalar h */
    mmul(C, S->s2, S->s1, S->s1);
    mod_mul_small(C, S->s2, S->s2, S->a);
    if (mpn_cmp(S->s2, g, C->k))
        die("fixed dyadic root reconstruction failed");
    from_form(C, S->s4, S->s1);
    mpz_from_limbs(S->t1, S->s4, C->k);
    if (!mpz_invert(S->t1, S->t1, S->n))
        return false;
    limbs_from_mpz(S->s4, C->k, S->t1);
    to_form(C, S->joint_inverse, S->s4);
    mpz_fdiv_q_2exp(S->joint_odd, S->em, depth);
    mpz_fdiv_q_2exp(S->joint_odd_half, S->joint_odd, 1);
    return true;
}

/* Called only after Frobenius and the original full scalar gate pass.
   f=em/2^s, W=z^floor((N-1)/(2em)), B=z^((N-1)/2).
   z^((N^2-1)/2^(s+1)) = Norm(W)^f Norm(z)^((f-1)/2) B z. */
static bool joint_member(a4_t *S)
{
    ctx_t *C = &S->C;
    r_mul(C, &S->U, &S->B, &S->z);
    if (!mpn_zero_p(S->U.e0, C->k))
        return false;
    r_norm(C, S->s6, &S->v);
    m_pow_window(C, &S->W, S->s1, S->s6, S->joint_odd);
    r_norm(C, S->s6, &S->z);
    m_pow_window(C, &S->W, S->s2, S->s6, S->joint_odd_half);
    mmul(C, S->s1, S->s1, S->s2);
    mmul(C, S->s6, S->U.e1, S->s1);
    mmul(C, S->s6, S->s6, S->joint_inverse);
    /* Primitive powers of G are exactly G times the old scalar subgroup. */
    return s_member(S, &S->sa[0], S->s6, 0);
}

/* the ring round for the element in S->z (a unit whose norm has Jacobi symbol -1) */
/* S->E initially equals e=(N-1)/em, em=2f with f odd. */
static bool gaussian_setup(a4_t *S, const mpz_t fixed_product)
{
    ctx_t *C = &S->C;
    if (S->gaussian_order == 8) {
        /* b=2^((N+1)/4). fixed_half=2^floor((N-1)/(2F)). */
        mpz_fdiv_q_2exp(S->t1, fixed_product, 1);
        m_pow_window(C, &S->W, S->s1, S->fixed_half, S->t1);
        mpz_add_ui(S->t2, S->t1, 1);
        mpz_fdiv_q_2exp(S->t2, S->t2, 1);
        small_base_pow(C, S->s2, 2, S->t2);
        mmul(C, S->joint_inverse, S->s1, S->s2); /* b, in Montgomery form */
        mmul(C, S->s1, S->joint_inverse, S->joint_inverse);
        mod_dbl(C, S->s2, C->mone);
        if (!limbs_eq(C, S->s1, S->s2))
            return false;
    }
    unsigned step = S->gaussian_order / 2;
    S->gaussian_digit = mpz_fdiv_ui(S->E, step);
    mpz_fdiv_q_ui(S->E, S->E, step);
    mpz_fdiv_q_2exp(S->joint_odd, S->em, 1);
    mpz_mul_ui(S->joint_odd_half, S->joint_odd, S->gaussian_digit);
    mpz_fdiv_q_ui(S->joint_odd_half, S->joint_odd_half, step);
    return true;
}

static void gaussian_scalar_projection(a4_t *S)
{
    ctx_t *C = &S->C;
    r_sqr(C, &S->A, &S->v);
    if (S->gaussian_order == 8)
        r_sqr(C, &S->A, &S->A);
    /* Both Gaussian routes use an odd remainder, equal to 1 or 3. */
    if (S->gaussian_digit == 3 && mpz_sizeinbase(S->E, 2) < 2) {
        r_sqr(C, &S->r1, &S->z);
        r_mul(C, &S->A, &S->A, &S->r1);
        r_mul(C, &S->A, &S->A, &S->z);
    } else {
        r_mul(C, &S->A, &S->A, &S->tab[(S->gaussian_digit - 1) / 2]);
    }
}

static bool gaussian_oriented(ctx_t *C, const elt *value, const limb *scale, int order)
{
    /* Inputs are canonical Montgomery residues. The scratch is private to the context. */
    if (order == 4)
        return mpn_zero_p(value->e0, C->k)
            && (limbs_eq(C, value->e1, C->one) || limbs_eq(C, value->e1, C->mone));
    mod_neg(C, C->x3, value->e0);
    if (!limbs_eq(C, value->e0, value->e1) && !limbs_eq(C, C->x3, value->e1))
        return false;
    mmul(C, C->x3, value->e0, scale);
    return limbs_eq(C, C->x3, C->one) || limbs_eq(C, C->x3, C->mone);
}

static bool gaussian_member(a4_t *S)
{
    ctx_t *C = &S->C;
    /* W=z^floor(N/T); v and its odd-power table still refer to this draw. */
    r_pow_bin(C, &S->B, &S->v, S->joint_odd);
    r_pow_bin(C, &S->r1, &S->z, S->joint_odd_half);
    r_mul(C, &S->B, &S->B, &S->r1);
    r_norm(C, S->s6, &S->B);
    r_sqr(C, &S->U, &S->B);
    if (S->gaussian_order == 4) {
        r_sqr(C, &S->r1, &S->z);
        r_mul(C, &S->U, &S->U, &S->r1);
    } else {
        r_mul(C, &S->U, &S->U, &S->z);
    }
    r_scal(C, &S->U, S->s6, &S->U);
    return gaussian_oriented(C, &S->U, S->joint_inverse, S->gaussian_order);
}

/* B=z^((n+1)/ep), merge_norm=Norm(W), B=W^2 z, ep=4f with f odd. */
static bool merged_eighth_member(a4_t *S)
{
    ctx_t *C=&S->C;
    m_pow_window(C,&S->W,S->s1,S->merge_norm,S->joint_odd);
    r_norm(C,S->s6,&S->z);
    m_pow_window(C,&S->W,S->s2,S->s6,S->joint_odd_half);
    mmul(C,S->s6,S->s1,S->s2);
    r_pow_bin(C,&S->U,&S->B,S->joint_odd);
    r_scal(C,&S->r2,S->s6,&S->U);
    return gaussian_oriented(C,&S->r2,S->joint_inverse,8);
}

/* Full products for the binary ring power: two per ring square, three per multiply. */
static size_t projection_cost(const mpz_t e)
{
    if (!mpz_sgn(e)) return 0;
    return 2*(mpz_sizeinbase(e,2)-1) + 3*(mpz_popcount(e)-1);
}

static projection_plan_t *projection_plan(a4_t *S)
{
    projection_plan_t *P=xmalloc(sizeof(*P));
    P->steps=NULL;
    for (int i=0;i<2;++i)
        for (int j=0;j<2;++j) mpz_init(P->row[i][j]);
    mpz_set(P->row[0][0],S->ep);
    mpz_set(P->row[1][0],S->em);
    mpz_t rho,q,tmp;
    mpz_inits(rho,q,tmp,NULL);
    mpz_mul(tmp,S->em,S->ep);
    mpz_mod(rho,S->n,tmp);
    mpz_sub_ui(tmp,rho,1); mpz_divexact(P->row[0][1],tmp,S->em);
    mpz_add_ui(tmp,rho,1); mpz_divexact(P->row[1][1],tmp,S->ep);
    size_t old=6, cost=0;
    for (int i=0;i<2;++i)
        for (int j=0;j<2;++j) old+=projection_cost(P->row[i][j]);

    for (;;) {
        int dst;
        int cmp0=mpz_cmp(P->row[0][0],P->row[1][0]);
        int cmp1=mpz_cmp(P->row[0][1],P->row[1][1]);
        if (cmp0>=0 && cmp1>=0) dst=0;
        else if (cmp0<=0 && cmp1<=0) dst=1;
        else break;
        mpz_t *large=P->row[dst], *small=P->row[1-dst];
        int first=mpz_sgn(small[0]) ? 0 : 1;
        mpz_fdiv_q(q,large[first],small[first]);
        if (mpz_sgn(small[1-first])) {
            mpz_fdiv_q(tmp,large[1-first],small[1-first]);
            if (mpz_cmp(tmp,q)<0) mpz_set(q,tmp);
        }
        /* The determinant is two, so the smaller vector is nonzero and q>=1. */
        for (int j=0;j<2;++j) mpz_submul(large[j],small[j],q);
        projection_step_t *step=xmalloc(sizeof(*step));
        step->dst=dst;
        mpz_init_set(step->times,q);
        step->next=P->steps; P->steps=step;
        cost+=projection_cost(q)+3;
    }
    for (int i=0;i<2;++i) {
        if (mpz_sgn(P->row[i][0]) && mpz_sgn(P->row[i][1])) cost+=3;
        for (int j=0;j<2;++j) cost+=projection_cost(P->row[i][j]);
    }
    P->shared=cost<old;
    P->from_plus=projection_cost(S->ep)+2 < projection_cost(S->em)+3;
    mpz_clears(rho,q,tmp,NULL);
    return P;
}

static void projection_clear(projection_plan_t *P)
{
    if (!P) return;
    while (P->steps) {
        projection_step_t *s=P->steps;
        P->steps=s->next;
        mpz_clear(s->times); free(s);
    }
    for (int i=0;i<2;++i)
        for (int j=0;j<2;++j) mpz_clear(P->row[i][j]);
    free(P);
}

static void projection_pair(a4_t *S)
{
    ctx_t *C=&S->C;
    elt *out[2]={&S->A,&S->B};
    projection_plan_t *P=S->projection;
    for (int i=0;i<2;++i) {
        mpz_t *row=P->row[i];
        if (!mpz_sgn(row[0])) r_pow_bin(C,out[i],&S->z,row[1]);
        else if (!mpz_sgn(row[1])) r_pow_bin(C,out[i],&S->v,row[0]);
        else {
            r_pow_bin(C,out[i],&S->v,row[0]);
            r_pow_bin(C,&S->r1,&S->z,row[1]);
            r_mul(C,out[i],out[i],&S->r1);
        }
    }
    for (projection_step_t *step=P->steps;step;step=step->next) {
        int dst=step->dst;
        r_pow_bin(C,&S->r1,out[1-dst],step->times);
        r_mul(C,out[dst],out[dst],&S->r1);
    }
}

static bool ring_accept(a4_t *S)
{
    ctx_t *C = &S->C;
    mp_size_t k = C->k;
    /* table of odd powers and the long power v = z^E */
    round_t P;
    size_t ebits = mpz_sizeinbase(S->E, 2);
    P.w = window_width(ebits);
    if ((size_t)P.w > ebits)
        P.w = (int)ebits;
    P.ntab = 1 << (P.w - 1);
    P.tab = S->tab;
    r_copy(C, &P.tab[0], &S->z);
    if (P.ntab > 1) {
        r_sqr(C, &S->r1, &P.tab[0]);
        for (int j = 1; j < P.ntab; j++)
            r_mul(C, &P.tab[j], &P.tab[j - 1], &S->r1);
    }
    r_pow_window(C, &P, &S->v, S->E);
    if (!S->nt) {
        /* E = (n-1)/em, or its half (joint_two), or its q-th part (learn_now): A = z^((n-1)/em) */
        if (S->joint_two) {
            r_sqr(C, &S->A, &S->v);
            r_mul(C, &S->A, &S->A, &S->z);
        } else if (S->gaussian_order) {
            gaussian_scalar_projection(S);
        } else if (S->learn_now) {
            /* v=z^((N-1)/(em*q)). Extract a future scalar root, then
               reconstruct precisely the original ring round's A. */
            r_norm(C, S->s6, &S->v);
            m_pow_window(C, &S->W, S->learn_root, S->s6, S->em);
            r_pow_u64(C, &S->A, &S->v, S->learn_now, &S->r3);
        } else {
            r_copy(C, &S->A, &S->v);
        }
    } else if (S->projection && S->projection->shared) {
        projection_pair(S);
    } else {
        /* E = floor(n / (em ep)), n = E em ep + rho:
           A = v^ep z^((rho-1)/em) = z^((n-1)/em), B = v^em z^((rho+1)/ep) = z^((n+1)/ep) */
        mpz_mul(S->t1, S->em, S->ep);
        mpz_fdiv_r(S->t2, S->n, S->t1); /* rho */
        mpz_sub_ui(S->t3, S->t2, 1);
        mpz_divexact(S->t3, S->t3, S->em);
        r_pow_bin(C, &S->A, &S->v, S->ep);
        r_pow_bin(C, &S->r1, &S->z, S->t3);
        r_mul(C, &S->A, &S->A, &S->r1);
        mpz_add_ui(S->t3, S->t2, 1);
        mpz_divexact(S->t3, S->t3, S->ep);
        if (S->merged_eighth) {
            /* Reconstruct W=z^(((n+1)/ep-1)/2) from the same long power. */
            mpz_fdiv_q_2exp(S->t1,S->em,1);
            mpz_fdiv_q_2exp(S->t3,S->t3,1);
            r_pow_bin(C,&S->B,&S->v,S->t1);
            r_pow_bin(C,&S->r1,&S->z,S->t3);
            r_mul(C,&S->B,&S->B,&S->r1);
            r_norm(C,S->merge_norm,&S->B);
            r_sqr(C,&S->r1,&S->B);
            r_mul(C,&S->B,&S->r1,&S->z);
        } else {
            r_pow_bin(C, &S->B, &S->v, S->em);
            r_pow_bin(C, &S->r1, &S->z, S->t3);
            r_mul(C, &S->B, &S->B, &S->r1);
        }
    }
    /* Frobenius: z^n = A^em z must be conj(z) */
    if (S->joint_two) {
        mpz_fdiv_q_2exp(S->t2, S->em, 1);
        r_pow_bin(C, &S->B, &S->A, S->t2);
        r_sqr(C, &S->r1, &S->B);
    } else {
        r_pow_bin(C, &S->r1, &S->A, S->em);
    }
    r_mul(C, &S->r1, &S->r1, &S->z);
    r_conj(C, &S->r2, &S->z);
    if (!r_eq(C, &S->r1, &S->r2)) {
        a4_why = "ring round: Frobenius";
        return false;
    }
    /* scalar projections of the norm; the 2-part must be primitive */
    r_norm(C, S->s6, &S->A);
    if (!scalar_membership(S, S->s6, 1)) {
        a4_why = "ring round: scalar membership";
        return false;
    }
    if (S->merged_eighth && !merged_eighth_member(S)) {
        a4_why="joint Gaussian eighth membership";
        return false;
    }
    if (S->gaussian_order && !gaussian_member(S)) {
        a4_why = "Gaussian dyadic membership";
        return false;
    }
    if (S->joint_two && !joint_member(S)) {
        a4_why = "coupled dyadic membership";
        return false;
    }
    if (S->nt) {
        /* U = conj(B)/B = conj(B)^2 / Norm(B) = (conj(z)/z)^((n+1)/ep) */
        r_norm(C, S->s3, &S->B);
        from_form(C, S->s4, S->s3);
        mpz_from_limbs(S->t1, S->s4, k);
        if (!mpz_invert(S->t1, S->t1, S->n)) {
            a4_why = "ring round: non-unit";
            return false;
        }
        limbs_from_mpz(S->s4, k, S->t1);
        to_form(C, S->s3, S->s4);
        r_conj(C, &S->r1, &S->B);
        r_sqr(C, &S->r1, &S->r1);
        r_scal(C, &S->U, S->s3, &S->r1);
        uint64_t e[A4_MAX_ANCHOR];
        for (int i = 0; i < S->nt; i++)
            e[i] = S->ta[i].projection;
        t_components(S, e, S->tcomp, 0, S->nt, &S->U, S->tcomp + 2 * (size_t)S->nt * k);
        for (int i = 0; i < S->nt; i++) {
            elt ti = elt_view(S->tcomp, k, (size_t)i);
            if (!lifted_torus(S, &S->ta[i], &ti, S->ta[i].q == 2)) {
                a4_why = "ring round: torus membership";
                return false;
            }
        }
    }
    return true;
}

static bool ring_round(a4_t *S)
{
    if (sample_negative(S, &S->z)) {
        a4_why = "ring round: non-unit";
        return false;
    }
    return ring_accept(S);
}

/* the scalar round for the base in S->s5 (R-form); S->Es = (n-1)/em */
static bool scalar_accept(a4_t *S)
{
    ctx_t *C = &S->C;
    limb *b = S->s5, *Y = S->s6;
    m_pow_window(C, &S->W, Y, b, S->Es);
    if (!scalar_membership(S, Y, 0)) {
        a4_why = "scalar round";
        return false;
    }
    return true;
}

/* Weak rounds compare the cubic order in every residue field. Strong rounds
   compare the actual cubic label with an already authenticated diagonal. */
static long cubic_exponent(int bits, const mpz_t D, int rings, const mpz_t d, int weak, int strong)
{
    mpz_t product, scalar, power;
    mpz_inits(product, scalar, power, NULL);
    mpz_pow_ui(scalar, d, (unsigned long)(weak + strong));
    mpz_ui_pow_ui(power, 3, (unsigned long)strong);
    mpz_mul(scalar, scalar, power);
    long best = LONG_MAX;
    for (size_t i = 0; i < sizeof(DF_ROW)/sizeof(DF_ROW[0]); ++i) {
        long df = (long)DF_ROW[i].num * (bits-1) / DF_ROW[i].den - DF_ROW[i].two;
        mpz_pow_ui(product, D, (unsigned long)(rings*(DF_ROW[i].om-1)));
        mpz_pow_ui(power, scalar, (unsigned long)(DF_ROW[i].Om-1));
        mpz_mul(product, product, power);
        long value = rings * (df > 0 ? df : 0) + ilog2z(product);
        if (value < best) best = value;
    }
    mpz_pow_ui(product, D, (unsigned long)rings);
    mpz_mul(product, product, scalar);
    mpz_pow_ui(power, product, 5);    /* Ω ≥ 6 */
    long even_bound = ilog2z(power);
    if (even_bound < best) best = even_bound;
    mpz_pow_ui(product, product, 4);  /* Ω = 5 */
    mpz_ui_pow_ui(power, 3, (unsigned long)weak);
    mpz_mul(product, product, power);
    long odd_bound = ilog2z(product);
    if (odd_bound < best) best = odd_bound;
    mpz_clears(product, scalar, power, NULL);
    return best;
}

/* The long exponent is (n−1)/(3 em). Reconstruct both projections. In a
   prime field the cubic factorization is (X−1)(X²+X+1); those factors
   have disjoint roots modulo each divisor of n since gcd(n,3)=1. */
static bool cubic_scalar_round(a4_t *S, int have_root, int *nontrivial)
{
    ctx_t *C = &S->C;
    a4_uniform(C, S->s6, 1);
    to_form(C, S->s5, S->s6);
    m_pow_window(C, &S->W, S->s6, S->s5, S->Es);
    m_pow_u64(C, S->s2, S->s6, mpz_get_ui(S->em), S->s4);
    *nontrivial = !limbs_eq(C, S->s2, C->one);
    if (*nontrivial) {
        if (have_root) {
            mod_add(C, S->s1, S->s2, S->learn_root);
            if (!limbs_eq(C, S->s2, S->learn_root) && !limbs_eq(C, S->s1, C->mone))
                return false;
        } else {
            mmul(C, S->s1, S->s2, S->s2);
            mod_add(C, S->s1, S->s1, S->s2);
            if (!limbs_eq(C, S->s1, C->mone)) return false;
            mpn_copyi(S->learn_root, S->s2, C->k);
        }
    }
    m_pow_u64(C, S->s6, S->s6, 3, S->s4);
    return scalar_membership(S, S->s6, 0);
}

static bool scalar_round(a4_t *S)
{
    ctx_t *C = &S->C;
    a4_uniform(C, S->s6, 1);
    to_form(C, S->s5, S->s6);
    return scalar_accept(S);
}

/* ---- exact acceptance counts for a small modulus (command "count")

   Called in place of the random rounds, with the anchors and the plan in place.  Every
   base b in [1, n-1] goes through scalar_accept and every nonzero z of R through the
   sampling rule and ring_accept, so the printed numbers are the exact sizes of the
   acceptance sets of this program for this n.  ref/check_counts.py compares them with
   the lemmas and evaluates the exact probability of the answer "probable prime". */
static void count_set(const ctx_t *C, limb *r, unsigned long v)
{
    mpn_zero(r, C->k);
    r[0] = v;
}

static unsigned long count_scalar(a4_t *S, unsigned long n)
{
    ctx_t *C = &S->C;
    unsigned long acc = 0;
    mpz_divexact(S->Es, S->nm1, S->em);
    for (unsigned long b = 1; b < n; b++) {
        count_set(C, S->s6, b);
        to_form(C, S->s5, S->s6);
        if (scalar_accept(S))
            acc++;
    }
    return acc;
}

#define A4_COUNT_ROOTS 64

static void a4_count(a4_t *S, int R, int r, int fewer, unsigned q, size_t *slot_used)
{
    ctx_t *C = &S->C;
    mp_size_t k = C->k;
    if (mpz_sizeinbase(S->n, 2) > 24)
        die("count: modulus above 2^24");
    unsigned long n = mpz_get_ui(S->n);
    unsigned long sacc = a4_probe ? 0 : count_scalar(S, n);
    unsigned long units = 0, neg = 0, zero = 0, frob = 0, racc = 0, racc2 = 0, lacq = 0, lnot = 0, lrej = 0;
    unsigned long root[A4_COUNT_ROOTS], rootn[A4_COUNT_ROOTS], rootacc[A4_COUNT_ROOTS];
    int nroot = 0, overflow = 0;
    mpz_t Efirst, Elater;
    mpz_init_set(Efirst, S->E);
    mpz_init_set(Elater, S->E);
    if (q)
        mpz_mul_ui(Elater, Elater, q);
    limb *raw = S->lift; /* scratch of the membership code: used here only to load z */
    for (unsigned long x0 = 0; x0 < (a4_probe ? 0 : n); x0++)
        for (unsigned long x1 = 0; x1 < n; x1++) {
            if (!x0 && !x1)
                continue;
            count_set(C, raw, x0);
            count_set(C, raw + k, x1);
            to_form(C, S->z.e0, raw);
            to_form(C, S->z.e1, raw + k);
            r_norm(C, S->s3, &S->z);
            from_form(C, S->s4, S->s3);
            mpz_from_limbs(S->t1, S->s4, k);
            int j = mpz_jacobi(S->t1, S->n);
            if (j == 0) {
                zero++;
                continue;
            }
            units++;
            r_pow_bin(C, &S->A, &S->z, S->n);
            r_conj(C, &S->r2, &S->z);
            if (r_eq(C, &S->A, &S->r2))
                frob++;
            if (j > 0)
                continue;
            neg++;
            /* a later round: no learning */
            S->learn_now = 0;
            mpz_set(S->E, Elater);
            bool later = ring_accept(S);
            if (later)
                racc2++;
            if (!q) {
                if (later)
                    racc++;
                continue;
            }
            /* the first round, which also extracts the root at q; ring_accept keeps S->z */
            S->learn_now = q;
            mpz_set(S->E, Efirst);
            bool first = ring_accept(S);
            if (!first)
                continue;
            racc++;
            int lo = learned_order(S, q);
            if (lo < 0) {
                lrej++;
            } else if (lo == 0) {
                lnot++;
            } else {
                lacq++;
                from_form(C, S->s4, S->learn_root);
                unsigned long g = S->s4[0];
                int at = 0;
                while (at < nroot && root[at] != g)
                    at++;
                if (at == nroot) {
                    if (nroot == A4_COUNT_ROOTS) {
                        overflow = 1;
                        continue;
                    }
                    root[nroot] = g;
                    rootn[nroot++] = 0;
                }
                rootn[at]++;
            }
        }
    S->learn_now = 0;
    mpz_set(S->E, Elater);
    /* scalar rounds after the root g at q has been learnt: the same test with one more anchor */
    for (int i = 0; i < nroot; i++) {
        rootacc[i] = n - 1;
        if (!fewer)
            continue;
        int ns0 = S->ns;
        size_t pool0 = S->pool_used, slot0 = *slot_used;
        mpz_mul_ui(S->em, S->em, q);
        count_set(C, S->s4, root[i]);
        to_form(C, S->learn_root, S->s4);
        anchor_t *axis = &S->sa[S->ns++];
        memset(axis, 0, sizeof(*axis));
        axis->q = q;
        axis->v = axis->kap = 1;
        axis->Q = axis->projection = q;
        anchor_build(S, axis, S->learn_root, 0, fewer, slot_used);
        rootacc[i] = count_scalar(S, n);
        mpz_divexact_ui(S->em, S->em, q);
        S->ns = ns0;
        S->pool_used = pool0;
        *slot_used = slot0;
    }
    gmp_printf("n=%lu bits=%d a=%u c=%ld t=%lu chain=%d ladder=%d sa=%s ta=%s D=%Zd dm=%Zd em=%Zd dp=%Zd ep=%Zd J2=%d ring=%d scalar=%d "
               "q=%u fewer=%d exponent=%ld units=%lu neg=%lu zero=%lu frob=%lu racc=%lu racc2=%lu sacc=%lu lacq=%lu lnot=%lu "
               "lrej=%lu overflow=%d roots=",
               n, S->bits, S->a, S->c, (unsigned long)S->tfix, S->chain, S->ladder, S->sa_str[0] ? S->sa_str : "-",
               S->ta_str[0] ? S->ta_str : "-", S->D, S->dm, S->em, S->dp, S->ep, S->joint_two, R, r, q, fewer, S->exponent, units,
               neg, zero, frob, racc, racc2, sacc, lacq, lnot, lrej, overflow);
    if (!nroot)
        printf("-");
    for (int i = 0; i < nroot; i++)
        printf("%s%lu:%lu:%lu", i ? "," : "", root[i], rootn[i], rootacc[i]);
    printf("\n");
    mpz_clear(Efirst);
    mpz_clear(Elater);
}

/* credited order of a ring round: the odd parts of both tested orders and one 2-part:
   for n = 1 mod 4 the scalar one; for n = 3 mod 4 the torus one when torus anchors are
   in use, otherwise the scalar factor 2 (PROOF.md, Lemma 3) */
static void ring_credit(const a4_t *S, const hits_t *hm, const int *kapm, const int *usem, const hits_t *hp,
                        const int *kapp, const int *usep, mpz_t D)
{
    mpz_t t;
    mpz_init(t);
    mpz_set_ui(D, 1);
    int one_mod_four = (mpz_getlimbn(S->n, 0) & 3) == 1;
    int torus_two = 0;
    if (hp)
        for (int i = 0; i < hp->n; i++)
            if (usep[i] && hp->q[i] == 2)
                torus_two = 1;
    for (int i = 0; i < hm->n; i++) {
        if (!usem[i] || (hm->q[i] == 2 && !one_mod_four && torus_two))
            continue;
        mpz_ui_pow_ui(t, hm->q[i], (unsigned long)kapm[i]);
        mpz_mul(D, D, t);
    }
    if (hp)
        for (int i = 0; i < hp->n; i++) {
            if (!usep[i] || (hp->q[i] == 2 && one_mod_four))
                continue;
            mpz_ui_pow_ui(t, hp->q[i], (unsigned long)kapp[i]);
            mpz_mul(D, D, t);
        }
    mpz_clear(t);
}

static void side_order(const hits_t *h, const int *kap, const int *use, mpz_t d)
{
    mpz_t t;
    mpz_init(t);
    mpz_set_ui(d, 1);
    for (int i = 0; i < h->n; i++)
        if (use[i]) {
            mpz_ui_pow_ui(t, h->q[i], (unsigned long)kap[i]);
            mpz_mul(d, d, t);
        }
    mpz_clear(t);
}

static unsigned coprime_pair(unsigned a, unsigned b)
{
    while (b) {
        unsigned remainder = a % b;
        a = b;
        b = remainder;
    }
    return a == 1;
}

static bool pair_exposes_factor(const mpz_t n, unsigned limit)
{
    if (limit <= 2)
        return false;
    mpz_t disc, numerator, factor;
    mpz_inits(disc, numerator, factor, NULL);
    bool found = false;
    for (unsigned a = 1; !found && a * (a + 1) < limit; ++a) {
        for (unsigned b = a + 1; a * b < limit; ++b) {
            if (!coprime_pair(a, b))
                continue;
            unsigned ab = a * b;
            mpz_mul_ui(disc, n, 4 * ab);
            mpz_add_ui(disc, disc, (b - a) * (b - a));
            if (!mpz_perfect_square_p(disc))
                continue;
            mpz_sqrt(numerator, disc);
            mpz_sub_ui(numerator, numerator, a + b);
            if (mpz_sgn(numerator) <= 0 || !mpz_divisible_ui_p(numerator, 2 * ab))
                continue;
            mpz_divexact_ui(factor, numerator, 2 * ab);
            mpz_mul_ui(factor, factor, a);
            mpz_add_ui(factor, factor, 1);
            if (mpz_cmp_ui(factor, 1) > 0 && mpz_cmp(factor, n) < 0 && mpz_divisible_p(n, factor)) {
                found = true;
                break;
            }
        }
    }
    mpz_clears(disc, numerator, factor, NULL);
    return found;
}

/* Exact decisions from already authenticated full local orders.
   OPEN means that the public anchored test must continue. */
enum { ORDER_OPEN = -1, ORDER_WINDOW = 8 };
static bool selftest_anchored_rounds_only;

static unsigned ceil_log2_word(uint32_t q)
{
    unsigned bits = 0;
    for (--q; q; q >>= 1)
        ++bits;
    return bits;
}

static unsigned long order_log_upper(const hits_t *h, const int *keep, const int *gap)
{
    unsigned long bits = 0;
    for (int i = 0; i < h->n; ++i)
        if (keep[i])
            bits += (unsigned long)(h->v[i] - gap[i]) * ceil_log2_word(h->q[i]);
    return bits;
}

static void authenticated_product(mpz_t out, const hits_t *h, const int *keep,
                                  const int *gap, mpz_t power)
{
    mpz_set_ui(out, 1);
    for (int i = 0; i < h->n; ++i) {
        if (keep[i]) {
            mpz_ui_pow_ui(power, h->q[i], h->v[i] - gap[i]);
            mpz_mul(out, out, power);
        }
    }
}

/* p = 1 mod A, p = +/-1 mod B. gcd(A,B) divides gcd(n-1,n+1)=2. */
static int check_order_classes(const mpz_t n, const mpz_t A, const mpz_t B)
{
    mpz_t g, a, b, modulus, start, limit, inv;
    mpz_inits(g, a, b, modulus, start, limit, inv, NULL);
    mpz_gcd(g, A, B);
    mpz_divexact(a, A, g);
    mpz_divexact(b, B, g);
    mpz_mul(modulus, A, b);
    mpz_sqrt(limit, n);
    int verdict = ORDER_OPEN;
    /* Every positive-sign class has its first candidate at modulus+1.
       Limit work independently of n. */
    mpz_mul_ui(start, modulus, ORDER_WINDOW + 1);
    if (mpz_cmp(start, limit) <= 0)
        goto finished;
    int all_covered = 1;
    for (int sign = 0; sign < 2; ++sign) {
        if (!sign) {
            mpz_add_ui(start, modulus, 1);
        } else {
            if (mpz_cmp_ui(B, 2) <= 0)
                break; /* same class */
            if (mpz_cmp_ui(g, 2) > 0 || !mpz_invert(inv, a, b))
                goto finished;
            /* p=1+A*t, (A/g)*t=-2/g mod B/g */
            mpz_mul_si(start, inv, -(long)(2 / mpz_get_ui(g)));
            mpz_mod(start, start, b);
            mpz_mul(start, start, A);
            mpz_add_ui(start, start, 1);
        }
        int tried = 0;
        while (mpz_cmp(start, limit) <= 0 && tried < ORDER_WINDOW) {
            if (mpz_divisible_p(n, start)) {
                verdict = A4_COMPOSITE;
                goto finished;
            }
            mpz_add(start, start, modulus);
            ++tried;
        }
        if (mpz_cmp(start, limit) <= 0)
            all_covered = 0;
    }
    if (all_covered)
        verdict = A4_PRIME;
finished:
    mpz_clears(g, a, b, modulus, start, limit, inv, NULL);
    return verdict;
}

static int from_orders(const mpz_t n, int bits, const hits_t *minus, const int *um,
                       const int *gm, const hits_t *plus, const int *up, const int *gp)
{
    if (selftest_anchored_rounds_only)
        return ORDER_OPEN;
    unsigned long upper = order_log_upper(minus, um, gm);
    if (plus)
        upper += order_log_upper(plus, up, gp);
    /* L=lcm(A,B) <= 2^upper. If sqrt(n) >= 16*2^upper the
       positive class alone exceeds the search budget. */
    if (bits - 1 >= 2 * (long)(upper + 4))
        return ORDER_OPEN;
    mpz_t A, B, power;
    mpz_inits(A, B, power, NULL);
    authenticated_product(A, minus, um, gm, power);
    mpz_set_ui(B, 1);
    if (plus)
        authenticated_product(B, plus, up, gp, power);
    int verdict = check_order_classes(n, A, B);
    mpz_clears(A, B, power, NULL);
    return verdict;
}

/* Keep the earlier stack's G4/G8 domain. A separate cubic route owned
   these inputs in that experiment. Here normal corrected A4 handles them
   whenever the preceding pair/fifth selector did not return. Called at c=-1. */
static bool reserved_cubic_profile(const mpz_t n, int k_target, const hits_t *hm, const hits_t *hp)
{
    if (a4_prime_first || a4_mode || a4_force_a || a4_force_t || a4_no_trial ||
        a4_no_sqft3 || a4_counting || (k_target != 128 && k_target != 256) ||
        hm->n != 1 || hm->q[0] != 2 || hm->v[0] != 1 || hp->n < 3 || mpz_fdiv_ui(n,12) != 11)
        return false;
    for (int i=0; i<hp->n; ++i)
        if (hp->q[i] == 3 && hp->v[i] == 1)
            return true;
    return false;
}

static int a4_decide(const mpz_t n, int k_target, a4_result_t *out)
{
    memset(out, 0, sizeof(*out));
    out->why = "";
    if (mpz_sizeinbase(n, 2) > A4_MAX_BITS) {
        out->why = "input too large";
        return out->verdict = A4_TOO_LARGE;
    }
    out->bits = (int)mpz_sizeinbase(n, 2);
    if (mpz_cmp_ui(n, 2) < 0) {
        out->why = "n < 2";
        return out->verdict = A4_COMPOSITE;
    }
    if (mpz_cmp_ui(n, 2) == 0) {
        out->why = "trial";
        return out->verdict = A4_PRIME;
    }
    if (mpz_even_p(n)) {
        out->why = "even";
        return out->verdict = A4_COMPOSITE;
    }
    int bits = out->bits;
    uint32_t bound = a4_bound_override ? a4_bound_override : anchor_bound(bits);
    if (bound > A4_TABLE_LIMIT)
        bound = A4_TABLE_LIMIT;

    /* trial division and the small primes of n-1, n+1 in one pass */
    hits_t hm, hp;
    hm.n = hp.n = 0;
    unsigned n4 = (unsigned)(mpz_getlimbn(n, 0) & 3);
    hm.q[hm.n++] = 2;
    if (n4 == 3)
        hp.q[hp.n++] = 2;
    mp_srcptr np = mpz_limbs_read(n);
    mp_size_t nk = (mp_size_t)mpz_size(n);
    pit_t it;
    pit_start(&it);
    int more = it.p <= bound;
    while (more) {
        /* consecutive odd primes with a product below 2^64: one division of n per group */
        pit_t member = it;
        uint64_t prod = 1;
        int count = 0;
        while (more && prod <= UINT64_MAX / it.p) {
            prod *= it.p;
            count++;
            more = pit_next(&it) && it.p <= bound;
        }
        uint64_t r = mpn_mod_1(np, nk, prod);
        for (int j = 0; j < count; j++, pit_next(&member)) {
            uint32_t p = member.p;
            uint32_t s = (uint32_t)(r % p);
            if (s == 0) {
                if (a4_no_trial)
                    continue;
                out->why = "trial";
                return out->verdict = mpz_cmp_ui(n, p) == 0 ? A4_PRIME : A4_COMPOSITE;
            }
            if (s == 1 && hm.n < A4_MAX_ANCHOR)
                hm.q[hm.n++] = p;
            else if (s == p - 1 && hp.n < A4_MAX_ANCHOR)
                hp.q[hp.n++] = p;
        }
    }
    if (bits <= 62 && !a4_no_trial) {
        uint64_t x = mpz_get_ui(n);
        if ((double)bound * bound > (double)x) {
            out->why = "trial";
            return out->verdict = A4_PRIME;
        }
    }
    if (mpz_perfect_square_p(n)) {
        out->why = "square";
        return out->verdict = A4_COMPOSITE;
    }

    if (bits >= 512 && hm.n==1 && hp.n==3 && mpz_fdiv_ui(n,120)==59 &&
        mpz_fdiv_ui(n,9)!=8 && mpz_fdiv_ui(n,25)!=24 && (k_target==128 || k_target==256) &&
        !a4_counting && !a4_no_trial && !a4_no_fallback && !a4_no_sqft3 &&
        !a4_force_a && !a4_force_t && !a4_mode && !a4_prime_first && !a4_bound_override &&
        !a4_force_dyadic && !a4_no_dyadic && !a4_no_lift && !a4_no_learn && !a4_no_ladder) {
        /* Same unconditional AB < 8 prefilter as odd-order/order_test.cpp. */
        if (pair_exposes_factor(n,8)) {
            out->why="bounded semiprime pair";
            return out->verdict=A4_COMPOSITE;
        }
        int t=sqft3_rounds(k_target),used=t;
        int ok=sqft3_from_fixed(n,t,&out->mul,&out->sqr,&out->redc,NULL,0,k_target==128 ? 5 : 4,&used);
        out->exponent=k_target==128 ? 128 : 262;
        out->c=-1;
        out->gaussian3=1;
        out->ring_rounds=used;
        out->why=k_target==128 ? "fixed eighth and cubic roots, adaptive fifth" : "Gaussian scalar square root, learned eighth and fifth";
        return out->verdict=ok ? A4_PROBABLE : A4_COMPOSITE;
    }
    /* fixed scalar base: least prime with Jacobi symbol -1 */
    uint32_t a = 0;
    if (a4_force_a) {
        if (a4_force_a < 2 || a4_force_a >= 4096 || mpz_ui_kronecker(a4_force_a, n) != -1) {
            out->a = a4_force_a;
            out->why = "the forced base is not admissible";
            return out->verdict = A4_SKIPPED;
        }
        a = a4_force_a;
    } else if (mpz_ui_kronecker(2, n) == -1) {
        a = 2;
    } else {
        pit_start(&it);
        do {
            if (it.p >= 4096)
                break;
            if (mpz_ui_kronecker(it.p, n) == -1) {
                a = it.p;
                break;
            }
        } while (pit_next(&it));
    }
    if (!a && a4_counting) {
        out->why = "no small non-residue";
        return out->verdict = A4_FALLBACK;
    }
    if (!a) {
        int r = (k_target + 1) / 2;
        int ok = mr_rounds(n, r, &out->mul, &out->sqr, &out->redc);
        out->exponent = 2 * r;
        out->scalar_rounds = r;
        out->fallback = 1;
        out->why = "miller-rabin (no small non-residue)";
        return out->verdict = ok ? A4_PROBABLE : A4_COMPOSITE;
    }
    long c = n4 == 3 ? -1 : (mpz_getlimbn(n, 0) & 7) == 5 ? 2 : (long)a;

    a4_t *S = calloc(1, sizeof(*S));
    if (!S)
        die("out of memory");
    S->bits = bits;
    S->a = a;
    S->c = c;
    out->a = a;
    out->c = c;
    mpz_init_set(S->n, n);
    mpz_inits(S->nm1, S->np1, S->dm, S->dp, S->em, S->ep, S->joint_odd, S->joint_odd_half, S->D, S->E, S->Es, S->t1, S->t2, S->t3, NULL);
    mpz_sub_ui(S->nm1, n, 1);
    mpz_add_ui(S->np1, n, 1);
    mpz_set_ui(S->dm, 1);
    mpz_set_ui(S->dp, 1);
    mpz_set_ui(S->D, 1);
    mpz_set_ui(S->em, 1);
    mpz_set_ui(S->ep, 1);
    ctx_init(&S->C, n, c);
    ctx_t *C = &S->C;
    mp_size_t k = C->k;
    int verdict = A4_COMPOSITE;
    a4_why = "";

    /* valuations */
    mpz_t F, m, t;
    mpz_init_set_ui(F, 1);
    mpz_init(m);
    mpz_init(t);
    for (int i = 0; i < hm.n; i++) {
        mpz_set_ui(t, hm.q[i]);
        hm.v[i] = (int)mpz_remove(m, S->nm1, t);
    }
    for (int i = 0; i < hp.n; i++) {
        mpz_set_ui(t, hp.q[i]);
        hp.v[i] = (int)mpz_remove(m, S->np1, t);
    }

    /* storage.  Sizes are bounded from the hit lists: tested orders are at most 2^20,
       so a baby table has at most 2^10 * sqrt(uses) + 48 entries. */
    size_t tabm = 0, tabp = 0, nslot = 0;
    int kapm[A4_MAX_ANCHOR], kapp[A4_MAX_ANCHOR], usem[A4_MAX_ANCHOR], usep[A4_MAX_ANCHOR];
    int gapm[A4_MAX_ANCHOR] = {0}, gapp[A4_MAX_ANCHOR] = {0};
    uint64_t Qm[A4_MAX_ANCHOR], Qp[A4_MAX_ANCHOR];
    for (int i = 0; i < hm.n; i++) {
        kapm[i] = tested_level(hm.q[i], hm.v[i], &Qm[i]);
        size_t T = hm.q[i] <= A4_LINEAR_MAX ? hm.q[i] : (size_t)sqrt(0.5 * hm.q[i] * 60.0 * kapm[i]) + 2;
        tabm += T + (size_t)kapm[i] + 2;
        nslot += 4 * T + 8;
    }
    for (int i = 0; i < hp.n; i++) {
        kapp[i] = tested_level(hp.q[i], hp.v[i], &Qp[i]);
        size_t T = hp.q[i] <= A4_LINEAR_MAX ? hp.q[i] : (size_t)sqrt(0.5 * hp.q[i] * 16.0 * kapp[i]) + 2;
        tabp += T + (size_t)kapp[i] + 2;
        nslot += 4 * T + 8;
    }
    int depth = 8; /* recursion depth of the component trees for up to 2^8 anchors */
    S->pool_cap = ((size_t)hm.n * 3 + 2 * (size_t)depth + 8 + 130 + tabm + 2 * tabp + 2 * (size_t)hp.n * 3 + 6 * (size_t)depth +
                   2 * (8 + 128) + 600 + 7) * (size_t)k;
    S->pool = xmalloc(sizeof(limb) * S->pool_cap);
    S->slot_cap = nslot ? nslot : 1;
    S->slots = calloc(S->slot_cap, sizeof(uint32_t));
    if (!S->slots)
        die("out of memory");
    size_t slot_used = 0;
    S->fixed_half = pool_get(S, 1);
    S->joint_inverse = pool_get(S, 1);
    S->learn_root = pool_get(S, 1);
    S->lift = pool_get(S, 4);
    S->s1 = pool_get(S, 1);
    S->s2 = pool_get(S, 1);
    S->s3 = pool_get(S, 1);
    S->s4 = pool_get(S, 1);
    S->s5 = pool_get(S, 2 * (size_t)depth + 2);
    S->s6 = pool_get(S, 1);
    S->W.tab = pool_get(S, 128);
    S->W.sq = pool_get(S, 1);
    S->W.acc = pool_get(S, 1);
    S->comp = pool_get(S, (size_t)hm.n);
    limb *gq = pool_get(S, (size_t)hm.n); /* a^((n-1)/q^v) */
    limb *w = pool_get(S, 1), *x = pool_get(S, 1), *y = pool_get(S, 1), *acc = pool_get(S, 1);
    limb *ebuf = pool_get(S, 2 * (8 + 128));
    S->z = elt_view(ebuf, k, 0);
    S->v = elt_view(ebuf, k, 1);
    S->A = elt_view(ebuf, k, 2);
    S->B = elt_view(ebuf, k, 3);
    S->U = elt_view(ebuf, k, 4);
    S->r1 = elt_view(ebuf, k, 5);
    S->r2 = elt_view(ebuf, k, 6);
    S->r3 = elt_view(ebuf, k, 7);
    for (int i = 0; i < 128; i++)
        S->tab[i] = elt_view(ebuf, k, (size_t)(8 + i));

    /* ---- the prime powers divided out by the fixed chains: q^f with f the tested level,
       that is the whole power q^v when it is below the cap (2^20; 2^16 for q = 2) and
       q^kappa otherwise.  In the second case the component of the chain is
       h = a^((n-1)/q^kappa) = g^(q^(v-kappa)) for the anchor g = a^((n-1)/q^v) of PROOF.md,
       which is never formed; the tests below use h^(q^(kappa-1)) = g^(q^(v-1)), as before.
       All powers are below 2^20, so the product trees work on words. */
    uint64_t fullm[A4_MAX_ANCHOR], fullp[A4_MAX_ANCHOR];
    int fm[A4_MAX_ANCHOR], fp[A4_MAX_ANCHOR];
    mpz_t Fp;
    mpz_init_set_ui(Fp, 1);
    for (int i = 0; i < hm.n; i++) {
        fm[i] = kapm[i];
        fullm[i] = Qm[i];
        mpz_mul_ui(F, F, fullm[i]);
        usem[i] = 1;
        out->trunc += kapm[i] != hm.v[i];
    }
    for (int i = 0; i < hp.n; i++) {
        fp[i] = kapp[i];
        fullp[i] = Qp[i];
        mpz_mul_ui(Fp, Fp, fullp[i]);
        usep[i] = 1;
        out->trunc += kapp[i] != hp.v[i];
    }

    /* ---- which fixed chains?  Estimate the plans with every proposed prime retained.
       Default: the scalar chain is always first (its first value is the Euler test of n);
       the torus chain is decided after it.  With -P the estimate may prefer one ring
       chain giving the anchors of both sides, as in version 1. */
    int R = -1, r = -1;
    int joint_first = 0;
    limb *saved_alpha = NULL;
    unsigned residue8 = (unsigned)(mpz_getlimbn(n, 0) & 7);
    /* Require the normal trial prefix to cover SQFT3's primes and, for residue
       one, its search up to the scalar base. Unsupported controls restart. */
    int can_reuse = !a4_counting && !a4_no_sqft3 && !a4_no_trial && !a4_force_a &&
                    mpz_cmp_ui(n, 200) > 0 && bound >= 199 && (residue8 != 1 || bound >= a);
    int keep_half = can_reuse && residue8 == 3 && a == 2 && mpz_sizeinbase(F, 2) <= (size_t)bits / 4;
    limb tf = 0;
    double sq_cost = (a4_no_sqft3 || mpz_cmp_ui(n, 200) <= 0) ? 0.5 * k_target : sqft3_cost(bits, k_target);
    if (a4_no_fallback)
        sq_cost = 1e29;
    double torus_cost = a4_no_ladder ? COST_TORUS_CHAIN : COST_TORUS_LADDER;
    {
        int R2, r2;
        side_order(&hm, kapm, usem, S->dm);
        ring_credit(S, &hm, kapm, usem, NULL, NULL, NULL, S->D);
        double cs = COST_FIXED_SCALAR + best_plan(bits, S->D, S->dm, k_target, COST_RING, &R2, &r2);
        double cj = 1e30;
        if (hp.n && a4_mode != 1) {
            ring_credit(S, &hm, kapm, usem, &hp, kapp, usep, S->t1);
            double both = best_plan(bits, S->t1, S->dm, k_target, COST_RING_JOINT, &R2, &r2);
            if (a4_prime_first) {
                cj = COST_FIXED_RING + both;
                if (cj + 0.2 < cs || a4_mode == 2)
                    joint_first = 1;
            } else {
                cj = COST_FIXED_SCALAR + torus_cost + both;
            }
        }
        if ((cs < cj ? cs : cj) > sq_cost + 0.5) {
            /* even with every proposed anchor retained the published test is cheaper */
            verdict = A4_FALLBACK;
            a4_why = "anchors too small";
            mpz_clear(Fp);
            goto done;
        }
    }
    if (joint_first || (hp.n && a4_mode != 1)) {
        /* fixed ring element z0 = t + X with (Norm(z0)/n) = -1 */
        /* for c = -1 the element 1 + X is excluded: conj(1+X)/(1+X) = -X has order 4, so
           it could never give an anchor of odd order on the n+1 side */
        limb t_lo = c == -1 ? 2 : 1, t_hi = 4096;
        if (a4_force_t >= t_lo && a4_force_t < t_hi) {
            t_lo = a4_force_t;
            t_hi = t_lo + 1;
        } else if (a4_force_t) {
            t_hi = t_lo; /* not admissible: no element */
        }
        for (limb tt = t_lo; tt < t_hi; tt++) {
            mpz_set_ui(t, tt * tt);
            if (c >= 0)
                mpz_sub_ui(t, t, (unsigned long)c);
            else
                mpz_add_ui(t, t, (unsigned long)(-c));
            int j = mpz_jacobi(t, n);
            if (j == 0 && mpz_sgn(t) != 0) {
                mpz_gcd(t, t, n);
                if (mpz_cmp_ui(t, 1) != 0 && mpz_cmp(t, n) != 0) {
                    a4_why = "factor from the fixed ring element";
                    mpz_clear(Fp);
                    goto done;
                }
            }
            if (j == -1) {
                tf = tt;
                break;
            }
        }
        if (!tf && a4_force_t) {
            verdict = A4_SKIPPED;
            a4_why = "the forced ring element is not admissible";
            mpz_clear(Fp);
            goto done;
        }
        if (!tf)
            joint_first = 0;
    }
    S->tfix = tf;
    elt u0 = S->U;
    int have_u0 = 0;
    limb *bq = NULL;
    if (joint_first) {
        /* W = z0^E0, E0 = floor(n / (F Fp)), n = E0 F Fp + rho;
           A0 = W^Fp z0^((rho-1)/F) = z0^((n-1)/F), B0 = W^F z0^((rho+1)/Fp) = z0^((n+1)/Fp) */
        elt W0 = S->v;
        mpz_mul(S->t1, F, Fp);
        mpz_fdiv_qr(S->t2, S->t3, n, S->t1); /* E0, rho */
        r_pow_fixed(C, &W0, tf, S->t2, S->s1, S->s2);
        r_pow_bin(C, &S->A, &W0, Fp);
        mpz_sub_ui(S->t1, S->t3, 1);
        mpz_divexact(S->t1, S->t1, F);
        r_pow_fixed(C, &S->r1, tf, S->t1, S->s1, S->s2);
        r_mul(C, &S->A, &S->A, &S->r1);
        r_pow_bin(C, &S->B, &W0, F);
        mpz_add_ui(S->t1, S->t3, 1);
        mpz_divexact(S->t1, S->t1, Fp);
        r_pow_fixed(C, &S->r1, tf, S->t1, S->s1, S->s2);
        r_mul(C, &S->B, &S->B, &S->r1);
        /* z0^n = A0^F z0 must be conj(z0) */
        r_pow_bin(C, &S->r1, &S->A, F);
        r_mul_fixed(C, &S->r1, &S->r1, tf, S->s1, S->s2);
        mpz_set_ui(t, tf);
        limbs_from_mpz(S->s4, k, t);
        to_form(C, S->r2.e0, S->s4);
        mod_neg(C, S->r2.e1, C->one);
        if (!r_eq(C, &S->r1, &S->r2)) {
            a4_why = "fixed ring element fails Frobenius";
            mpz_clear(Fp);
            goto done;
        }
        r_norm(C, w, &S->A); /* Norm(z0)^((n-1)/F): the scalar chain with base Norm(z0) */
        /* u0^((n+1)/Fp) = conj(B0)^2 / Norm(B0) */
        r_norm(C, S->s3, &S->B);
        from_form(C, S->s4, S->s3);
        mpz_from_limbs(t, S->s4, k);
        if (!mpz_invert(t, t, n)) {
            a4_why = "fixed ring element is not a unit";
            mpz_clear(Fp);
            goto done;
        }
        limbs_from_mpz(S->s4, k, t);
        to_form(C, S->s3, S->s4);
        r_conj(C, &S->r1, &S->B);
        r_sqr(C, &S->r1, &S->r1);
        r_scal(C, &u0, S->s3, &S->r1);
        have_u0 = 1;
        S->chain = 1;
    } else {
        /* fixed scalar chain: w = a^((n-1)/F) */
        mpz_divexact(m, S->nm1, F);
        if (keep_half) {
            /* The ordinary word power already squares and doubles at its final
               odd bit. Keep the value immediately before that operation. */
            mpz_fdiv_q_2exp(t, m, 1);
            if (mpz_sgn(t)) {
                small_base_pow(C, S->fixed_half, 2, t);
                mmul(C, w, S->fixed_half, S->fixed_half);
                mod_dbl(C, w, w);
            } else {
                mpn_copyi(S->fixed_half, C->one, k);
                mod_mul_small(C, w, C->one, 2);
            }
        } else if (n4 == 1 && !a4_no_dyadic && (long)a == c && hm.v[0] == kapm[0]) {
            /* keep a^((m-1)/2) for the square root of the 2-anchor in R (setup_joint_root) */
            mpz_fdiv_q_2exp(S->t1, m, 1);
            if (mpz_sgn(S->t1))
                small_base_pow(C, S->fixed_half, a, S->t1);
            else
                mpn_copyi(S->fixed_half, C->one, k);
            mmul(C, w, S->fixed_half, S->fixed_half);
            if (a == 2)
                mod_dbl(C, w, w);
            else
                mod_mul_small(C, w, w, a);
        } else {
            small_base_pow(C, w, a, m);
        }
    }

    /* the components w^(F/q^f); the one of 2 first: a^((n-1)/2) must be -1 */
    bool euler_ok = fixed_components(S, fullm, gq, hm.n, w, S->s5, fm[0], x);
    if (!euler_ok) {
        a4_why = "fixed base fails Euler";
        mpz_clear(Fp);
        goto done;
    }
    usem[0] = 1;
    mpn_copyi(acc, C->one, k);
    for (int i = 1; i < hm.n; ++i) {
        limb *g = gq + (size_t)i*k;
        mpn_copyi(x, g, k);
        for (int j = 1; j < fm[i]; ++j)
            m_pow_u64(C, x, x, hm.q[i], S->s4);
        usem[i] = 1;
        if (mpn_cmp(x, C->one, k) == 0) {
            if (a4_no_lift || kapm[i] != hm.v[i] || mpn_cmp(g, C->one, k) == 0) {
                usem[i] = 0; /* the base is a q-th power residue: no anchor of full order */
                continue;
            }
            /* anchor of partial order q^j, j < v (only when q^v is below the cap of the
               tested level): x ends at the last power different from 1, for the gcd below */
            mpn_copyi(x, g, k);
            int j = 1;
            for (;;) {
                m_pow_u64(C, y, x, hm.q[i], S->s4);
                if (mpn_cmp(y, C->one, k) == 0)
                    break;
                mpn_copyi(x, y, k);
                j++;
            }
            gapm[i] = hm.v[i] - j;
            kapm[i] = tested_level(hm.q[i], j, &Qm[i]);
        }
        mod_sub(C, y, x, C->one);
        mmul(C, acc, acc, y);
    }
    mpz_from_limbs(t, acc, k);
    mpz_gcd(t, t, n);
    if (mpz_cmp_ui(t, 1) != 0) {
        a4_why = "order of the fixed base differs among the prime factors";
        mpz_clear(Fp);
        goto done;
    }


    if (!a4_counting) {
        int exact = from_orders(n, bits, &hm, usem, gapm, NULL, NULL, NULL);
        if (exact != ORDER_OPEN) {
            verdict = exact;
            a4_why = "exact scalar order classes";
            mpz_clear(Fp);
            goto done;
        }
    }

    /* ---- after a scalar chain: is a separate torus chain worth its cost? */
    if (!have_u0 && tf && hp.n && a4_mode != 1) {
        int R2, r2;
        side_order(&hm, kapm, usem, S->dm);
        ring_credit(S, &hm, kapm, usem, NULL, NULL, NULL, S->D);
        double cs = best_plan(bits, S->D, S->dm, k_target, COST_RING, &R2, &r2);
        ring_credit(S, &hm, kapm, usem, &hp, kapp, usep, S->t1);
        double cj = torus_cost + best_plan(bits, S->t1, S->dm, k_target, COST_RING_JOINT, &R2, &r2);
        if (cj + 0.25 < cs || a4_mode == 2) {
            mpz_divexact(m, S->np1, Fp);
            int st = a4_no_ladder ? LADDER_UNUSABLE : ladder_oriented(C, &u0, tf, m, S->tab[0].e0);
            if (st == LADDER_NONUNIT && bits > 64) {
                /* a word below 2^32 shares a factor with n > 2^64 */
                a4_why = "factor from the trace of the fixed ring element";
                mpz_clear(Fp);
                goto done;
            }
            if (st == LADDER_OK) {
                S->ladder = 1;
            } else {
                /* W = z0^((n+1)/Fp), u0^((n+1)/Fp) = conj(W)^2 / Norm(W) */
                elt W0 = S->v;
                r_pow_fixed(C, &W0, tf, m, S->s1, S->s2);
                r_norm(C, S->s3, &W0);
                from_form(C, S->s4, S->s3);
                mpz_from_limbs(t, S->s4, k);
                if (!mpz_invert(t, t, n)) {
                    a4_why = "fixed ring element is not a unit";
                    mpz_clear(Fp);
                    goto done;
                }
                limbs_from_mpz(S->s4, k, t);
                to_form(C, S->s3, S->s4);
                r_conj(C, &S->r1, &W0);
                r_sqr(C, &S->r1, &S->r1);
                r_scal(C, &u0, S->s3, &S->r1);
            }
            have_u0 = 1;
            S->chain = 2;
        }
    }

    /* ---- torus anchors from the components of u0^((n+1)/Fp) */
    if (have_u0) {
        bq = pool_get(S, 2 * (size_t)hp.n);
        S->tcomp = pool_get(S, 2 * (size_t)hp.n + 6 * (size_t)depth + 6);
        t_components(S, fullp, bq, 0, hp.n, &u0, S->tcomp + 2 * (size_t)hp.n * k);
        mpn_copyi(acc, C->one, k);
        for (int i = 0; i < hp.n; i++) {
            elt g = elt_view(bq, k, (size_t)i), xx = S->r1, yy = S->r2;
            r_copy(C, &xx, &g);
            for (int j = 0; j < fp[i] - 1; j++)
                r_pow_u64(C, &xx, &xx, hp.q[i], &S->r3);
            if (S->chain == 2 && i == 0 && hp.q[i] != 2) {
                r_pow_u64(C, &yy, &xx, hp.q[i], &S->r3);
                if (!torus_identity(C, &yy)) {
                    a4_why = "fixed torus element fails u^(n+1) = 1";
                    mpz_clear(Fp);
                    goto done;
                }
            }
            usep[i] = 1;
            if (hp.q[i] == 2) {
                if (mpn_cmp(xx.e0, C->mone, k) != 0 || !mpn_zero_p(xx.e1, k)) {
                    a4_why = "fixed torus element fails Euler";
                    mpz_clear(Fp);
                    goto done;
                }
                continue;
            }
            if (mpn_cmp(xx.e0, C->one, k) == 0 && mpn_zero_p(xx.e1, k)) {
                if (a4_no_lift || kapp[i] != hp.v[i] || torus_identity(C, &g)) {
                    usep[i] = 0;
                    continue;
                }
                r_copy(C, &xx, &g);
                int j = 1;
                for (;;) {
                    r_pow_u64(C, &yy, &xx, hp.q[i], &S->r3);
                    if (torus_identity(C, &yy))
                        break;
                    r_copy(C, &xx, &yy);
                    j++;
                }
                gapp[i] = hp.v[i] - j;
                kapp[i] = tested_level(hp.q[i], j, &Qp[i]);
            }
            mod_sub(C, y, xx.e0, C->one);
            mmul(C, acc, acc, y);
        }
        mpz_from_limbs(t, acc, k);
        mpz_gcd(t, t, n);
        if (mpz_cmp_ui(t, 1) != 0) {
            a4_why = "order of the fixed torus element differs among the prime factors";
            mpz_clear(Fp);
            goto done;
        }
    } else {
        for (int i = 0; i < hp.n; i++)
            usep[i] = 0;
    }
    mpz_clear(Fp);


    if (have_u0 && !a4_counting) {
        int exact = from_orders(n, bits, &hm, usem, gapm, &hp, usep, gapp);
        if (exact != ORDER_OPEN) {
            verdict = exact;
            a4_why = "exact joint order classes";
            goto done;
        }
    }

    /* ---- final plan with the anchors actually retained */
    side_order(&hm, kapm, usem, S->dm);
    side_order(&hp, kapp, usep, S->dp);
    ring_credit(S, &hm, kapm, usem, &hp, kapp, usep, S->D);
    double ring_cost = have_u0 ? COST_RING_JOINT : COST_RING;
    double cost = best_plan(bits, S->D, S->dm, k_target, ring_cost, &R, &r);
    if (n4 == 1 && S->chain != 1 && mpz_cmp_ui(S->dp, 1) == 0 && !a4_no_dyadic && (long)a == c && hm.v[0] == kapm[0]) {
        /* the square root G of the 2-anchor in R doubles the 2-part of the ring credit */
        int next_R, next_r;
        mpz_mul_2exp(S->t3, S->D, 1);
        double cheaper = best_plan(bits, S->t3, S->dm, k_target, ring_cost, &next_R, &next_r);
        if (next_R >= 0 && (cheaper + 1e-9 < cost || a4_force_dyadic)) {
            S->joint_two = 1;
            R = next_R;
            r = next_r;
            cost = cheaper;
        }
    }
    if (bits >= 512 && !a4_counting && !a4_no_dyadic &&
        n4 == 3 && c == -1 && S->chain == 0 && !have_u0 && mpz_cmp_ui(S->dp, 1) == 0 &&
        !reserved_cubic_profile(n, k_target, &hm, &hp)) {
        int order = keep_half ? 8 : 4;
        int next_R, next_r;
        mpz_mul_2exp(S->t3, S->D, order == 8 ? 2 : 1);
        double quote = best_plan(bits, S->t3, S->dm, k_target, ring_cost, &next_R, &next_r);
        /* Give ordinary first-round learning the full saving from a successful draw
           when comparing. Its conditional credit is kept only on its original route. */
        int fewer = r;
        if (R > 0 && r > 0 && !a4_no_learn)
            select_learning_axis(S, &hm, usem, k_target, R, r, &fewer);
        double learn_quote = R > 0 ? R * ring_cost + fewer * COST_SCALAR : 1e30;
        if (next_R > 0 && quote + 0.25 < learn_quote && quote + 0.25 < cost) {
            S->gaussian_order = order;
            R = next_R;
            r = next_r;
            cost = quote;
        }
    }
    if (bits>=512 && (k_target==128 || k_target==256) && !a4_prime_first &&
        !a4_counting && !a4_mode && !a4_no_trial && !a4_no_sqft3 && !a4_no_fallback &&
        !a4_force_a && !a4_force_t && !a4_bound_override && !a4_no_dyadic && !a4_force_dyadic &&
        !a4_no_lift && !a4_no_ladder && !a4_no_learn && keep_half && residue8==3 && a==2 && c==-1 &&
        S->chain==2 && have_u0 && hp.n>=2 && hp.q[0]==2 && usep[0] && kapp[0]==2) {
        int small_odd=0, all_full=1;
        for (int i=1;i<hp.n;++i) {
            if (!usep[i]) continue;
            if (hp.q[i]<=A4_LINEAR_MAX) small_odd=1;
            if (gapp[i] || kapp[i]!=hp.v[i]) all_full=0;
        }
        if (small_odd && all_full) {
            int next_R,next_r;
            /* The existing torus two-part is four. Replacing it by eight doubles D. */
            mpz_mul_2exp(S->t3,S->D,1);
            double quote=best_plan(bits,S->t3,S->dm,k_target,ring_cost,&next_R,&next_r);
            if (next_R>0 && quote+0.25<cost && quote<=sq_cost) {
                S->merged_eighth=1;
                R=next_R; r=next_r; cost=quote;
            }
        }
    }
    if (R < 0 || cost > sq_cost) {
        if (can_reuse && !joint_first && (keep_half || residue8 == 1 || (residue8 == 5 && a == 2))) {
            saved_alpha = xmalloc((size_t)k * sizeof(limb));
            if (keep_half) {
                /* F=2u, m=(n-1)/F. (n-3)/4=m*(u-1)/2+(m-1)/2. */
                mpz_fdiv_q_2exp(t, F, 2);
                if (mpz_sgn(t)) {
                    m_pow_window(C, &S->W, saved_alpha, w, t);
                    mmul(C, saved_alpha, saved_alpha, S->fixed_half);
                } else {
                    mpn_copyi(saved_alpha, S->fixed_half, k);
                }
            } else {
                int endpoint = residue8 == 1 ? 3 : 2;
                mpn_copyi(saved_alpha, gq, k);
                for (int j = endpoint; j < fm[0]; ++j)
                    mmul(C, saved_alpha, saved_alpha, saved_alpha);
            }
        }
        verdict = A4_FALLBACK;
        a4_why = "anchors too small";
        goto done;
    }
    /* drop the largest primes (the costly discrete logarithms) while the plan stays */
    for (int side = 1; side >= 0; side--) {
        hits_t *h = side ? &hp : &hm;
        int *use = side ? usep : usem;
        for (int i = h->n - 1; i >= 0; i--) {
            if (h->q[i] <= A4_LINEAR_MAX)
                break;
            if (!use[i])
                continue;
            use[i] = 0;
            int R2, r2;
            side_order(&hm, kapm, usem, S->t2);
            ring_credit(S, &hm, kapm, usem, &hp, kapp, usep, S->t3);
            if (S->joint_two || S->gaussian_order || S->merged_eighth)
                mpz_mul_2exp(S->t3, S->t3, S->gaussian_order == 8 ? 2 : 1);
            double c2 = best_plan(bits, S->t3, S->t2, k_target, ring_cost, &R2, &r2);
            if (R2 < 0 || c2 > cost + 1e-9)
                use[i] = 1;
        }
    }
    side_order(&hm, kapm, usem, S->dm);
    side_order(&hp, kapp, usep, S->dp);
    ring_credit(S, &hm, kapm, usem, &hp, kapp, usep, S->D);
    if (S->joint_two || S->gaussian_order || S->merged_eighth)
        mpz_mul_2exp(S->D, S->D, S->gaussian_order == 8 ? 2 : 1);
    cost = best_plan(bits, S->D, S->dm, k_target, ring_cost, &R, &r);
    S->ring_rounds = R;
    S->scalar_rounds = r;
    S->exponent = certified_exponent(bits, S->D, R, S->dm, r);

    /* ---- membership tables */
    for (int i = 0; i < hm.n; i++) {
        if (!usem[i])
            continue;
        anchor_t *A = &S->sa[S->ns++];
        A->q = hm.q[i];
        A->gap = gapm[i];
        A->v = fm[i] - A->gap;
        A->kap = kapm[i];
        A->Q = Qm[i];
        A->projection = A->gap ? fullm[i] : A->Q;
        mpz_mul_ui(S->em, S->em, A->projection);
        anchor_build(S, A, gq + (size_t)i * k, 0, R + r, &slot_used);
        size_t len = strlen(S->sa_str);
        snprintf(S->sa_str + len, sizeof(S->sa_str) - len, "%s%u^%d", len ? "." : "", A->q, A->kap);
        if (A->gap) {
            len = strlen(S->sa_str);
            snprintf(S->sa_str + len, sizeof(S->sa_str) - len, "~%d", A->gap);
        }
    }
    for (int i = 0; i < hp.n; i++) {
        if (!usep[i])
            continue;
        anchor_t *A = &S->ta[S->nt++];
        A->q = hp.q[i];
        A->gap = gapp[i];
        A->v = fp[i] - A->gap;
        A->kap = kapp[i];
        A->Q = Qp[i];
        A->projection = A->gap ? fullp[i] : A->Q;
        mpz_mul_ui(S->ep, S->ep, A->projection);
        anchor_build(S, A, bq + 2 * (size_t)i * k, 1, R, &slot_used);
        size_t len = strlen(S->ta_str);
        snprintf(S->ta_str + len, sizeof(S->ta_str) - len, "%s%u^%d", len ? "." : "", A->q, A->kap);
        if (A->gap) {
            len = strlen(S->ta_str);
            snprintf(S->ta_str + len, sizeof(S->ta_str) - len, "~%d", A->gap);
        }
    }

    /* ---- ring rounds */
    if (S->nt) {
        if (!S->merged_eighth) S->projection=projection_plan(S);
        mpz_mul(S->t1, S->em, S->ep);
        mpz_fdiv_q(S->E, n, S->t1);
    } else {
        mpz_divexact(S->E, S->nm1, S->em);
    }
    if (S->joint_two) {
        if (S->nt || S->sa[0].q != 2 || S->sa[0].kap != hm.v[0])
            die("unexpected dyadic profile");
        if (!setup_joint_root(S, F, hm.v[0], gq)) {
            a4_why = "fixed extension root is not a unit";
            goto done;
        }
        mpz_fdiv_q_2exp(S->E, S->E, 1);
        size_t len = strlen(S->sa_str);
        snprintf(S->sa_str + len, sizeof(S->sa_str)-len, "+J2");
    }
    if (S->merged_eighth) {
        /* fixed_half=2^((m-1)/2), w=2^m and m=(n-1)/F.
           rho=2^((n-3)/4)=fixed_half*w^floor(F/4). */
        mpz_fdiv_q_2exp(S->t1,F,2);
        if (mpz_sgn(S->t1)) {
            m_pow_window(C,&S->W,S->s1,w,S->t1);
            mmul(C,S->joint_inverse,S->fixed_half,S->s1);
        } else {
            mpn_copyi(S->joint_inverse,S->fixed_half,k);
        }
        mod_dbl(C,S->joint_inverse,S->joint_inverse);
        mmul(C,S->s1,S->joint_inverse,S->joint_inverse);
        mod_dbl(C,S->s2,C->mone);
        if (!limbs_eq(C,S->s1,S->s2)) {
            a4_why="fixed merged Gaussian root";
            goto done;
        }
        if (S->nt<2 || S->ta[0].q!=2 || S->ta[0].kap!=2 || mpz_fdiv_ui(S->ep,8)!=4)
            die("unexpected joint Gaussian torus denominator");
        mpz_fdiv_q_2exp(S->joint_odd,S->ep,2);
        mpz_fdiv_q_2exp(S->joint_odd_half,S->joint_odd,1);
        S->merge_norm=pool_get(S,1);
        size_t len=strlen(S->sa_str);
        snprintf(S->sa_str+len,sizeof(S->sa_str)-len,"+G8T");
    }
    if (S->gaussian_order) {
        if (S->nt || C->c != -1 || !S->ns || S->sa[0].q != 2 || S->sa[0].kap != 1)
            die("unexpected Gaussian profile");
        if (!gaussian_setup(S, F)) {
            a4_why = "fixed Gaussian root";
            goto done;
        }
        size_t len = strlen(S->sa_str);
        snprintf(S->sa_str + len, sizeof(S->sa_str)-len, "+G%d", S->gaussian_order);
    }
    int fewer = r, acquired = 0;
    unsigned q = (S->joint_two || S->gaussian_order || a4_no_learn) ? 0 : select_learning_axis(S, &hm, usem, k_target, R, r, &fewer);
    if (q) {
        S->learn_now = q;
        mpz_divexact_ui(S->E, S->E, q);
        /* The scalar rounds run with the tested order dm (r rounds) or, if the first ring
           round yields an anchor at q, with dm q (fewer rounds).  The bound holds with the
           smaller of the two exponents whatever the first witness is (PROOF-v2.md). */
        mpz_mul_ui(S->t2, S->dm, q);
        long with_q = certified_exponent(bits, S->D, R, S->t2, fewer);
        if (with_q < S->exponent)
            S->exponent = with_q;
    }
    if (a4_counting) {
        a4_count(S, R, r, fewer, q, &slot_used);
        verdict = A4_COUNTED;
        goto done;
    }
    for (int i = 0; i < R; i++) {
        if (!ring_round(S))
            goto done;
        if (S->learn_now) {
            S->learn_now = 0;
            mpz_mul_ui(S->E, S->E, q);
            acquired = learned_order(S, q);
            if (acquired < 0) {
                a4_why = "learned order differs among prime factors";
                goto done;
            }
        }
    }
    if (acquired) {
        r = fewer;
        S->scalar_rounds = r;
        mpz_mul_ui(S->dm, S->dm, q);
        mpz_mul_ui(S->em, S->em, q);
        if (r) {
            anchor_t *axis = &S->sa[S->ns++];
            axis->q = q;
            axis->v = axis->kap = 1;
            axis->Q = axis->projection = q;
            anchor_build(S, axis, S->learn_root, 0, r, &slot_used);
        }
    }
    if (q) {
        size_t len = strlen(S->sa_str);
        snprintf(S->sa_str + len, sizeof(S->sa_str)-len, "+L%u.%d", q, acquired);
    }
    /* ---- scalar rounds */
    mpz_divexact(S->Es, S->nm1, S->em);
    int cubic_miss = r, cubic_hit = r;
    if (bits >= 512 && r >= 2 && !a4_no_learn && !mpz_divisible_ui_p(S->em, 3) &&
        mpz_fits_ulong_p(S->em) && mpz_divisible_ui_p(S->Es, 3) &&
        !mpz_divisible_ui_p(S->Es, 9)) {
        while (cubic_miss > 1 && cubic_exponent(bits, S->D, R, S->dm, cubic_miss-1, 0) >= k_target)
            --cubic_miss;
        cubic_hit = cubic_miss;
        while (cubic_hit > 1 && cubic_exponent(bits, S->D, R, S->dm, 1, cubic_hit-2) >= k_target)
            --cubic_hit;
    }
    if (cubic_hit < r) {
        mpz_divexact_ui(S->Es, S->Es, 3);
        int have_root = 0;
        r = cubic_miss;
        for (int i=0; i<r; ++i) {
            int nontrivial;
            if (!cubic_scalar_round(S, have_root, &nontrivial)) {
                a4_why = "scalar cubic order";
                goto done;
            }
            if (i == 0) {
                have_root = nontrivial;
                if (have_root) r = cubic_hit;
            }
        }
        size_t len = strlen(S->sa_str);
        snprintf(S->sa_str+len, sizeof(S->sa_str)-len, "+C3.%d", have_root);
        S->scalar_rounds = r;
        S->exponent = k_target;
    } else {
        for (int i = 0; i < r; i++)
            if (!scalar_round(S))
                goto done;
    }
    verdict = A4_PROBABLE;
    a4_why = "";

done:
    out->verdict = verdict;
    out->why = a4_why;
    out->exponent = S->exponent;
    out->ring_rounds = S->ring_rounds;
    out->scalar_rounds = S->scalar_rounds;
    out->ns = S->ns;
    out->nt = S->nt;
    out->mul = C->cnt_mul;
    out->sqr = C->cnt_sqr;
    out->redc = C->cnt_redc;
    out->dlp_steps = S->dlp_steps;
    out->chain = S->chain;
    out->ladder = S->ladder;
    out->tfix = (unsigned long)S->tfix;
    if (verdict != A4_COMPOSITE) {
        gmp_snprintf(out->dm, sizeof(out->dm), "%Zd", S->dm);
        gmp_snprintf(out->dp, sizeof(out->dp), "%Zd", S->dp);
        gmp_snprintf(out->D, sizeof(out->D), "%Zd", S->D);
        snprintf(out->sa, sizeof(out->sa), "%s", S->sa_str);
        snprintf(out->ta, sizeof(out->ta), "%s", S->ta_str);
    }
    mpz_clear(F);
    mpz_clear(m);
    mpz_clear(t);
    projection_clear(S->projection);
    free(S->pool);
    free(S->slots);
    ctx_clear(&S->C);
    mpz_clears(S->n, S->nm1, S->np1, S->dm, S->dp, S->em, S->ep, S->joint_odd, S->joint_odd_half, S->D, S->E, S->Es, S->t1, S->t2, S->t3, NULL);
    free(S);
    if (verdict == A4_FALLBACK && !a4_counting) {
        unsigned long m1 = 0, s1 = 0, r1 = 0;
        int ok;
        if (!a4_no_sqft3 && mpz_cmp_ui(n, 200) > 0) {
            /* anchors too small on both sides: the published test SQFT3 */
            int tt = sqft3_rounds(k_target);
            ok = sqft3_from_fixed(n, tt, &m1, &s1, &r1, saved_alpha, c, 0, NULL);
            free(saved_alpha);
            out->exponent = (long)floor(tt * log2(331776.0) - 4.0);
            out->ring_rounds = tt;
            out->scalar_rounds = 0;
            out->why = "sqft3 (anchors too small)";
        } else {
            int rr = (k_target + 1) / 2;
            ok = mr_rounds(n, rr, &m1, &s1, &r1);
            out->exponent = 2 * rr;
            out->ring_rounds = 0;
            out->scalar_rounds = rr;
            out->why = "miller-rabin (anchors too small)";
        }
        out->mul += m1;
        out->sqr += s1;
        out->redc += r1;
        out->fallback = 1;
        return out->verdict = ok ? A4_PROBABLE : A4_COMPOSITE;
    }
    return verdict;
}

/* ================================================================== driver */

static double now_seconds(void)
{
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (double)ts.tv_sec + 1e-9 * (double)ts.tv_nsec;
}

static const char *verdict_name(int v)
{
    return v == A4_PRIME ? "prime" : v == A4_PROBABLE ? "probable-prime" : "composite";
}

static int cmp_dbl(const void *a, const void *b)
{
    double x = *(const double *)a, y = *(const double *)b;
    return (x > y) - (x < y);
}

/* Four separate decisions per repetition, each timed from setup through return.
   The complete Miller-Rabin call normally stops at its first witness. */
static int run_bench(const char *file, int reps, int k_target, int full)
{
    FILE *f = fopen(file, "r");
    if (!f)
        die("cannot open input file");
    char *line = NULL;
    size_t cap = 0;
    mpz_t n;
    mpz_init(n);
    int sq_rounds = sqft3_rounds(k_target), half = (k_target + 1) / 2;
    double *ta = xmalloc(sizeof(double) * (size_t)reps), *tm = xmalloc(sizeof(double) * (size_t)reps),
           *tq = xmalloc(sizeof(double) * (size_t)reps), *tf = xmalloc(sizeof(double) * (size_t)reps);
    int first = 1, index = 0;
    double full_sum = 0, full_min = 1e30, full_max = 0;
    int full_n = 0;
    while (getline(&line, &cap, f) > 0) {
        if (line[0] == '#' || line[0] == '\n')
            continue;
        if (mpz_set_str(n, line, 10) != 0)
            continue;
        if (first) {
            printf("# coins: %s; order of work: %s\n", a4_os_random ? "OS generator" : "seeded",
                   a4_prime_first ? "prime expected (-P)" : "default");
            puts("# MR timing: separate one-round and full-target decisions, both measured");
            printf("# bits a4_ms mr1_ms a4/mr1 mr%d_ms sqft3x%d_ms sqft3/a4 mr/a4 exponent ring scalar ns nt dm dp verdict\n", half,
                   sq_rounds);
            first = 0;
        }
        a4_result_t Rr;
        int mr_ok = 1, sq_ok = 1, a4_verdict = -1, same = 1;
        for (int i = 0; i < reps; i++) {
            for (int j = 0; j < 4; j++) {
                int which = (i % 4 + j) % 4;
                double t0 = now_seconds();
                if (which == 0) {
                    a4_decide(n, k_target, &Rr);
                    ta[i] = now_seconds() - t0;
                    if (a4_verdict >= 0 && a4_verdict != Rr.verdict)
                        same = 0;
                    a4_verdict = Rr.verdict;
                } else if (which == 1) {
                    mr_rounds(n, 1, NULL, NULL, NULL);
                    tm[i] = now_seconds() - t0;
                } else if (which == 2) {
                    sq_ok &= sqft3_os(n, sq_rounds, NULL, NULL, NULL);
                    tq[i] = now_seconds() - t0;
                } else {
                    mr_ok &= mr_rounds(n, half, NULL, NULL, NULL);
                    tf[i] = now_seconds() - t0;
                }
            }
        }
        qsort(ta, (size_t)reps, sizeof(double), cmp_dbl);
        qsort(tm, (size_t)reps, sizeof(double), cmp_dbl);
        qsort(tq, (size_t)reps, sizeof(double), cmp_dbl);
        qsort(tf, (size_t)reps, sizeof(double), cmp_dbl);
        double a = ta[reps / 2], m1 = tm[reps / 2], q = tq[reps / 2], mr = tf[reps / 2];
        printf("%5d %9.4f %8.4f %6.2f %9.3f %9.3f %6.2f %6.2f  %ld %d %d %d %d %s %s %s%s%s%s\n", Rr.bits, a * 1e3, m1 * 1e3,
               a / m1, mr * 1e3, q * 1e3, q / a, mr / a, Rr.exponent, Rr.ring_rounds, Rr.scalar_rounds,
               Rr.ns, Rr.nt, Rr.dm[0] ? Rr.dm : "-", Rr.dp[0] ? Rr.dp : "-", verdict_name(Rr.verdict),
               mr_ok ? "" : " MR:composite", sq_ok ? "" : " SQFT3:composite", same ? "" : " A4:verdicts-differ");
        if (index < full && a4_verdict != A4_COMPOSITE && mr_ok && sq_ok && same) {
            double ratio = mr / (m1 * half);
            full_sum += ratio;
            full_n++;
            if (ratio < full_min)
                full_min = ratio;
            if (ratio > full_max)
                full_max = ratio;
        }
        index++;
        fflush(stdout);
    }
    if (full_n)
        printf("# complete Miller-Rabin decision of %d rounds on %d accepted inputs in the requested prefix: measured / (%d x mr1) mean %.4f min %.4f max %.4f\n",
               half, full_n, half, full_sum / full_n, full_min, full_max);
    free(ta);
    free(tm);
    free(tq);
    free(tf);
    free(line);
    mpz_clear(n);
    fclose(f);
    return 0;
}

static int run_selftest(void);

static int parse_bench_count(const char *text, int minimum)
{
    int value = 0;
    if (!*text)
        die("bench count must be decimal digits");
    for (const char *p = text; *p; ++p) {
        if (*p < '0' || *p > '9' || value > (INT_MAX - (*p - '0')) / 10)
            die("bench count must be decimal digits in range");
        value = 10 * value + (*p - '0');
    }
    if (value < minimum)
        die("bench REPS must be positive");
    return value;
}

static int parse_target_bits(const char *text)
{
    unsigned bits = 0;
    for (const char *p = text; *p; ++p) {
        if (*p < '0' || *p > '9')
            die("target exponent must be decimal digits from 1 to 4096");
        bits = 10 * bits + (unsigned)(*p - '0');
        if (bits > 4096)
            die("target exponent out of range");
    }
    if (bits == 0)
        die("target exponent out of range");
    return (int)bits;
}

int main(int argc, char **argv)
{
    if (argc==2 && (!strcmp(argv[1],"--help") || !strcmp(argv[1],"-h"))) {
        puts("Usage: gaussian [-k K] [-v] [N ...]");
        puts("Default Gaussian fifth test: at K=128 use base 2 and 3 for fixed eighth/cubic roots; at K=256 acquire the eighth root on the first round.");
        puts("It requires 512+ bits, N=59 mod 120, and screened smooth parts 2 and 60 for N-1 and N+1.");
        puts("Verbose a=-3 is the Gaussian cubic Euler equivalent. At K=128 power-bases=2,3, at K=256 power-base=3.");
        puts("On the Gaussian route it first checks the coprime factor shapes AB < 8.");
        puts("Other inputs use the corrected A4 selector.");
        return 0;
    }
    int k_target = 128, i = 1;
    for (; i < argc; i++) {
        if (!strcmp(argv[i], "-k") && i + 1 < argc)
            k_target = parse_target_bits(argv[++i]);
        else if (!strcmp(argv[i], "-v"))
            a4_verbose = 1;
        else if (!strcmp(argv[i], "-B") && i + 1 < argc)
            a4_bound_override = (uint32_t)strtoul(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "-S"))
            a4_mode = 1;
        else if (!strcmp(argv[i], "-J"))
            a4_mode = 2;
        else if (!strcmp(argv[i], "--seeded"))
            a4_os_random = 0;
        else if (!strcmp(argv[i], "--no-sqft3"))
            a4_no_sqft3 = 1;
        else if (!strcmp(argv[i], "--no-trial"))
            a4_no_trial = 1;
        else if (!strcmp(argv[i], "-P"))
            a4_prime_first = 1;
        else if (!strcmp(argv[i], "--no-lift"))
            a4_no_lift = 1;
        else if (!strcmp(argv[i], "--no-dyadic"))
            a4_no_dyadic = 1;
        else if (!strcmp(argv[i], "--no-learn"))
            a4_no_learn = 1;
        else if (!strcmp(argv[i], "--no-ladder"))
            a4_no_ladder = 1;
        else if (!strcmp(argv[i], "-a") && i + 1 < argc)
            a4_force_a = (uint32_t)strtoul(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "-t") && i + 1 < argc)
            a4_force_t = (uint32_t)strtoul(argv[++i], NULL, 10);
        else if (!strcmp(argv[i], "--all-bases"))
            a4_count_all = 1;
        else if (!strcmp(argv[i], "--no-fallback"))
            a4_no_fallback = 1;
        else if (!strcmp(argv[i], "--force-dyadic"))
            a4_force_dyadic = 1;
        else if (!strcmp(argv[i], "--probe"))
            a4_probe = 1;
        else if (!strcmp(argv[i], "--base-limit") && i + 1 < argc)
            a4_base_limit = strtoul(argv[++i], NULL, 10);
        else
            break;
    }
    if (i < argc && !strcmp(argv[i], "selftest"))
        return run_selftest();
    if (i < argc && !strcmp(argv[i], "bench")) {
        if (argc - i < 3 || argc - i > 4)
            die("usage: bench FILE REPS [FULL]");
        int reps = parse_bench_count(argv[i + 2], 1);
        int full = argc - i == 4 ? parse_bench_count(argv[i + 3], 0) : 0;
        return run_bench(argv[i + 1], reps, k_target, full);
    }
    mpz_t n;
    mpz_init(n);
    if (i + 1 < argc && !strcmp(argv[i], "count")) {
        /* exact acceptance counts; one line per modulus (ref/check_counts.py reads them) */
        a4_counting = 1;
        a4_os_random = 0;
        for (i++; i < argc; i++) {
            if (mpz_set_str(n, argv[i], 10) != 0 || mpz_sgn(n) < 0 || mpz_sizeinbase(n, 2) > 24) {
                fprintf(stderr, "count: integer below 2^24 expected\n");
                return 2;
            }
            unsigned long alast = 0;
            if (a4_count_all && mpz_cmp_ui(n, 1) > 0)
                alast = mpz_cmp_ui(n, 4096) < 0 ? mpz_get_ui(n) - 1 : 4095;
            if (alast > a4_base_limit)
                alast = a4_base_limit;
            for (unsigned long af = a4_count_all ? 2 : 0; af <= alast; af++) {
                if (a4_count_all) {
                    if (mpz_ui_kronecker(af, n) != -1)
                        continue;
                    a4_force_a = (uint32_t)af;
                }
                a4_result_t Rr;
                int v = a4_decide(n, k_target, &Rr);
                if (v != A4_COUNTED)
                    gmp_printf("n=%Zd a=%u verdict=%s why=%s\n", n, Rr.a,
                               v == A4_FALLBACK ? "fallback" : v == A4_SKIPPED ? "skipped" : verdict_name(v),
                               Rr.why[0] ? Rr.why : "-");
            }
        }
        mpz_clear(n);
        return 0;
    }
    char *line = NULL;
    size_t cap = 0;
    int from_stdin = i >= argc;
    for (;;) {
        const char *src;
        if (from_stdin) {
            if (getline(&line, &cap, stdin) <= 0)
                break;
            src = line;
            line[strcspn(line, "\r\n")] = 0;
            if (!*src)
                continue;
        } else {
            if (i >= argc)
                break;
            src = argv[i++];
        }
        if (mpz_set_str(n, src, 10) != 0 || mpz_sgn(n) < 0) {
            fprintf(stderr, "invalid integer\n");
            free(line);
            mpz_clear(n);
            return 2;
        }
        a4_result_t Rr;
        double t0 = now_seconds();
        a4_decide(n, k_target, &Rr);
        double t1 = now_seconds();
        if (Rr.verdict == A4_TOO_LARGE || Rr.verdict == A4_SKIPPED) {
            fprintf(stderr, "%s\n", Rr.verdict == A4_TOO_LARGE ? "input larger than 2^26 bits" : Rr.why);
            free(line);
            mpz_clear(n);
            return 2;
        }
        printf("%s", verdict_name(Rr.verdict));
        if (Rr.verdict == A4_PROBABLE && a4_os_random)
            printf(" error<=2^-%ld", Rr.exponent);
        else if (Rr.verdict == A4_PROBABLE)
            printf(" seeded-coins-no-certified-bound plan-exponent=%ld", Rr.exponent);
        if (a4_verbose)
            printf(" bits=%d a=%ld c=%ld chain=%s t=%lu sa=%s ta=%s dm=%s dp=%s D=%s ring=%d scalar=%d fallback=%d trunc=%d "
                   "mul=%lu sqr=%lu redc=%lu dlp=%lu time_ns=%.0f why=%s",
                   Rr.bits, Rr.gaussian3 ? -3L : (long)Rr.a, Rr.c,
                   Rr.chain == 1 ? "ring" : Rr.chain == 2 ? (Rr.ladder ? "scalar+ladder" : "scalar+torus") : "scalar", Rr.tfix,
                   Rr.sa[0] ? Rr.sa : "-", Rr.ta[0] ? Rr.ta : "-", Rr.dm[0] ? Rr.dm : "-", Rr.dp[0] ? Rr.dp : "-",
                   Rr.D[0] ? Rr.D : "-", Rr.ring_rounds, Rr.scalar_rounds, Rr.fallback, Rr.trunc, Rr.mul, Rr.sqr, Rr.redc,
                   Rr.dlp_steps, (t1 - t0) * 1e9, Rr.why[0] ? Rr.why : "-");
        if (a4_verbose && Rr.gaussian3) printf(Rr.exponent==128 ? " power-bases=2,3" : " power-base=3");
        printf("\n");
    }
    free(line);
    mpz_clear(n);
    return 0;
}

/* ================================================================== self test */

/* the trace ladder against the chain in R on one modulus; 1 = equal, 0 = different,
   -1 = not comparable (a word divisor or the norm of the chain is not a unit) */
static int selftest_ladder(const mpz_t n, long c, limb t, const mpz_t e)
{
    ctx_t C;
    ctx_init(&C, n, c);
    mp_size_t k = C.k;
    limb *buf = xmalloc(sizeof(limb) * (size_t)(16 * k));
    elt lad = {buf, buf + k}, W = {buf + 2 * k, buf + 3 * k}, ref = {buf + 4 * k, buf + 5 * k}, tmp = {buf + 6 * k, buf + 7 * k};
    limb *s1 = buf + 8 * k, *s2 = buf + 9 * k;
    int res = -1;
    mpz_t x;
    mpz_init(x);
    if (ladder_oriented(&C, &lad, t, e, buf + 10 * k) == LADDER_OK) {
        r_pow_fixed(&C, &W, t, e, s1, s2);
        r_norm(&C, s1, &W);
        from_form(&C, s2, s1);
        mpz_from_limbs(x, s2, k);
        if (mpz_invert(x, x, n)) {
            limbs_from_mpz(s2, k, x);
            to_form(&C, s1, s2);
            r_conj(&C, &tmp, &W);
            r_sqr(&C, &tmp, &tmp);
            r_scal(&C, &ref, s1, &tmp);
            res = r_eq(&C, &ref, &lad);
        }
    }
    mpz_clear(x);
    free(buf);
    ctx_clear(&C);
    return res;
}

static int run_selftest(void)
{
    a4_os_random = 0;
    int bad = 0;
    mpz_t n, e;
    mpz_init(n);
    mpz_init(e);

    /* 1. the compile-time prime table against a sieve */
    {
        unsigned char *sv = calloc(A4_TABLE_LIMIT + 1, 1);
        if (!sv)
            die("out of memory");
        for (uint64_t i = 3; i * i <= A4_TABLE_LIMIT; i += 2)
            if (!sv[i])
                for (uint64_t j = i * i; j <= A4_TABLE_LIMIT; j += 2 * i)
                    sv[j] = 1;
        pit_t it;
        pit_start(&it);
        uint32_t count = 0;
        int ok = 1;
        for (uint32_t x = 3; x <= A4_TABLE_LIMIT; x += 2) {
            if (sv[x])
                continue;
            if (count && !pit_next(&it))
                ok = 0;
            if (it.p != x)
                ok = 0;
            count++;
        }
        if (pit_next(&it) || count != A4_ODD_PRIMES)
            ok = 0;
        free(sv);
        if (!ok) {
            printf("FAIL prime table\n");
            bad++;
        }
    }

    /* 2. the ladder for the torus chain against the chain in R: random odd moduli of many
       sizes (prime or not), the three kinds of discriminant, several fixed elements */
    {
        rng_t g = {0x13198A2E03707344ULL};
        long equal = 0, skipped = 0;
        static const int sizes[] = {8, 13, 24, 31, 33, 63, 64, 65, 127, 128, 129, 255, 384, 521, 1024, 2048};
        for (unsigned si = 0; si < sizeof(sizes) / sizeof(sizes[0]); si++)
            for (int rep = 0; rep < (sizes[si] <= 129 ? 400 : 40); rep++) {
                int bits = sizes[si];
                mpz_set_ui(n, 0);
                for (int w = 0; w < (bits + 63) / 64; w++) {
                    mpz_mul_2exp(n, n, 64);
                    mpz_add_ui(n, n, rng_next(&g));
                }
                mpz_fdiv_r_2exp(n, n, (mp_bitcnt_t)bits);
                mpz_setbit(n, (mp_bitcnt_t)bits - 1);
                mpz_setbit(n, 0);
                unsigned r8 = (unsigned)(mpz_getlimbn(n, 0) & 7);
                long c = (r8 & 3) == 3 ? -1 : r8 == 5 ? 2 : (long)(3 + rng_next(&g) % 40);
                limb t = (limb)(1 + rng_next(&g) % 60);
                if (c == -1 && t == 1)
                    t = 2;
                if ((long)(t * t) == c)
                    t++;
                mpz_set_ui(e, 0);
                for (int w = 0; w < (bits + 63) / 64; w++) {
                    mpz_mul_2exp(e, e, 64);
                    mpz_add_ui(e, e, rng_next(&g));
                }
                mpz_fdiv_r_2exp(e, e, (mp_bitcnt_t)(1 + rng_next(&g) % (unsigned)bits));
                mpz_add_ui(e, e, 1 + rng_next(&g) % 5);
                int res = selftest_ladder(n, c, t, e);
                if (res == 1) {
                    equal++;
                } else if (res < 0) {
                    skipped++;
                } else {
                    gmp_printf("FAIL ladder: n=%Zd c=%ld t=%lu e=%Zd\n", n, c, (unsigned long)t, e);
                    bad++;
                }
            }
        printf("ladder: %ld powers equal to the chain in R, %ld not comparable\n", equal, skipped);
        if (equal < 1500) {
            printf("FAIL ladder: too few comparable cases\n");
            bad++;
        }
    }

    /* 3. every odd n below 10^5 against trial division, no trial division inside; three
       modes, both orders of work, each refinement switched off in turn; seeded coins.
       Primes must always pass; each composite passes with probability at most 2^-40. */
    static const struct {
        int mode, prime_first, no_lift, no_dyadic, no_learn, no_ladder;
        const char *name;
    } CFG[] = {
        {0, 0, 0, 0, 0, 0, "default"},    {1, 0, 0, 0, 0, 0, "-S"},          {2, 0, 0, 0, 0, 0, "-J"},
        {0, 1, 0, 0, 0, 0, "-P"},         {2, 1, 0, 0, 0, 0, "-P -J"},       {0, 0, 1, 0, 0, 0, "--no-lift"},
        {0, 0, 0, 1, 0, 0, "--no-dyadic"}, {0, 0, 0, 0, 1, 0, "--no-learn"},  {2, 0, 0, 0, 0, 1, "-J --no-ladder"},
        {0, 0, 1, 1, 1, 1, "all off"},
    };
    {
        a4_result_t proved;
        mpz_set_ui(n, 8650753);
        a4_decide(n, 1216, &proved);
        if (proved.verdict != A4_PRIME || !strstr(proved.why, "order classes")) {
            printf("FAIL exact order fixture\n");
            ++bad;
        } else {
            printf("exact order fixture: prime 8650753\n");
        }
    }
    /* Run the full original round suite without the exact shortcut. */
    selftest_anchored_rounds_only = true;
    a4_no_trial = 1;
    a4_bound_override = 64;
    for (unsigned ci = 0; ci < sizeof(CFG) / sizeof(CFG[0]); ci++) {
        a4_mode = CFG[ci].mode;
        a4_prime_first = CFG[ci].prime_first;
        a4_no_lift = CFG[ci].no_lift;
        a4_no_dyadic = CFG[ci].no_dyadic;
        a4_no_learn = CFG[ci].no_learn;
        a4_no_ladder = CFG[ci].no_ladder;
        long accepted_composites = 0, primes = 0, lifted = 0, dyadic = 0, learnt = 0, ladders = 0, torus = 0;
        for (unsigned long x = 3; x < 100000; x += 2) {
            int prime = 1;
            for (unsigned long p = 3; p * p <= x; p += 2)
                if (x % p == 0) {
                    prime = 0;
                    break;
                }
            mpz_set_ui(n, x);
            a4_result_t Rr;
            a4_decide(n, 40, &Rr);
            int says = Rr.verdict == A4_PROBABLE || Rr.verdict == A4_PRIME;
            if (prime && !says) {
                printf("FAIL %s: prime %lu rejected (%s)\n", CFG[ci].name, x, Rr.why);
                bad++;
            }
            if (!prime && says)
                accepted_composites++;
            if (prime && Rr.verdict == A4_PROBABLE && !Rr.fallback) {
                primes++;
                if (Rr.exponent < 40) {
                    printf("FAIL %s: prime %lu exponent %ld\n", CFG[ci].name, x, Rr.exponent);
                    bad++;
                }
                lifted += strchr(Rr.sa, '~') != NULL || strchr(Rr.ta, '~') != NULL;
                dyadic += strstr(Rr.sa, "+J2") != NULL;
                learnt += strstr(Rr.sa, "+L") != NULL;
                ladders += Rr.ladder;
                torus += Rr.nt > 0;
            }
        }
        if (accepted_composites) {
            printf("FAIL %s: %ld composites accepted\n", CFG[ci].name, accepted_composites);
            bad++;
        }
        printf("%-15s primes by the anchored rounds %ld: lifted %ld, 2-part doubled %ld, learning %ld, torus %ld (ladder %ld)\n",
               CFG[ci].name, primes, lifted, dyadic, learnt, torus, ladders);
    }
    selftest_anchored_rounds_only = false;
    a4_mode = 0;
    a4_prime_first = a4_no_lift = a4_no_dyadic = a4_no_learn = a4_no_ladder = 0;
    a4_bound_override = 0;
    a4_no_trial = 0;
    printf("selftest: %s\n", bad ? "FAILED" : "ok");
    mpz_clear(n);
    mpz_clear(e);
    return bad != 0;
}
