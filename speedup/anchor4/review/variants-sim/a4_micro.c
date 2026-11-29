/*
 * a4.c -- anchored primality test "A4"
 *
 * Decision for one odd integer n with a certified one-sided error: a prime is never
 * rejected; a fixed composite is reported "probable-prime" with probability at most
 * 2^-e, where e is the exponent printed with the verdict (e >= the requested k).
 *
 * Outline (details and proofs: PROOF.md; ref/ holds the reference pieces in Python and
 * the exhaustive checks of the counting lemmas)
 *
 *   1. trial division; the same pass lists the small primes of n-1 and n+1
 *   2. fixed scalar chain: a = least prime with (a/n) = -1, w = a^((n-1)/F).  Its
 *      prime-power components give elements of exact order q^v modulo every prime
 *      divisor of n ("anchors"), or prove n composite
 *   3. optional fixed torus chain: the same for the norm-one group of
 *      R = (Z/n)[X]/(X^2 - c), from the fixed element t + X
 *   4. ring rounds: z uniform among the units of R whose norm has Jacobi symbol -1;
 *      z^n = conj(z) and the projections of z lie in the anchored cyclic groups
 *   5. scalar rounds: b uniform; b^(n-1) = 1 and its projections lie in the anchored
 *      cyclic groups
 *
 * The long powers use the scalar Montgomery kernel of the reference SQFT3
 * implementation (same file, same compiler flags), so that operation counts and
 * timings are directly comparable with Miller-Rabin and SQFT3 in that arithmetic.
 *
 * Usage:  a4 [-k 128] [-v] [N ...]          decide decimal integers (stdin if none)
 *         a4 [-k 128] bench FILE REPS       time A4, Miller-Rabin and SQFT3 per line
 *         a4 selftest
 * Options for experiments: -B bound, -S (scalar side only), -J (always both sides),
 *         --no-sqft3 (never hand over to SQFT3), --no-trial (keep going when a small
 *         prime divides n: exercises the algebra on small composites),
 *         --seeded (reproducible coins; the error bound needs the OS generator)
 */
#define main a4_kernel_unused_main
#include "../../../../grhprime/notes/frobenius/sqft3_fast.c"
#undef main

#include <math.h>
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

static uint32_t *g_prime;
static size_t g_nprime;
static uint32_t g_prime_limit;
static uint64_t *g_group;       /* products of consecutive odd primes below 2^64 */
static uint32_t *g_group_first; /* index of the first prime of each group */
static size_t g_ngroup;

static void primes_init(uint32_t limit)
{
    if (limit <= g_prime_limit)
        return;
    free(g_prime);
    free(g_group);
    free(g_group_first);
    unsigned char *s = calloc((size_t)limit + 1, 1);
    if (!s)
        die("out of memory");
    size_t cnt = 0;
    for (uint64_t i = 2; i <= limit; i++) {
        if (s[i])
            continue;
        cnt++;
        for (uint64_t j = i * i; j <= limit; j += i)
            s[j] = 1;
    }
    g_prime = xmalloc(cnt * sizeof(uint32_t));
    g_nprime = 0;
    for (uint64_t i = 2; i <= limit; i++)
        if (!s[i])
            g_prime[g_nprime++] = (uint32_t)i;
    free(s);
    g_group = xmalloc(cnt * sizeof(uint64_t));
    g_group_first = xmalloc((cnt + 1) * sizeof(uint32_t));
    g_ngroup = 0;
    size_t i = 1; /* skip 2 */
    while (i < g_nprime) {
        uint64_t prod = 1;
        g_group_first[g_ngroup] = (uint32_t)i;
        while (i < g_nprime && prod <= UINT64_MAX / g_prime[i])
            prod *= g_prime[i++];
        g_group[g_ngroup++] = prod;
    }
    g_group_first[g_ngroup] = (uint32_t)g_nprime;
    g_prime_limit = limit;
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
    int v;      /* q^v exactly divides n-1 (scalar) or n+1 (torus) */
    int kap;    /* tested level, 1..v */
    uint64_t Q; /* q^kap */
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

typedef struct {
    mpz_t n, nm1, np1, dm, dp, D, E, t1, t2, t3;
    ctx_t C;
    long c;
    uint32_t a;
    limb tfix;          /* fixed ring element t + X */
    int bits;
    int ns, nt;         /* anchors in use on each side */
    anchor_t sa[A4_MAX_ANCHOR], ta[A4_MAX_ANCHOR];
    int ring_rounds, scalar_rounds;
    long exponent;
    limb *pool;         /* all residues */
    size_t pool_used, pool_cap;
    uint32_t *slots;
    spow_t W;
    limb *s1, *s2, *s3, *s4, *s5, *s6, *comp;
    elt z, v, A, B, U, r1, r2, r3, tab[128];
    limb *tcomp;
    unsigned long dlp_steps;
    int chain;
    char sa_str[400], ta_str[400];
} a4_t;

enum { A4_COMPOSITE = 0, A4_PRIME = 1, A4_PROBABLE = 2, A4_FALLBACK = 3 };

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

/* Y = b^((n-1)/dm): membership at every scalar anchor (implies b^(n-1) = 1) */
static bool scalar_membership(a4_t *S, const limb *Y, int primitive2)
{
    if (!S->ns)
        return true;
    uint64_t e[A4_MAX_ANCHOR];
    for (int i = 0; i < S->ns; i++)
        e[i] = S->sa[i].Q;
    s_components(S, e, S->comp, 0, S->ns, Y, S->s5);
    for (int i = 0; i < S->ns; i++)
        if (!s_member(S, &S->sa[i], S->comp + (size_t)i * S->C.k, primitive2 && S->sa[i].q == 2))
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
        if (c) {
            elt hi = elt_view(A->hinv, k, (size_t)i);
            r_pow_u64(C, &e, &hi, (uint64_t)c, &S->r3);
            r_mul(C, &cur, &cur, &e);
        }
    }
    return mpn_cmp(cur.e0, C->one, k) == 0 && mpn_zero_p(cur.e1, k);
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
#define COST_TORUS_CHAIN 2.15 /* separate ring chain for the torus side */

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
            if (approx_exponent(bits, lD, R, ld, r) >= k_target + 1e-6 &&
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
static int sqft3_os(const mpz_t n, int t, unsigned long *cm, unsigned long *cs, unsigned long *cr)
{
    for (unsigned j = 0; j < sizeof(PRIMES200) / sizeof(PRIMES200[0]); j++)
        if (mpz_divisible_ui_p(n, PRIMES200[j]))
            return 0;
    long c;
    limb r8 = mpz_getlimbn(n, 0) & 7;
    if ((r8 & 3) == 3) {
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
    int res = mr2_run(&C, alpha, &eps);
    if (!res) {
        round_t P;
        round_init(&C, &P, &eps);
        r_set_one(&C, &st);
        for (int r = 0; r < t && !res; r++) {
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
            int code = round_eval(&C, &P, &z, &st, 1, r + 1 < t, &out, &i, NULL);
            if (code != C_PASS)
                res = code;
            else if (r + 1 < t)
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
    return res == 0;
}

/* ================================================================== the decision */

typedef struct {
    int verdict;
    long exponent;
    int ring_rounds, scalar_rounds, ns, nt, bits;
    uint32_t a;
    long c;
    char dm[120], dp[120];
    const char *why;
    int fallback;
    int chain;              /* fixed chain: 0 scalar, 1 ring (both sides), 2 scalar then torus */
    unsigned long tfix;     /* fixed ring element t + X (0 if unused) */
    char D[160];            /* ring credit */
    char sa[400], ta[400];  /* anchors in use as q^kappa lists, scalar and torus side */
    unsigned long mul, sqr, redc, dlp_steps;
} a4_result_t;

typedef struct {
    uint32_t q[A4_MAX_ANCHOR];
    int v[A4_MAX_ANCHOR];
    int n;
} hits_t;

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
        m_pow_u64(C, A->hinv, A->h, A->Q - 1, S->s4);
        for (int e = 1; e < A->kap; e++)
            m_pow_u64(C, A->hinv + (size_t)e * k, A->hinv + (size_t)(e - 1) * k, A->q, S->s4);
        limb *h1 = S->s1;
        mpn_copyi(h1, A->h, k);
        for (int e = 0; e < A->kap - 1; e++)
            m_pow_u64(C, h1, h1, A->q, S->s4);
        mpn_copyi(A->baby, C->one, k);
        for (uint32_t i = 1; i < A->T; i++)
            mmul(C, A->baby + (size_t)i * k, A->baby + (size_t)(i - 1) * k, h1);
        if (A->q > A4_LINEAR_MAX) {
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
    r_conj(C, &hi0, &h);
    for (int e = 1; e < A->kap; e++) {
        elt hi = elt_view(A->hinv, k, (size_t)e), hp = elt_view(A->hinv, k, (size_t)(e - 1));
        r_pow_u64(C, &hi, &hp, A->q, &tmp);
    }
    r_copy(C, &h1, &h);
    for (int e = 0; e < A->kap - 1; e++)
        r_pow_u64(C, &h1, &h1, A->q, &tmp);
    elt b0 = elt_view(A->baby, k, 0);
    r_set_one(C, &b0);
    for (uint32_t i = 1; i < A->T; i++) {
        elt bi = elt_view(A->baby, k, i), bp = elt_view(A->baby, k, i - 1);
        r_mul(C, &bi, &bp, &h1);
    }
    if (A->q > A4_LINEAR_MAX) {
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

static bool ring_round(a4_t *S)
{
    ctx_t *C = &S->C;
    mp_size_t k = C->k;
    if (sample_negative(S, &S->z)) {
        a4_why = "ring round: non-unit";
        return false;
    }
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
        /* E = (n-1)/dm: A = v = z^((n-1)/dm) */
        r_copy(C, &S->A, &S->v);
    } else {
        /* E = floor(n / (dm dp)), n = E dm dp + rho:
           A = v^dp z^((rho-1)/dm) = z^((n-1)/dm), B = v^dm z^((rho+1)/dp) = z^((n+1)/dp) */
        mpz_mul(S->t1, S->dm, S->dp);
        mpz_fdiv_r(S->t2, S->n, S->t1); /* rho */
        mpz_sub_ui(S->t3, S->t2, 1);
        mpz_divexact(S->t3, S->t3, S->dm);
        r_pow_bin(C, &S->A, &S->v, S->dp);
        r_pow_bin(C, &S->r1, &S->z, S->t3);
        r_mul(C, &S->A, &S->A, &S->r1);
        mpz_add_ui(S->t3, S->t2, 1);
        mpz_divexact(S->t3, S->t3, S->dp);
        r_pow_bin(C, &S->B, &S->v, S->dm);
        r_pow_bin(C, &S->r1, &S->z, S->t3);
        r_mul(C, &S->B, &S->B, &S->r1);
    }
    /* Frobenius: z^n = A^dm z must be conj(z) */
    r_pow_bin(C, &S->r1, &S->A, S->dm);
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
    if (S->nt) {
        /* U = conj(B)/B = conj(B)^2 / Norm(B) = (conj(z)/z)^((n+1)/dp) */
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
            e[i] = S->ta[i].Q;
        t_components(S, e, S->tcomp, 0, S->nt, &S->U, S->tcomp + 2 * (size_t)S->nt * k);
        for (int i = 0; i < S->nt; i++) {
            elt ti = elt_view(S->tcomp, k, (size_t)i);
            if (!t_member(S, &S->ta[i], &ti, S->ta[i].q == 2)) {
                a4_why = "ring round: torus membership";
                return false;
            }
        }
    }
    return true;
}

static bool scalar_round(a4_t *S)
{
    ctx_t *C = &S->C;
    limb *b = S->s5, *Y = S->s6;
    a4_uniform(C, Y, 1);
    to_form(C, b, Y);
    /* exponent (n-1)/dm */
    m_pow_window(C, &S->W, Y, b, S->t1);
    if (!scalar_membership(S, Y, 0)) {
        a4_why = "scalar round";
        return false;
    }
    return true;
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

static int a4_decide(const mpz_t n, int k_target, a4_result_t *out)
{
    memset(out, 0, sizeof(*out));
    out->why = "";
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
    primes_init(bound < 4096 ? 4096 : bound);

    /* trial division and the small primes of n-1, n+1 in one pass */
    hits_t hm, hp;
    hm.n = hp.n = 0;
    unsigned n4 = (unsigned)(mpz_getlimbn(n, 0) & 3);
    hm.q[hm.n++] = 2;
    if (n4 == 3)
        hp.q[hp.n++] = 2;
    mp_srcptr np = mpz_limbs_read(n);
    mp_size_t nk = (mp_size_t)mpz_size(n);
    for (size_t g = 0; g < g_ngroup && g_prime[g_group_first[g]] <= bound; g++) {
        uint64_t r = mpn_mod_1(np, nk, g_group[g]);
        for (uint32_t i = g_group_first[g]; i < g_group_first[g + 1]; i++) {
            uint32_t p = g_prime[i];
            if (p > bound)
                break;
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

    /* fixed scalar base: least prime with Jacobi symbol -1 */
    uint32_t a = 0;
    for (size_t i = 0; i < g_nprime && g_prime[i] < 4096; i++)
        if (mpz_ui_kronecker(g_prime[i], n) == -1) {
            a = g_prime[i];
            break;
        }
    if (!a) {
        int r = (k_target + 1) / 2;
        int ok = mr_rounds(n, r, &out->mul, &out->sqr, &out->redc);
        out->exponent = 2 * r;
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
    mpz_inits(S->nm1, S->np1, S->dm, S->dp, S->D, S->E, S->t1, S->t2, S->t3, NULL);
    mpz_sub_ui(S->nm1, n, 1);
    mpz_add_ui(S->np1, n, 1);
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
                   2 * (8 + 128) + 600) * (size_t)k;
    S->pool = xmalloc(sizeof(limb) * S->pool_cap);
    S->slots = calloc(nslot ? nslot : 1, sizeof(uint32_t));
    if (!S->slots)
        die("out of memory");
    size_t slot_used = 0;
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

    /* ---- full prime powers on both sides */
    bool big = false, bigp = false;
    uint64_t fullm[A4_MAX_ANCHOR], fullp[A4_MAX_ANCHOR];
    mpz_t Fp;
    mpz_init_set_ui(Fp, 1);
    for (int i = 0; i < hm.n; i++) {
        mpz_ui_pow_ui(t, hm.q[i], (unsigned long)hm.v[i]);
        mpz_mul(F, F, t);
        if (mpz_sizeinbase(t, 2) > 62)
            big = true;
        else
            fullm[i] = mpz_get_ui(t);
        usem[i] = 1;
    }
    for (int i = 0; i < hp.n; i++) {
        mpz_ui_pow_ui(t, hp.q[i], (unsigned long)hp.v[i]);
        mpz_mul(Fp, Fp, t);
        if (mpz_sizeinbase(t, 2) > 62)
            bigp = true;
        else
            fullp[i] = mpz_get_ui(t);
        usep[i] = 1;
    }

    /* ---- which fixed chain first?  Estimate both plans with every proposed prime
       retained: scalar chain (cheap) or one ring chain giving the anchors of both sides */
    int R = -1, r = -1;
    int joint_first = 0;
    limb tf = 0;
    double sq_cost = (a4_no_sqft3 || mpz_cmp_ui(n, 200) <= 0) ? 0.5 * k_target : sqft3_cost(bits, k_target);
    {
        int R2, r2;
        side_order(&hm, kapm, usem, S->dm);
        ring_credit(S, &hm, kapm, usem, NULL, NULL, NULL, S->D);
        double cs = COST_FIXED_SCALAR + best_plan(bits, S->D, S->dm, k_target, COST_RING, &R2, &r2);
        double cj = 1e30;
        if (hp.n && a4_mode != 1) {
            ring_credit(S, &hm, kapm, usem, &hp, kapp, usep, S->t1);
            cj = COST_FIXED_RING + best_plan(bits, S->t1, S->dm, k_target, COST_RING_JOINT, &R2, &r2);
            if (cj + 0.2 < cs || a4_mode == 2)
                joint_first = 1;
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
        for (limb tt = 1; tt < 4096; tt++) {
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
        small_base_pow(C, w, a, m);
    }

    /* ---- scalar anchors from the components of w */
    if (big) {
        /* a prime power above 2^62 divides n-1: one generic power per prime (rare) */
        for (int i = 0; i < hm.n; i++) {
            mpz_ui_pow_ui(t, hm.q[i], (unsigned long)hm.v[i]);
            mpz_divexact(t, F, t);
            m_pow_window(C, &S->W, gq + (size_t)i * k, w, t);
        }
    } else {
        s_components(S, fullm, gq, 0, hm.n, w, S->s5);
    }
    mpn_copyi(acc, C->one, k);
    for (int i = 0; i < hm.n; i++) {
        limb *g = gq + (size_t)i * k;
        mpn_copyi(x, g, k);
        for (int j = 0; j < hm.v[i] - 1; j++)
            m_pow_u64(C, x, x, hm.q[i], S->s4);
        m_pow_u64(C, y, x, hm.q[i], S->s4);
        if (mpn_cmp(y, C->one, k) != 0) {
            a4_why = "fixed base fails Fermat";
            mpz_clear(Fp);
            goto done;
        }
        usem[i] = 1;
        if (hm.q[i] == 2) {
            if (mpn_cmp(x, C->mone, k) != 0) {
                a4_why = "fixed base fails Euler";
                mpz_clear(Fp);
                goto done;
            }
            continue;
        }
        if (mpn_cmp(x, C->one, k) == 0) {
            usem[i] = 0; /* the base is a q-th power residue: no anchor at q */
            continue;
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

    /* ---- after a scalar chain: is a separate torus chain worth its cost? */
    if (!have_u0 && tf && hp.n && a4_mode != 1) {
        int R2, r2;
        side_order(&hm, kapm, usem, S->dm);
        ring_credit(S, &hm, kapm, usem, NULL, NULL, NULL, S->D);
        double cs = best_plan(bits, S->D, S->dm, k_target, COST_RING, &R2, &r2);
        ring_credit(S, &hm, kapm, usem, &hp, kapp, usep, S->t1);
        double cj = COST_TORUS_CHAIN + best_plan(bits, S->t1, S->dm, k_target, COST_RING_JOINT, &R2, &r2);
        if (cj + 0.25 < cs) {
            /* W = z0^((n+1)/Fp), u0^((n+1)/Fp) = conj(W)^2 / Norm(W) */
            elt W0 = S->v;
            mpz_divexact(m, S->np1, Fp);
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
            have_u0 = 1;
            S->chain = 2;
        }
    }

    /* ---- torus anchors from the components of u0^((n+1)/Fp) */
    if (have_u0) {
        bq = pool_get(S, 2 * (size_t)hp.n);
        S->tcomp = pool_get(S, 2 * (size_t)hp.n + 6 * (size_t)depth + 6);
        if (bigp) {
            for (int i = 0; i < hp.n; i++) {
                mpz_ui_pow_ui(t, hp.q[i], (unsigned long)hp.v[i]);
                mpz_divexact(t, Fp, t);
                elt o = elt_view(bq, k, (size_t)i);
                r_pow_bin(C, &o, &u0, t);
            }
        } else {
            t_components(S, fullp, bq, 0, hp.n, &u0, S->tcomp + 2 * (size_t)hp.n * k);
        }
        mpn_copyi(acc, C->one, k);
        for (int i = 0; i < hp.n; i++) {
            elt g = elt_view(bq, k, (size_t)i), xx = S->r1, yy = S->r2;
            r_copy(C, &xx, &g);
            for (int j = 0; j < hp.v[i] - 1; j++)
                r_pow_u64(C, &xx, &xx, hp.q[i], &S->r3);
            r_pow_u64(C, &yy, &xx, hp.q[i], &S->r3);
            if (mpn_cmp(yy.e0, C->one, k) != 0 || !mpn_zero_p(yy.e1, k)) {
                a4_why = "fixed torus element fails u^(n+1) = 1";
                mpz_clear(Fp);
                goto done;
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
                usep[i] = 0;
                continue;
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

    /* ---- final plan with the anchors actually retained */
    side_order(&hm, kapm, usem, S->dm);
    side_order(&hp, kapp, usep, S->dp);
    ring_credit(S, &hm, kapm, usem, &hp, kapp, usep, S->D);
    double ring_cost = have_u0 ? COST_RING_JOINT : COST_RING;
    double cost = best_plan(bits, S->D, S->dm, k_target, ring_cost, &R, &r);
    if (R < 0 || cost > sq_cost) {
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
            double c2 = best_plan(bits, S->t3, S->t2, k_target, ring_cost, &R2, &r2);
            if (R2 < 0 || c2 > cost + 1e-9)
                use[i] = 1;
        }
    }
    side_order(&hm, kapm, usem, S->dm);
    side_order(&hp, kapp, usep, S->dp);
    ring_credit(S, &hm, kapm, usem, &hp, kapp, usep, S->D);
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
        A->v = hm.v[i];
        A->kap = kapm[i];
        A->Q = Qm[i];
        anchor_build(S, A, gq + (size_t)i * k, 0, R + r, &slot_used);
        size_t len = strlen(S->sa_str);
        snprintf(S->sa_str + len, sizeof(S->sa_str) - len, "%s%u^%d", len ? "." : "", A->q, A->kap);
    }
    for (int i = 0; i < hp.n; i++) {
        if (!usep[i])
            continue;
        anchor_t *A = &S->ta[S->nt++];
        A->q = hp.q[i];
        A->v = hp.v[i];
        A->kap = kapp[i];
        A->Q = Qp[i];
        anchor_build(S, A, bq + 2 * (size_t)i * k, 1, R, &slot_used);
        size_t len = strlen(S->ta_str);
        snprintf(S->ta_str + len, sizeof(S->ta_str) - len, "%s%u^%d", len ? "." : "", A->q, A->kap);
    }

    /* ---- ring rounds */
    if (S->nt) {
        mpz_mul(S->t1, S->dm, S->dp);
        mpz_fdiv_q(S->E, n, S->t1);
    } else {
        mpz_divexact(S->E, S->nm1, S->dm);
    }
    for (int i = 0; i < R; i++)
        if (!ring_round(S))
            goto done;
    /* ---- scalar rounds; t1 keeps the exponent (n-1)/dm */
    mpz_divexact(S->t1, S->nm1, S->dm);
    for (int i = 0; i < r; i++)
        if (!scalar_round(S))
            goto done;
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
    free(S->pool);
    free(S->slots);
    ctx_clear(&S->C);
    mpz_clears(S->n, S->nm1, S->np1, S->dm, S->dp, S->D, S->E, S->t1, S->t2, S->t3, NULL);
    free(S);
    if (verdict == A4_FALLBACK) {
        unsigned long m1 = 0, s1 = 0, r1 = 0;
        int ok;
        if (!a4_no_sqft3 && mpz_cmp_ui(n, 200) > 0) {
            /* anchors too small on both sides: the published test SQFT3 */
            int tt = sqft3_rounds(k_target);
            ok = sqft3_os(n, tt, &m1, &s1, &r1);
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

static int run_bench(const char *file, int reps, int k_target)
{
    FILE *f = fopen(file, "r");
    if (!f)
        die("cannot open input file");
    char *line = NULL;
    size_t cap = 0;
    mpz_t n;
    mpz_init(n);
    /* SQFT3 rounds for the same target: 16 / 331776^t <= 2^-k */
    int sq_rounds = (int)ceil((k_target + 4) / log2(331776.0) - 1e-12);
    printf("# bits a4_ms mr1_ms a4/mr1 mr%d_ms sqft3x%d_ms sqft3/a4 mr/a4 exponent ring scalar ns nt dm dp verdict\n",
           (k_target + 1) / 2, sq_rounds);
    double *ta = xmalloc(sizeof(double) * (size_t)reps), *tm = xmalloc(sizeof(double) * (size_t)reps),
           *tq = xmalloc(sizeof(double) * (size_t)reps);
    while (getline(&line, &cap, f) > 0) {
        if (line[0] == '#' || line[0] == '\n')
            continue;
        if (mpz_set_str(n, line, 0) != 0)
            continue;
        a4_result_t Rr;
        int mr_ok = 1, sq_ok = 1;
        for (int i = 0; i < reps; i++) {
            double t0 = now_seconds();
            a4_decide(n, k_target, &Rr);
            double t1 = now_seconds();
            ta[i] = t1 - t0;
            t0 = now_seconds();
            mr_ok = mr_rounds(n, 8, NULL, NULL, NULL);
            t1 = now_seconds();
            tm[i] = (t1 - t0) / 8;
            decision_t D = {0};
            rng_t rg = {0x1234567ULL + (uint64_t)i};
            t0 = now_seconds();
            decide(n, sq_rounds, 3, 0, &rg, &D, 0);
            t1 = now_seconds();
            tq[i] = t1 - t0;
            sq_ok = D.verdict_prime;
            free(D.trace);
        }
        qsort(ta, (size_t)reps, sizeof(double), cmp_dbl);
        qsort(tm, (size_t)reps, sizeof(double), cmp_dbl);
        qsort(tq, (size_t)reps, sizeof(double), cmp_dbl);
        double a = ta[reps / 2], m1 = tm[reps / 2], q = tq[reps / 2];
        int half = (k_target + 1) / 2;
        printf("%5d %9.4f %8.4f %6.2f %9.3f %9.3f %6.2f %6.2f  %ld %d %d %d %d %s %s %s%s%s\n", Rr.bits, a * 1e3,
               m1 * 1e3, a / m1, m1 * 1e3 * half, q * 1e3, q / a, m1 * half / a, Rr.exponent, Rr.ring_rounds,
               Rr.scalar_rounds, Rr.ns, Rr.nt, Rr.dm[0] ? Rr.dm : "-", Rr.dp[0] ? Rr.dp : "-",
               Rr.fallback ? "probable-prime" : verdict_name(Rr.verdict), mr_ok ? "" : " MR:composite",
               sq_ok ? "" : " SQFT3:composite");
        fflush(stdout);
    }
    free(ta);
    free(tm);
    free(tq);
    free(line);
    mpz_clear(n);
    fclose(f);
    return 0;
}

static int run_selftest(void);

int a4_cli_main(int argc, char **argv)
{
    int k_target = 128, i = 1;
    for (; i < argc; i++) {
        if (!strcmp(argv[i], "-k") && i + 1 < argc)
            k_target = atoi(argv[++i]);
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
        else
            break;
    }
    if (k_target < 1 || k_target > 4096)
        die("target exponent out of range");
    if (i < argc && !strcmp(argv[i], "selftest"))
        return run_selftest();
    if (i + 2 < argc && !strcmp(argv[i], "bench"))
        return run_bench(argv[i + 1], atoi(argv[i + 2]), k_target);
    mpz_t n;
    mpz_init(n);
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
        if (mpz_set_str(n, src, 0) != 0 || mpz_sgn(n) < 0) {
            fprintf(stderr, "invalid integer\n");
            return 2;
        }
        a4_result_t Rr;
        double t0 = now_seconds();
        a4_decide(n, k_target, &Rr);
        double t1 = now_seconds();
        printf("%s", verdict_name(Rr.verdict));
        if (Rr.verdict == A4_PROBABLE)
            printf(" error<=2^-%ld", Rr.exponent);
        if (a4_verbose)
            printf(" bits=%d a=%u c=%ld chain=%s t=%lu sa=%s ta=%s dm=%s dp=%s D=%s ring=%d scalar=%d fallback=%d "
                   "mul=%lu sqr=%lu redc=%lu dlp=%lu time_ns=%.0f why=%s",
                   Rr.bits, Rr.a, Rr.c, Rr.chain == 1 ? "ring" : Rr.chain == 2 ? "scalar+torus" : "scalar", Rr.tfix,
                   Rr.sa[0] ? Rr.sa : "-", Rr.ta[0] ? Rr.ta : "-", Rr.dm[0] ? Rr.dm : "-", Rr.dp[0] ? Rr.dp : "-",
                   Rr.D[0] ? Rr.D : "-", Rr.ring_rounds, Rr.scalar_rounds, Rr.fallback, Rr.mul, Rr.sqr, Rr.redc,
                   Rr.dlp_steps, (t1 - t0) * 1e9, Rr.why[0] ? Rr.why : "-");
        printf("\n");
    }
    free(line);
    mpz_clear(n);
    return 0;
}

/* ================================================================== self test */

static int run_selftest(void)
{
    /* every odd n below a bound against trial division, no trial division inside, all
       three modes; seeded coins.  Primes must always pass. */
    a4_os_random = 0;
    int bad = 0;
    mpz_t n;
    mpz_init(n);
    a4_no_trial = 1;
    for (int mode = 0; mode < 3; mode++) {
        a4_mode = mode;
        long accepted_composites = 0;
        for (unsigned long x = 3; x < 100000; x += 2) {
            int prime = 1;
            for (unsigned long p = 3; p * p <= x; p += 2)
                if (x % p == 0) {
                    prime = 0;
                    break;
                }
            mpz_set_ui(n, x);
            a4_result_t Rr;
            a4_bound_override = 64;
            a4_decide(n, 40, &Rr);
            int says = Rr.verdict != A4_COMPOSITE;
            if (prime && !says) {
                printf("FAIL mode %d: prime %lu rejected (%s)\n", mode, x, Rr.why);
                bad++;
            }
            if (!prime && says)
                accepted_composites++;
        }
        /* each composite passes with probability at most 2^-40 */
        if (accepted_composites) {
            printf("FAIL mode %d: %ld composites accepted\n", mode, accepted_composites);
            bad++;
        }
    }
    a4_mode = 0;
    a4_bound_override = 0;
    a4_no_trial = 0;
    printf("selftest: %s\n", bad ? "FAILED" : "ok");
    mpz_clear(n);
    return bad != 0;
}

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
