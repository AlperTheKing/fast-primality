#!/usr/bin/env python3
"""Instrumented copies of a4v2.c and of the kernel for the memory review.

Nothing here changes a computation; every replacement is asserted to apply exactly once,
so a change of the reviewed source breaks the script instead of silently testing
something else.  All instrumentation is behind macros and absent unless requested:

  A4_FILL=<hex byte>|rand   (environment, run time) xmalloc fills fresh memory
  -DA4_MPN_SHIM             src/mpn_shim.h: bounds, overlap rules and exactness of every mpn
                            call, plus the SHIM_CONTRACT lines below (needs ASan)
  -DA4_SCRAMBLE             SCR(p, limbs): a buffer that a function documents as its own
                            scratch is filled with junk when the function is entered.  If a
                            caller kept a live value there, the output changes (compare with
                            the plain build under --seeded / count)

src/sqft3_fast_sep.c   kernel copy: the three hooks above, and ctx_init gives every context
                       buffer (n, one, mone, r2, T, sm, s1, s2, p, q, x1, x2, x3) its own heap
                       block (C->sm keeps its k+1 limbs, C->T its 2k+2)
src/a4v2_shim0.c       a4v2.c on that kernel, pool layout unchanged, contracts and SCR lines
src/a4v2_sep.c         the same, and
                       - pool_get returns a separate heap block per call (the accounting
                         against pool_cap is kept): an overrun of one sub-buffer of the pool
                         becomes an ASan report
                       - z, v, A, B, U, r1, r2, r3 and tab[3..127] are separate blocks;
                         tab[0..2] stay one block of six residues (work area of the ladder)
                       - the scratch of t_components is a block of its own (6*depth+6
                         residues) and S->tcomp has exactly 2*hp.n residues
src/a4v2_hw.c          a4v2.c (original kernel) with high-water marks on stderr: pool use
                       against pool_cap, slots against nslot, deepest scratch of the
                       component trees, length of the anchor strings
"""
import os

HERE = os.path.dirname(os.path.abspath(__file__))
V2 = os.path.normpath(os.path.join(HERE, "..", ".."))
KERNEL = os.path.normpath(os.path.join(V2, "..", "..", "..", "grhprime", "notes", "frobenius", "sqft3_fast.c"))


def sub(text, old, new, count=1):
    assert text.count(old) == count, (old, text.count(old))
    return text.replace(old, new)


def after(text, anchor, extra):
    return sub(text, anchor, anchor + extra)


def before(text, anchor, extra):
    return sub(text, anchor, extra + anchor)


# ------------------------------------------------------------------ kernel copy
k = open(KERNEL).read()
k = after(
    k,
    "#include <gmp.h>\n",
    """#ifdef A4_MPN_SHIM
#include "mpn_shim.h"
#else
#define SHIM_CONTRACT(cond, msg) ((void)0)
#endif
#ifdef A4_SCRAMBLE
static uint64_t scr_state = 0x1234567887654321ULL;
static unsigned long scr_count;
static void scr_limbs(mp_limb_t *p, size_t limbs)
{
    if (!p)
        return;
    for (size_t i = 0; i < limbs; i++) {
        scr_state ^= scr_state << 13;
        scr_state ^= scr_state >> 7;
        scr_state ^= scr_state << 17;
        p[i] = scr_state;
    }
    scr_count++;
}
#define SCR(p, limbs) scr_limbs((p), (size_t)(limbs))
#else
#define SCR(p, limbs) ((void)0)
#endif
""",
)
k = sub(
    k,
    """static void *xmalloc(size_t sz)
{
    void *p = malloc(sz ? sz : 1);
    if (!p)
        die("out of memory");
    return p;
}
""",
    """static int a4_fill_mode = -2;
static uint64_t a4_fill_state = 0x9E3779B97F4A7C15ULL;
static void *xmalloc(size_t sz)
{
    void *p = malloc(sz ? sz : 1);
    if (!p)
        die("out of memory");
    if (a4_fill_mode == -2) {
        const char *e = getenv("A4_FILL");
        a4_fill_mode = !e ? -1 : !strcmp(e, "rand") ? 256 : (int)(strtoul(e, NULL, 16) & 255);
    }
    if (a4_fill_mode >= 0 && a4_fill_mode < 256) {
        memset(p, a4_fill_mode, sz);
    } else if (a4_fill_mode == 256) {
        unsigned char *q = p;
        for (size_t i = 0; i < sz; i++) {
            a4_fill_state = a4_fill_state * 6364136223846793005ULL + 1442695040888963407ULL;
            q[i] = (unsigned char)(a4_fill_state >> 56);
        }
    }
    return p;
}
""",
)
k = sub(
    k,
    """    limb *buf = xmalloc(sizeof(limb) * (4 * k + 2 * k + 2 + (k + 1) + 7 * k));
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
""",
    """    C->n = xmalloc(sizeof(limb) * k);
    C->one = xmalloc(sizeof(limb) * k);
    C->mone = xmalloc(sizeof(limb) * k);
    C->r2 = xmalloc(sizeof(limb) * k);
    C->T = xmalloc(sizeof(limb) * (2 * k + 2));
    C->sm = xmalloc(sizeof(limb) * (k + 1));
    C->s1 = xmalloc(sizeof(limb) * k);
    C->s2 = xmalloc(sizeof(limb) * k);
    C->p = xmalloc(sizeof(limb) * k);
    C->q = xmalloc(sizeof(limb) * k);
    C->x1 = xmalloc(sizeof(limb) * k);
    C->x2 = xmalloc(sizeof(limb) * k);
    C->x3 = xmalloc(sizeof(limb) * k);
""",
)
k = sub(
    k,
    """static void ctx_clear(ctx_t *C)
{
    free(C->n);
""",
    """static void ctx_clear(ctx_t *C)
{
    free(C->n);
    free(C->one);
    free(C->mone);
    free(C->r2);
    free(C->T);
    free(C->sm);
    free(C->s1);
    free(C->s2);
    free(C->p);
    free(C->q);
    free(C->x1);
    free(C->x2);
    free(C->x3);
""",
)
# contracts of the residue arithmetic
k = after(
    k,
    "static inline void mod_add(const ctx_t *C, limb *r, const limb *a, const limb *b)\n{\n",
    '    SHIM_CONTRACT(mpn_cmp(a, C->n, C->k) < 0 && mpn_cmp(b, C->n, C->k) < 0, "operand not below n");\n',
)
k = after(
    k,
    "static inline void mod_sub(const ctx_t *C, limb *r, const limb *a, const limb *b)\n{\n",
    '    SHIM_CONTRACT(mpn_cmp(a, C->n, C->k) < 0 && mpn_cmp(b, C->n, C->k) < 0, "operand not below n");\n',
)
k = after(
    k,
    "static inline void mod_neg(const ctx_t *C, limb *r, const limb *a)\n{\n",
    '    SHIM_CONTRACT(mpn_cmp(a, C->n, C->k) < 0, "operand not below n");\n',
)
k = after(
    k,
    "static void mod_half(const ctx_t *C, limb *r, const limb *a)\n{\n    mp_size_t k = C->k;\n",
    '    SHIM_CONTRACT(mpn_cmp(a, C->n, k) < 0, "operand not below n");\n',
)
k = after(
    k,
    "static void mod_mul_small(ctx_t *C, limb *r, const limb *a, limb c)\n{\n    mp_size_t k = C->k;\n    limb *t = C->sm;\n",
    '    SHIM_CONTRACT(c >= 1 && c <= 0xFFFFFFFFu && mpn_cmp(a, C->n, k) < 0, "needs a < n and 1 <= c < 2^32");\n'
    "    SCR(t, k + 1);\n",
)
k = after(
    k,
    "static void redc(ctx_t *C, limb *r, limb *t)\n{\n    mp_size_t k = C->k;\n",
    '    SHIM_CONTRACT(mpn_cmp(t + k, C->n, k) < 0, "product not below n*R");\n',
)
open(os.path.join(HERE, "src", "sqft3_fast_sep.c"), "w").write(k)

# ------------------------------------------------------------------ program: contracts and scramble points
a = open(os.path.join(V2, "a4v2.c")).read()
INC = '#include "../../../grhprime/notes/frobenius/sqft3_fast.c"'
POOL_GET = """static limb *pool_get(a4_t *S, size_t residues)
{
    size_t n = residues * (size_t)S->C.k;
    if (S->pool_used + n > S->pool_cap)
        die("pool exhausted");
    limb *p = S->pool + S->pool_used;
    S->pool_used += n;
    return p;
}
"""
c = sub(a, INC, '#include "sqft3_fast_sep.c"')
c = after(
    c,
    "/* ================================================================== anchors */\n",
    "static size_t a4_tcomp_res;\nstatic limb *a4_tscr_end;\n",
)
c = after(
    c,
    "static void m_pow_u64(ctx_t *C, limb *r, const limb *x, uint64_t e, limb *tmp)\n{\n",
    '    SHIM_CONTRACT(tmp != r && tmp != x, "tmp aliases an operand");\n',
)
c = after(
    c,
    "static void m_pow_window(ctx_t *C, spow_t *W, limb *out, const limb *base, const mpz_t e)\n{\n    mp_size_t k = C->k;\n",
    '    SHIM_CONTRACT(out != base && !shim_overlap(base, k, W->tab, 128 * k) && base != W->sq && base != W->acc &&\n'
    '                      !shim_overlap(out, k, W->tab, 128 * k) && out != W->sq && out != W->acc,\n'
    '                  "operand inside the window table");\n',
)
c = after(
    c,
    "    int count = 1 << (w - 1);\n    limb *tab = W->tab, *acc = W->acc;\n",
    "    SCR(W->tab, 128 * k);\n    SCR(W->sq, k);\n    SCR(W->acc, k);\n",
)
c = after(
    c,
    "static void r_pow_u64(ctx_t *C, elt *r, const elt *x, uint64_t e, elt *tmp)\n{\n",
    '    SHIM_CONTRACT(tmp->e0 != r->e0 && tmp->e0 != x->e0, "tmp aliases an operand");\n',
)
c = after(
    c,
    "static void r_pow_bin(ctx_t *C, elt *r, const elt *x, const mpz_t e)\n{\n",
    '    SHIM_CONTRACT(r->e0 != x->e0, "r == x");\n',
)
c = before(
    c,
    "    limb j = mpn_mod_1(x, C->k, b) * v->ninv % b; /* both factors are below 2^32 */\n",
    '    SHIM_CONTRACT(mpn_cmp(x, C->n, C->k) < 0, "x is not a canonical residue");\n'
    '    SHIM_CONTRACT(b <= UINT32_MAX && v->ninv < b && v->ninv >= 1, "state of the word divisor");\n',
)
c = sub(
    c,
    "    limb *t = C->sm;\n    mpn_copyi(t, x, C->k);\n",
    "    limb *t = C->sm;\n    SCR(t, C->k + 1);\n    mpn_copyi(t, x, C->k);\n",
)
c = after(
    c,
    "    limb m = (limb)labs(w);\n",
    '    SHIM_CONTRACT(m <= UINT32_MAX, "|w| >= 2^32");\n'
    '    SHIM_CONTRACT(mpn_cmp(x, C->n, C->k) < 0, "x is not a canonical residue");\n',
)
c = after(
    c,
    "    limb *x = work, *y = x + k, *xx = y + k, *yy = xx + k, *cr = yy + k, *two = cr + k;\n",
    '    SHIM_CONTRACT(!shim_overlap(work, 6 * k, out->e0, k) && !shim_overlap(work, 6 * k, out->e1, k),\n'
    '                  "the work area of the ladder overlaps its output");\n'
    "    SCR(work, 6 * k);\n    SCR(C->sm, k + 1);\n",
)
c = sub(
    c,
    "    if (od < 0)\n        mod_neg(C, out->e1, out->e1);\n    return LADDER_OK;\n",
    "    if (od < 0)\n        mod_neg(C, out->e1, out->e1);\n    SCR(work, 6 * k);\n    return LADDER_OK;\n",
)
c = after(
    c,
    "static long s_digit(a4_t *S, anchor_t *A, const limb *e)\n{\n    ctx_t *C = &S->C;\n    mp_size_t k = C->k;\n",
    '    SHIM_CONTRACT(e != S->s3, "the digit operand lives in the scratch of s_digit");\n    SCR(S->s3, k);\n',
)
c = sub(
    c,
    "    limb *cur = S->s1, *e = S->s2;\n    mpn_copyi(cur, t, k);\n",
    "    limb *cur = S->s1, *e = S->s2;\n"
    '    SHIM_CONTRACT(t != S->s2 && t != S->s3 && t != S->s4, "the witness lives in the scratch of s_member");\n'
    "    mpn_copyi(cur, t, k);\n    SCR(S->s2, k);\n    SCR(S->s3, k);\n    SCR(S->s4, k);\n",
)
c = after(
    c,
    "static void s_components(a4_t *S, const uint64_t *e, limb *out, int lo, int hi, const limb *base, limb *scratch)\n{\n"
    "    ctx_t *C = &S->C;\n    mp_size_t k = C->k;\n",
    '    SHIM_CONTRACT(scratch >= S->s5 && scratch + (hi - lo == 1 ? 0 : 2 * k) <= S->s5 + 18 * k,\n'
    '                  "component scratch outside S->s5");\n'
    '    SHIM_CONTRACT(!shim_overlap(base, k, scratch, 18 * k - (scratch - S->s5)) && base != S->s4, "base inside free scratch");\n'
    "    SCR(scratch, S->s5 + 18 * k - scratch);\n    SCR(S->s4, k);\n",
)
c = before(
    c,
    "    ctx_t *C = &S->C;\n    mp_size_t k = C->k;\n    if (hi == 1) {\n        mpn_copyi(out, base, k);\n"
    "        return passes_euler(S, base, valuation, work);\n",
    "#ifdef A4_SCRAMBLE\n    SCR(scratch, S->s5 + 18 * S->C.k - scratch);\n    SCR(S->s4, S->C.k);\n    SCR(work, S->C.k);\n#endif\n",
)
c = sub(
    c,
    "    if (!S->ns)\n        return true;\n    uint64_t e[A4_MAX_ANCHOR];\n",
    "    if (!S->ns)\n        return true;\n"
    '    SHIM_CONTRACT(!shim_overlap(Y, S->C.k, S->s5, 18 * S->C.k) && !shim_overlap(Y, S->C.k, S->lift, 4 * S->C.k) &&\n'
    '                      Y != S->s1 && Y != S->s2 && Y != S->s3 && Y != S->s4,\n'
    '                  "Y lives in the scratch of scalar_membership");\n'
    "    SCR(S->s5, 18 * S->C.k);\n    SCR(S->comp, (size_t)S->ns * (size_t)S->C.k);\n    SCR(S->s1, S->C.k);\n"
    "    SCR(S->s2, S->C.k);\n    SCR(S->s3, S->C.k);\n    SCR(S->s4, S->C.k);\n    SCR(S->lift, 4 * S->C.k);\n"
    "    uint64_t e[A4_MAX_ANCHOR];\n",
)
c = after(
    c,
    "static long t_digit(a4_t *S, anchor_t *A, const elt *e)\n{\n    ctx_t *C = &S->C;\n    mp_size_t k = C->k;\n",
    '    SHIM_CONTRACT(e->e0 != S->r3.e0, "the digit operand lives in the scratch of t_digit");\n    SCR(S->r3.e0, 2 * k);\n',
)
c = sub(
    c,
    "    elt cur = S->r1, e = S->r2;\n    r_copy(C, &cur, t);\n",
    "    elt cur = S->r1, e = S->r2;\n"
    '    SHIM_CONTRACT(t->e0 != S->r2.e0 && t->e0 != S->r3.e0, "the witness lives in the scratch of t_member");\n'
    "    r_copy(C, &cur, t);\n    SCR(S->r2.e0, 2 * k);\n    SCR(S->r3.e0, 2 * k);\n",
)
c = after(
    c,
    "static bool lifted_scalar(a4_t *S, anchor_t *A, const limb *y, int primitive)\n{\n",
    '    SHIM_CONTRACT(!shim_overlap(y, S->C.k, S->lift, 4 * S->C.k) && y != S->s1 && y != S->s2 && y != S->s3 && y != S->s4,\n'
    '                  "the projection lives in the scratch of lifted_scalar");\n'
    "    SCR(S->lift, 4 * S->C.k);\n    SCR(S->s1, S->C.k);\n    SCR(S->s2, S->C.k);\n    SCR(S->s3, S->C.k);\n    SCR(S->s4, S->C.k);\n",
)
c = after(
    c,
    "static bool lifted_torus(a4_t *S, anchor_t *A, const elt *y, int primitive)\n{\n",
    '    SHIM_CONTRACT(!shim_overlap(y->e0, 2 * S->C.k, S->lift, 4 * S->C.k) && y->e0 != S->r1.e0 && y->e0 != S->r2.e0 &&\n'
    '                      y->e0 != S->r3.e0,\n'
    '                  "the projection lives in the scratch of lifted_torus");\n'
    "    SCR(S->lift, 4 * S->C.k);\n    SCR(S->r1.e0, 2 * S->C.k);\n    SCR(S->r2.e0, 2 * S->C.k);\n    SCR(S->r3.e0, 2 * S->C.k);\n",
)
c = after(
    c,
    "static void t_components(a4_t *S, const uint64_t *e, limb *out, int lo, int hi, const elt *base, limb *scratch)\n{\n"
    "    ctx_t *C = &S->C;\n    mp_size_t k = C->k;\n",
    '    SHIM_CONTRACT(hi - lo == 1 || scratch + 6 * k <= a4_tscr_end, "torus component scratch beyond its block");\n'
    '    SHIM_CONTRACT(scratch > a4_tscr_end || !shim_overlap(base->e0, 2 * k, scratch, a4_tscr_end - scratch), "base inside free scratch");\n'
    "    if (scratch <= a4_tscr_end)\n        SCR(scratch, a4_tscr_end - scratch);\n",
)
c = after(
    c,
    "        S->tcomp = pool_get(S, 2 * (size_t)hp.n + 6 * (size_t)depth + 6);\n",
    "        a4_tcomp_res = 2 * (size_t)hp.n + 6 * (size_t)depth + 6;\n"
    "        a4_tscr_end = S->tcomp + a4_tcomp_res * (size_t)k;\n",
)
SCR_ROUND = """#ifdef A4_SCRAMBLE
    /* everything a round may use as scratch; kept: S->z, S->learn_root, the anchors, the 2-part data */
    for (int scr_i = 0; scr_i < 128; scr_i++)
        SCR(S->tab[scr_i].e0, 2 * k);
    SCR(S->v.e0, 2 * k);
    SCR(S->A.e0, 2 * k);
    SCR(S->B.e0, 2 * k);
    SCR(S->U.e0, 2 * k);
    SCR(S->r1.e0, 2 * k);
    SCR(S->r2.e0, 2 * k);
    SCR(S->r3.e0, 2 * k);
    SCR(S->s1, k);
    SCR(S->s2, k);
    SCR(S->s3, k);
    SCR(S->s4, k);
    SCR(S->s5, 18 * k);
    SCR(S->s6, k);
    SCR(S->comp, (size_t)S->ns * (size_t)k);
    SCR(S->lift, 4 * k);
    SCR(S->W.tab, 128 * k);
    SCR(S->W.sq, k);
    SCR(S->W.acc, k);
    if (S->tcomp)
        SCR(S->tcomp, a4_tcomp_res * (size_t)k);
#endif
"""
c = after(c, "static bool ring_accept(a4_t *S)\n{\n    ctx_t *C = &S->C;\n    mp_size_t k = C->k;\n", SCR_ROUND)
c = after(
    c,
    "static bool joint_member(a4_t *S)\n{\n    ctx_t *C = &S->C;\n",
    """#ifdef A4_SCRAMBLE
    /* live here: S->z, S->v, S->B; the rest of the round's storage is scratch */
    for (int scr_i = 0; scr_i < 128; scr_i++)
        SCR(S->tab[scr_i].e0, 2 * C->k);
    SCR(S->A.e0, 2 * C->k);
    SCR(S->U.e0, 2 * C->k);
    SCR(S->r1.e0, 2 * C->k);
    SCR(S->r2.e0, 2 * C->k);
    SCR(S->r3.e0, 2 * C->k);
    SCR(S->s1, C->k);
    SCR(S->s2, C->k);
    SCR(S->s3, C->k);
    SCR(S->s4, C->k);
    SCR(S->s5, 18 * C->k);
    SCR(S->s6, C->k);
    SCR(S->comp, (size_t)S->ns * (size_t)C->k);
    SCR(S->lift, 4 * C->k);
    SCR(S->W.tab, 128 * C->k);
    SCR(S->W.sq, C->k);
    SCR(S->W.acc, C->k);
#endif
""",
)
c = after(
    c,
    "    limb *b = S->s5, *Y = S->s6;\n",
    """#ifdef A4_SCRAMBLE
    /* live here: the base in the first residue of S->s5 */
    SCR(S->s6, C->k);
    SCR(S->s5 + C->k, 17 * C->k);
    SCR(S->s1, C->k);
    SCR(S->s2, C->k);
    SCR(S->s3, C->k);
    SCR(S->s4, C->k);
    SCR(S->comp, (size_t)S->ns * (size_t)C->k);
    SCR(S->lift, 4 * C->k);
    SCR(S->W.tab, 128 * C->k);
    SCR(S->W.sq, C->k);
    SCR(S->W.acc, C->k);
#endif
""",
)
c = after(
    c,
    "    ctx_t *C = &S->C;\n    mp_size_t k = C->k;\n    size_t w = ring ? 2 : 1;\n",
    '    SHIM_CONTRACT(g != S->s1 && g != S->s4 && g != S->r1.e0 && g != S->r3.e0, "the root lives in the scratch of anchor_build");\n'
    "    SCR(S->s1, k);\n    SCR(S->s4, k);\n    SCR(S->r1.e0, 2 * k);\n    SCR(S->r3.e0, 2 * k);\n",
)
c = sub(
    c,
    "    ctx_t *C = &S->C;\n    if (!mpn_cmp(S->learn_root, C->one, C->k))\n        return 0;\n",
    "    ctx_t *C = &S->C;\n    SCR(S->s1, C->k);\n    SCR(S->s4, C->k);\n    if (!mpn_cmp(S->learn_root, C->one, C->k))\n        return 0;\n",
)
c = sub(
    c,
    "    ctx_t *C = &S->C;\n    mpz_fdiv_q_2exp(S->t1, F, depth);\n",
    "    ctx_t *C = &S->C;\n    SCR(S->s1, C->k);\n    SCR(S->s2, C->k);\n    SCR(S->s4, C->k);\n    SCR(S->W.tab, 128 * C->k);\n"
    "    SCR(S->W.sq, C->k);\n    SCR(S->W.acc, C->k);\n    mpz_fdiv_q_2exp(S->t1, F, depth);\n",
)
c = before(
    c,
    "    for (;;) {\n        limb *p0 = S->s1, *p1 = S->s2;\n",
    "    SCR(S->s1, k);\n    SCR(S->s2, k);\n    SCR(S->s3, k);\n    SCR(S->s4, k);\n",
)
open(os.path.join(HERE, "src", "a4v2_shim0.c"), "w").write(c)

# ------------------------------------------------------------------ program: separate blocks
s = sub(
    c,
    POOL_GET,
    """#define SEP_MAX 8192
static void *sep_list[SEP_MAX];
static int sep_n;
static limb *sep_tscr;
static limb *sep_block(size_t limbs)
{
    if (sep_n == SEP_MAX)
        die("sep list full");
    limb *p = xmalloc(sizeof(limb) * limbs);
    sep_list[sep_n++] = p;
    return p;
}
static void sep_free_all(void)
{
    for (int i = 0; i < sep_n; i++)
        free(sep_list[i]);
    sep_n = 0;
}
static limb *pool_get(a4_t *S, size_t residues)
{
    size_t n = residues * (size_t)S->C.k;
    if (S->pool_used + n > S->pool_cap)
        die("pool exhausted");
    S->pool_used += n;
    return sep_block(n);
}
""",
)
s = sub(
    s,
    """    limb *ebuf = pool_get(S, 2 * (8 + 128));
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
""",
    """    limb *ebuf = pool_get(S, 2 * (8 + 128)); /* accounting only */
    (void)ebuf;
    S->z = elt_view(sep_block(2 * (size_t)k), k, 0);
    S->v = elt_view(sep_block(2 * (size_t)k), k, 0);
    S->A = elt_view(sep_block(2 * (size_t)k), k, 0);
    S->B = elt_view(sep_block(2 * (size_t)k), k, 0);
    S->U = elt_view(sep_block(2 * (size_t)k), k, 0);
    S->r1 = elt_view(sep_block(2 * (size_t)k), k, 0);
    S->r2 = elt_view(sep_block(2 * (size_t)k), k, 0);
    S->r3 = elt_view(sep_block(2 * (size_t)k), k, 0);
    {
        limb *w6 = sep_block(6 * (size_t)k); /* tab[0..2]: work area of the ladder */
        for (int i = 0; i < 3; i++)
            S->tab[i] = elt_view(w6, k, (size_t)i);
        for (int i = 3; i < 128; i++)
            S->tab[i] = elt_view(sep_block(2 * (size_t)k), k, 0);
    }
""",
)
s = sub(
    s,
    "        S->tcomp = pool_get(S, 2 * (size_t)hp.n + 6 * (size_t)depth + 6);\n"
    "        a4_tcomp_res = 2 * (size_t)hp.n + 6 * (size_t)depth + 6;\n"
    "        a4_tscr_end = S->tcomp + a4_tcomp_res * (size_t)k;\n",
    "        S->tcomp = pool_get(S, 2 * (size_t)hp.n + 6 * (size_t)depth + 6); /* accounting only */\n"
    "        S->tcomp = sep_block(2 * (size_t)hp.n * (size_t)k);\n"
    "        sep_tscr = sep_block((6 * (size_t)depth + 6) * (size_t)k);\n"
    "        a4_tcomp_res = 2 * (size_t)hp.n;\n"
    "        a4_tscr_end = sep_tscr + (6 * (size_t)depth + 6) * (size_t)k;\n",
)
s = sub(s, "S->tcomp + 2 * (size_t)S->nt * k);", "sep_tscr);")
s = sub(s, "S->tcomp + 2 * (size_t)hp.n * k);", "sep_tscr);")
s = sub(
    s,
    "    free(S->pool);\n    free(S->slots);\n",
    "    free(S->pool);\n    sep_free_all();\n    free(S->slots);\n",
)
open(os.path.join(HERE, "src", "a4v2_sep.c"), "w").write(s)

# ------------------------------------------------------------------ program: high-water marks
h = sub(a, INC, '#include "%s"' % KERNEL)
h = sub(
    h,
    POOL_GET,
    """static size_t hw_pool_max, hw_s5_max, hw_tscr_max, hw_tcomp_out;
static limb *hw_tscr_base;
static limb *pool_get(a4_t *S, size_t residues)
{
    size_t n = residues * (size_t)S->C.k;
    if (S->pool_used + n > S->pool_cap)
        die("pool exhausted");
    limb *p = S->pool + S->pool_used;
    S->pool_used += n;
    if (S->pool_used > hw_pool_max)
        hw_pool_max = S->pool_used;
    return p;
}
""",
)
h = sub(
    h,
    """    int mid = (lo + hi) / 2;
    limb *left = scratch, *right = scratch + k;
    mpn_copyi(left, base, k);
    for (int j = mid; j < hi; j++)
        m_pow_u64(C, left, left, e[j], S->s4);
""",
    """    int mid = (lo + hi) / 2;
    limb *left = scratch, *right = scratch + k;
    if ((size_t)(scratch + 2 * k - S->s5) / (size_t)k > hw_s5_max)
        hw_s5_max = (size_t)(scratch + 2 * k - S->s5) / (size_t)k;
    mpn_copyi(left, base, k);
    for (int j = mid; j < hi; j++)
        m_pow_u64(C, left, left, e[j], S->s4);
""",
)
h = sub(
    h,
    """    int mid = hi / 2;
    limb *left = scratch, *right = scratch + k;
""",
    """    int mid = hi / 2;
    limb *left = scratch, *right = scratch + k;
    if ((size_t)(scratch + 2 * k - S->s5) / (size_t)k > hw_s5_max)
        hw_s5_max = (size_t)(scratch + 2 * k - S->s5) / (size_t)k;
""",
)
h = sub(
    h,
    """    elt left = elt_view(scratch, k, 0), right = elt_view(scratch, k, 1), tmp = elt_view(scratch, k, 2);
""",
    """    elt left = elt_view(scratch, k, 0), right = elt_view(scratch, k, 1), tmp = elt_view(scratch, k, 2);
    if ((size_t)(scratch + 6 * k - hw_tscr_base) / (size_t)k > hw_tscr_max)
        hw_tscr_max = (size_t)(scratch + 6 * k - hw_tscr_base) / (size_t)k;
""",
)
h = sub(
    h,
    "        t_components(S, e, S->tcomp, 0, S->nt, &S->U, S->tcomp + 2 * (size_t)S->nt * k);",
    "        hw_tscr_base = S->tcomp + 2 * (size_t)S->nt * k;\n"
    "        hw_tcomp_out = 2 * (size_t)S->nt;\n"
    "        t_components(S, e, S->tcomp, 0, S->nt, &S->U, S->tcomp + 2 * (size_t)S->nt * k);",
)
h = sub(
    h,
    "            t_components(S, fullp, bq, 0, hp.n, &u0, S->tcomp + 2 * (size_t)hp.n * k);",
    "            hw_tscr_base = S->tcomp + 2 * (size_t)hp.n * k;\n"
    "            hw_tcomp_out = 2 * (size_t)hp.n;\n"
    "            t_components(S, fullp, bq, 0, hp.n, &u0, S->tcomp + 2 * (size_t)hp.n * k);",
)
h = sub(
    h,
    """    S->pool = xmalloc(sizeof(limb) * S->pool_cap);
""",
    """    S->pool = xmalloc(sizeof(limb) * S->pool_cap);
    hw_pool_max = hw_s5_max = hw_tscr_max = hw_tcomp_out = 0;
""",
)
h = sub(
    h,
    """done:
    out->verdict = verdict;
""",
    """done:
    fprintf(stderr,
            "HW bits=%d k=%ld hm=%d hp=%d ns=%d nt=%d pool_max=%zu pool_cap=%zu slot_used=%zu nslot=%zu s5_max=%zu s5_cap=%d "
            "tscr_max=%zu tscr_cap=%zu sa_len=%zu ta_len=%zu verdict=%d\\n",
            bits, (long)k, hm.n, hp.n, S->ns, S->nt, hw_pool_max / (size_t)k, S->pool_cap / (size_t)k, slot_used, nslot, hw_s5_max,
            2 * depth + 2, hw_tscr_max, (size_t)(2 * hp.n + 6 * depth + 6) - hw_tcomp_out, strlen(S->sa_str), strlen(S->ta_str),
            verdict);
    out->verdict = verdict;
""",
)
open(os.path.join(HERE, "src", "a4v2_hw.c"), "w").write(h)
print("variants written")
