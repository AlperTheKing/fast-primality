/*
 * harness_fn.c -- white-box driver for the membership functions of a4v2.c
 *
 * Includes a4v2_copy.c: a verbatim copy of ../../a4v2.c in which only the kernel include
 * path and the name of main() are changed (made by make_copies.py; the diff is in
 * logs/copy_a4v2_copy.c.diff).  The a4_t state is allocated in the same order and with
 * the same sizes of the scratch areas as a4_decide() does (fixed_half, joint_inverse,
 * learn_root, lift = 4 residues, s1..s6, W = 128 + 2 residues, comp, the fixed-chain
 * residues, the ring elements z, v, A, B, U, r1, r2, r3 and tab[128], tcomp), and the
 * tables of ONE anchor are built by a4v2.c's own anchor_build().  Queries then go to
 * a4v2.c's s_member / t_member / lifted_scalar / lifted_torus.
 *
 * After anchor_build the whole pool is copied; the command C compares the pool with that
 * copy outside the areas that the membership code may use as scratch (lift, s1..s4,
 * r1..r3) and outside the query buffer, so a write into a table or into another area
 * shows up even though all areas live in one allocation.
 *
 * stdin, one command per line (decimal integers):
 *   N n c maxtab                  new modulus n, ring constant c (-1, 2 or 3 <= c < 2^32),
 *                                 room for anchors with up to maxtab baby steps
 *   A side q v kap gap uses g0 g1 build an anchor from the root g = g0 (side 0) or
 *                                 g0 + g1 X (side 1) with g^(q^v) = 1; fields as in a4_decide:
 *                                 A.v = v, A.kap = kap, A.Q = q^kap, A.gap = gap,
 *                                 A.projection = gap ? q^(v+gap) : q^kap.  -> "A T mask"
 *   S prim y0          s_member(y0, prim)             -> 0/1
 *   T prim y0 y1       t_member(y0 + y1 X, prim)      -> 0/1
 *   LS prim y0         lifted_scalar(y0, prim)        -> 0/1
 *   LT prim y0 y1      lifted_torus(y0 + y1 X, prim)  -> 0/1
 *   SR fn prim lo hi   scalar side, every y in [lo, hi): one character per y
 *                      (fn 0: s_member, 1: lifted_scalar)
 *   TR fn prim lo hi   torus side, every y = x0 + x1 X with x0 in [lo, hi), x1 in [0, n)
 *                      (fn 0: t_member, 1: lifted_torus); n must fit one word
 *   C                  check the protected part of the pool -> "C <limbs changed>"
 */
#ifndef A4_MUTANT_PREINCLUDED /* mutants.py pre-includes a mutated copy instead */
#include "a4v2_copy.c"
#endif

typedef struct {
    a4_t *S;
    size_t mark, nslot, slot_used, maxtab;
    anchor_t A;
    int side, have;
    limb *gb, *yb, *tmp, *snap;
    size_t snap_len;
} hstate;

static void state_free(hstate *H)
{
    a4_t *S = H->S;
    if (!S)
        return;
    free(S->pool);
    free(S->slots);
    free(H->snap);
    ctx_clear(&S->C);
    mpz_clears(S->n, S->nm1, S->np1, S->dm, S->dp, S->em, S->ep, S->joint_odd, S->joint_odd_half, S->D, S->E, S->Es, S->t1, S->t2,
               S->t3, NULL);
    free(S);
    memset(H, 0, sizeof(*H));
}

static void state_new(hstate *H, const mpz_t n, long c, size_t maxtab)
{
    state_free(H);
    a4_t *S = calloc(1, sizeof(*S));
    if (!S)
        die("out of memory");
    H->S = S;
    H->maxtab = maxtab;
    S->bits = (int)mpz_sizeinbase(n, 2);
    S->c = c;
    mpz_init_set(S->n, n);
    mpz_inits(S->nm1, S->np1, S->dm, S->dp, S->em, S->ep, S->joint_odd, S->joint_odd_half, S->D, S->E, S->Es, S->t1, S->t2, S->t3,
              NULL);
    mpz_sub_ui(S->nm1, n, 1);
    mpz_add_ui(S->np1, n, 1);
    mpz_set_ui(S->dm, 1);
    mpz_set_ui(S->dp, 1);
    mpz_set_ui(S->D, 1);
    mpz_set_ui(S->em, 1);
    mpz_set_ui(S->ep, 1);
    ctx_init(&S->C, n, c);
    mp_size_t k = S->C.k;
    int depth = 8;
    size_t hmn = 1, hpn = 1;
    S->pool_cap = (700 + 2 * (maxtab + 64)) * (size_t)k;
    S->pool = xmalloc(sizeof(limb) * S->pool_cap);
    memset(S->pool, 0x5a, sizeof(limb) * S->pool_cap);
    H->nslot = 4 * maxtab + 64;
    S->slot_cap = H->nslot; /* field added to a4v2.c after the review (capacity check in anchor_build) */
    S->slots = calloc(H->nslot, sizeof(uint32_t));
    if (!S->slots)
        die("out of memory");
    /* the order of a4_decide */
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
    S->comp = pool_get(S, hmn);
    (void)pool_get(S, hmn); /* gq */
    (void)pool_get(S, 4);   /* w, x, y, acc */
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
    (void)pool_get(S, 2 * hpn); /* bq */
    S->tcomp = pool_get(S, 2 * hpn + 6 * (size_t)depth + 6);
    H->gb = pool_get(S, 2);
    H->yb = pool_get(S, 2);
    H->tmp = pool_get(S, 1);
    H->mark = S->pool_used;
    H->snap = xmalloc(sizeof(limb) * S->pool_cap);
}

static int in_area(const limb *p, const limb *lo, size_t residues, mp_size_t k)
{
    return p >= lo && p < lo + residues * (size_t)k;
}

static unsigned long protect_check(hstate *H)
{
    a4_t *S = H->S;
    mp_size_t k = S->C.k;
    unsigned long bad = 0;
    for (size_t i = 0; i < H->snap_len; i++) {
        const limb *p = S->pool + i;
        if (in_area(p, S->lift, 4, k) || in_area(p, S->s1, 4, k) || in_area(p, S->r1.e0, 6, k) || in_area(p, H->yb, 3, k))
            continue;
        if (*p != H->snap[i])
            bad++;
    }
    return bad;
}

static void load(hstate *H, limb *dst, const mpz_t x)
{
    ctx_t *C = &H->S->C;
    if (mpz_sgn(x) < 0 || mpz_cmp(x, H->S->n) >= 0)
        die("harness: residue out of range");
    limbs_from_mpz(H->tmp, C->k, x);
    to_form(C, dst, H->tmp);
}

static void load_ui(hstate *H, limb *dst, unsigned long x)
{
    ctx_t *C = &H->S->C;
    mpn_zero(H->tmp, C->k);
    H->tmp[0] = x;
    to_form(C, dst, H->tmp);
}

static int ask(hstate *H, int fn, int prim)
{
    a4_t *S = H->S;
    elt ye = elt_view(H->yb, S->C.k, 0);
    switch (fn) {
    case 0:
        return H->side ? t_member(S, &H->A, &ye, prim) : s_member(S, &H->A, H->yb, prim);
    default:
        return H->side ? lifted_torus(S, &H->A, &ye, prim) : lifted_scalar(S, &H->A, H->yb, prim);
    }
}

int main(void)
{
    char *line = NULL;
    size_t cap = 0;
    hstate H;
    memset(&H, 0, sizeof(H));
    mpz_t n, a, b;
    mpz_inits(n, a, b, NULL);
    static char obuf[1 << 16];
    setvbuf(stdout, obuf, _IOFBF, sizeof(obuf));
    while (getline(&line, &cap, stdin) > 0) {
        char cmd[8];
        int used = 0;
        if (sscanf(line, "%7s%n", cmd, &used) != 1)
            continue;
        const char *rest = line + used;
        if (!strcmp(cmd, "N")) {
            long c;
            unsigned long maxtab;
            if (gmp_sscanf(rest, "%Zd %ld %lu", n, &c, &maxtab) != 3)
                die("harness: bad N line");
            state_new(&H, n, c, maxtab);
            printf("N %d\n", (int)H.S->C.k);
        } else if (!strcmp(cmd, "A")) {
            int side, v, kap, gap, uses;
            unsigned long q;
            if (!H.S || gmp_sscanf(rest, "%d %lu %d %d %d %d %Zd %Zd", &side, &q, &v, &kap, &gap, &uses, a, b) != 8)
                die("harness: bad A line");
            a4_t *S = H.S;
            mp_size_t k = S->C.k;
            S->pool_used = H.mark;
            memset(S->slots, 0, H.nslot * sizeof(uint32_t));
            H.slot_used = 0;
            H.side = side;
            memset(&H.A, 0, sizeof(H.A));
            H.A.q = (uint32_t)q;
            H.A.v = v;
            H.A.kap = kap;
            H.A.gap = gap;
            H.A.use = 1;
            H.A.Q = 1;
            for (int i = 0; i < kap; i++)
                H.A.Q *= q;
            H.A.projection = H.A.Q;
            if (gap) {
                H.A.projection = 1;
                for (int i = 0; i < v + gap; i++)
                    H.A.projection *= q;
            }
            /* the table size anchor_build will choose, to check the room first */
            size_t T = q;
            if (q > A4_LINEAR_MAX) {
                double steps = sqrt(0.5 * (double)q * uses * kap);
                T = (size_t)(uint32_t)steps + 1;
                if (T > q)
                    T = q;
            }
            if (T > H.maxtab || (size_t)kap + 2 > 64)
                die("harness: anchor larger than the room asked for with N");
            load(&H, H.gb, a);
            load(&H, H.gb + k, b);
            anchor_build(S, &H.A, H.gb, side, uses, &H.slot_used);
            if (H.slot_used > H.nslot)
                die("harness: slot table overrun");
            H.snap_len = S->pool_used;
            memcpy(H.snap, S->pool, sizeof(limb) * H.snap_len);
            H.have = 1;
            printf("A %u %u\n", H.A.T, H.A.mask);
        } else if (!strcmp(cmd, "S") || !strcmp(cmd, "LS")) {
            int prim;
            if (!H.have || H.side != 0 || gmp_sscanf(rest, "%d %Zd", &prim, a) != 2)
                die("harness: bad S/LS line");
            load(&H, H.yb, a);
            printf("%d\n", ask(&H, cmd[0] == 'L', prim));
        } else if (!strcmp(cmd, "T") || !strcmp(cmd, "LT")) {
            int prim;
            if (!H.have || H.side != 1 || gmp_sscanf(rest, "%d %Zd %Zd", &prim, a, b) != 3)
                die("harness: bad T/LT line");
            load(&H, H.yb, a);
            load(&H, H.yb + H.S->C.k, b);
            printf("%d\n", ask(&H, cmd[0] == 'L', prim));
        } else if (!strcmp(cmd, "SR") || !strcmp(cmd, "TR")) {
            int fn, prim;
            unsigned long lo, hi;
            if (!H.have || sscanf(rest, "%d %d %lu %lu", &fn, &prim, &lo, &hi) != 4 || H.side != (cmd[0] == 'T'))
                die("harness: bad SR/TR line");
            if (mpz_size(H.S->n) != 1 || mpz_cmp_ui(H.S->n, hi) < 0)
                die("harness: range command needs a one-word modulus and hi <= n");
            unsigned long nn = mpz_get_ui(H.S->n);
            for (unsigned long x0 = lo; x0 < hi; x0++) {
                if (!H.side) {
                    load_ui(&H, H.yb, x0);
                    putchar('0' + ask(&H, fn, prim));
                    continue;
                }
                for (unsigned long x1 = 0; x1 < nn; x1++) {
                    load_ui(&H, H.yb, x0);
                    load_ui(&H, H.yb + H.S->C.k, x1);
                    putchar('0' + ask(&H, fn, prim));
                }
            }
            putchar('\n');
        } else if (!strcmp(cmd, "C")) {
            printf("C %lu\n", H.have ? protect_check(&H) : 0ul);
        } else {
            die("harness: unknown command");
        }
    }
    fflush(stdout);
    state_free(&H);
    mpz_clears(n, a, b, NULL);
    free(line);
    return 0;
}
