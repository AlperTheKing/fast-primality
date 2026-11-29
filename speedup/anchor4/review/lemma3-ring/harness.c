/*
 * harness.c -- review instrument for a4.c (which is included UNMODIFIED).
 *
 * Three libc calls made by a4.c are interposed with function-like macros:
 *   arc4random_buf  -> h_random   (the OS coins of a4_random_bytes)
 *   calloc          -> h_calloc   (to learn the address of the a4_t state)
 *   free            -> h_free     (to know when that state is gone)
 *
 * When the environment variable A4H_IN names a file, the first request for random
 * bytes made while a plan exists (i.e. inside the first ring round) triggers h_body():
 * it prints the plan and the anchors, then evaluates the program's own ring_round() /
 * scalar_round() on the elements listed in the file, feeding each element through the
 * random source, and exits.  Without A4H_IN the program behaves exactly like a4.
 *
 * Input lines:   R x0 x1      one ring round with z = x0 + x1 X
 *                S b          one scalar round with base b
 *                ALLR         every nonzero z of R (n < 2^31 only), summary + list of
 *                             the z that pass the Frobenius condition
 *                ALLS         every b in [1, n-1]
 * Output lines:  PLAN ..., SA ..., TA ..., then per test
 *                R x0 x1 <A|J|N|F|S|T>   A accept, J resampled (Jacobi +1), N non-unit,
 *                                        F Frobenius, S scalar membership, T torus membership
 *                S b <A|X>
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <time.h>
#include <math.h>
#include <stdbool.h>
#include <setjmp.h>
#include <gmp.h>

static void h_random(void *buf, size_t len);
static void *h_calloc(size_t a, size_t b);
static void h_free(void *p);
#define arc4random_buf(b, l) h_random((b), (l))
#define calloc(a, b) h_calloc((a), (b))
#define free(p) h_free((p))
#include "../../a4.c"
#undef free
#undef calloc
#undef arc4random_buf

static a4_t *g_S;
static int h_inside;
static const limb *h_queue[4];
static int h_qlen, h_qpos;
static jmp_buf h_jmp;

static void *h_calloc(size_t a, size_t b)
{
    void *p = calloc(a, b);
    if (a == 1 && b == sizeof(a4_t))
        g_S = p;
    return p;
}

static void h_free(void *p)
{
    if (p && p == (void *)g_S)
        g_S = NULL;
    free(p);
}

static void h_print_res(ctx_t *C, const limb *x)
{
    mp_size_t k = C->k;
    limb *tmp = malloc(sizeof(limb) * (size_t)k);
    mpz_t t;
    mpz_init(t);
    from_form(C, tmp, x);
    mpz_from_limbs(t, tmp, k);
    gmp_printf("%Zd", t);
    mpz_clear(t);
    free(tmp);
}

static char h_ring(a4_t *S, const limb *x0, const limb *x1)
{
    h_queue[0] = x0;
    h_queue[1] = x1;
    h_qlen = 2;
    h_qpos = 0;
    a4_why = "";
    h_inside = 1;
    if (setjmp(h_jmp)) {
        h_inside = 0;
        return 'J';
    }
    bool ok = ring_round(S);
    h_inside = 0;
    if (ok)
        return 'A';
    if (!strcmp(a4_why, "ring round: non-unit"))
        return 'N';
    if (!strcmp(a4_why, "ring round: Frobenius"))
        return 'F';
    if (!strcmp(a4_why, "ring round: scalar membership"))
        return 'S';
    if (!strcmp(a4_why, "ring round: torus membership"))
        return 'T';
    return '?';
}

static char h_scalar(a4_t *S, const limb *b)
{
    mpz_divexact(S->t1, S->nm1, S->dm);
    h_queue[0] = b;
    h_qlen = 1;
    h_qpos = 0;
    a4_why = "";
    h_inside = 1;
    if (setjmp(h_jmp)) {
        h_inside = 0;
        return 'J';
    }
    bool ok = scalar_round(S);
    h_inside = 0;
    return ok ? 'A' : 'X';
}

static void h_dump(a4_t *S)
{
    ctx_t *C = &S->C;
    mp_size_t k = C->k;
    gmp_printf("PLAN n=%Zd bits=%d a=%u c=%ld chain=%d tfix=%lu ns=%d nt=%d R=%d r=%d exponent=%ld dm=%Zd dp=%Zd D=%Zd E=%Zd\n",
               S->n, S->bits, S->a, S->c, S->chain, (unsigned long)S->tfix, S->ns, S->nt, S->ring_rounds,
               S->scalar_rounds, S->exponent, S->dm, S->dp, S->D, S->E);
    for (int i = 0; i < S->ns; i++) {
        anchor_t *A = &S->sa[i];
        printf("SA q=%u v=%d kap=%d Q=%llu T=%u h=", A->q, A->v, A->kap, (unsigned long long)A->Q, A->T);
        h_print_res(C, A->h);
        printf("\n");
    }
    for (int i = 0; i < S->nt; i++) {
        anchor_t *A = &S->ta[i];
        printf("TA q=%u v=%d kap=%d Q=%llu T=%u h0=", A->q, A->v, A->kap, (unsigned long long)A->Q, A->T);
        h_print_res(C, A->h);
        printf(" h1=");
        h_print_res(C, A->h + k);
        printf("\n");
    }
}

static void h_tests(a4_t *S, FILE *f)
{
    ctx_t *C = &S->C;
    mp_size_t k = C->k;
    limb *x0 = malloc(sizeof(limb) * (size_t)k), *x1 = malloc(sizeof(limb) * (size_t)k);
    mpz_t a, b;
    mpz_inits(a, b, NULL);
    char *line = NULL;
    size_t cap = 0;
    while (getline(&line, &cap, f) > 0) {
        if (!strncmp(line, "ALLR", 4)) {
            if (k != 1 || C->n[0] >= (1ull << 31))
                continue;
            unsigned long cnt[128] = {0};
            limb n = C->n[0];
            for (limb u1 = 0; u1 < n; u1++)
                for (limb u0 = 0; u0 < n; u0++) {
                    if (!u0 && !u1)
                        continue;
                    char r = h_ring(S, &u0, &u1);
                    cnt[(unsigned char)r]++;
                    if (r == 'A' || r == 'S' || r == 'T')
                        printf("Z %llu %llu %c\n", (unsigned long long)u0, (unsigned long long)u1, r);
                }
            printf("ALLR A=%lu J=%lu N=%lu F=%lu S=%lu T=%lu other=%lu\n", cnt['A'], cnt['J'], cnt['N'], cnt['F'],
                   cnt['S'], cnt['T'], cnt['?']);
        } else if (!strncmp(line, "ALLS", 4)) {
            if (k != 1 || C->n[0] >= (1ull << 31))
                continue;
            unsigned long acc = 0, rej = 0;
            limb n = C->n[0];
            for (limb u = 1; u < n; u++) {
                char r = h_scalar(S, &u);
                if (r == 'A') {
                    acc++;
                    printf("B %llu\n", (unsigned long long)u);
                } else
                    rej++;
            }
            printf("ALLS A=%lu X=%lu\n", acc, rej);
        } else if (line[0] == 'R') {
            char s0[4200], s1[4200];
            if (sscanf(line + 1, "%4199s %4199s", s0, s1) != 2)
                continue;
            mpz_set_str(a, s0, 10);
            mpz_set_str(b, s1, 10);
            limbs_from_mpz(x0, k, a);
            limbs_from_mpz(x1, k, b);
            char r = h_ring(S, x0, x1);
            gmp_printf("R %Zd %Zd %c\n", a, b, r);
        } else if (line[0] == 'S') {
            char s0[4200];
            if (sscanf(line + 1, "%4199s", s0) != 1)
                continue;
            mpz_set_str(a, s0, 10);
            limbs_from_mpz(x0, k, a);
            char r = h_scalar(S, x0);
            gmp_printf("S %Zd %c\n", a, r);
        }
    }
    printf("END\n");
    fflush(stdout);
    exit(0);
}

static void h_body(const char *path)
{
    h_dump(g_S);
    FILE *f = fopen(path, "r");
    if (!f) {
        printf("NOINPUT\n");
        fflush(stdout);
        exit(0);
    }
    h_tests(g_S, f);
}

/* ---- synthetic state: ring_round / anchor_build / the membership code of a4.c on
   anchors supplied by the caller (the hypothesis of Lemma 3), bypassing the fixed chain.
   The allocation mirrors a4_decide.  File (A4H_SYN):
       N n c uses
       SAN q v kap g            scalar anchor of exact order q^v
       TAN q v kap g0 g1        torus anchor of exact order q^v
       BUILD
       <test lines as above>                                                          */
static void h_synthetic(const char *path)
{
    FILE *f = fopen(path, "r");
    if (!f)
        die("A4H_SYN: cannot open");
    char *line = NULL;
    size_t cap = 0;
    mpz_t n, g0, g1;
    mpz_inits(n, g0, g1, NULL);
    long c = 0;
    int uses = 1;
    int ns = 0, nt = 0;
    static uint32_t sq[A4_MAX_ANCHOR], tq[A4_MAX_ANCHOR];
    static int sv[A4_MAX_ANCHOR], sk[A4_MAX_ANCHOR], tv[A4_MAX_ANCHOR], tk[A4_MAX_ANCHOR];
    static mpz_t sg[A4_MAX_ANCHOR], tg0[A4_MAX_ANCHOR], tg1[A4_MAX_ANCHOR];
    char buf0[5000], buf1[5000], buf2[5000];
    while (getline(&line, &cap, f) > 0) {
        if (!strncmp(line, "BUILD", 5))
            break;
        if (line[0] == 'N') {
            sscanf(line + 1, "%4999s %ld %d", buf0, &c, &uses);
            mpz_set_str(n, buf0, 10);
        } else if (!strncmp(line, "SAN", 3)) {
            unsigned q;
            sscanf(line + 3, "%u %d %d %4999s", &q, &sv[ns], &sk[ns], buf0);
            sq[ns] = q;
            mpz_init_set_str(sg[ns], buf0, 10);
            ns++;
        } else if (!strncmp(line, "TAN", 3)) {
            unsigned q;
            sscanf(line + 3, "%u %d %d %4999s %4999s", &q, &tv[nt], &tk[nt], buf1, buf2);
            tq[nt] = q;
            mpz_init_set_str(tg0[nt], buf1, 10);
            mpz_init_set_str(tg1[nt], buf2, 10);
            nt++;
        }
    }
    a4_t *S = calloc(1, sizeof(*S));
    S->bits = (int)mpz_sizeinbase(n, 2);
    S->c = c;
    mpz_init_set(S->n, n);
    mpz_inits(S->nm1, S->np1, S->dm, S->dp, S->D, S->E, S->t1, S->t2, S->t3, NULL);
    mpz_sub_ui(S->nm1, n, 1);
    mpz_add_ui(S->np1, n, 1);
    ctx_init(&S->C, n, c);
    ctx_t *C = &S->C;
    mp_size_t k = C->k;
    size_t tab = 0, nslot = 0;
    for (int i = 0; i < ns; i++) {
        size_t T = sq[i] <= A4_LINEAR_MAX ? sq[i] : (size_t)sqrt(0.5 * sq[i] * (double)uses * sk[i]) + 2;
        tab += T + (size_t)sk[i] + 2;
        nslot += 4 * T + 8;
    }
    for (int i = 0; i < nt; i++) {
        size_t T = tq[i] <= A4_LINEAR_MAX ? tq[i] : (size_t)sqrt(0.5 * tq[i] * (double)uses * tk[i]) + 2;
        tab += 2 * (T + (size_t)tk[i] + 2);
        nslot += 4 * T + 8;
    }
    int depth = 8;
    S->pool_cap = ((size_t)ns * 4 + 2 * (size_t)depth + 8 + 130 + tab + 2 * (size_t)nt * 4 + 6 * (size_t)depth +
                   2 * (8 + 128) + 600) * (size_t)k;
    S->pool = xmalloc(sizeof(limb) * S->pool_cap);
    S->slots = calloc(nslot ? nslot : 1, sizeof(uint32_t));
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
    S->comp = pool_get(S, (size_t)(ns ? ns : 1));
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
    S->tcomp = pool_get(S, 2 * (size_t)nt + 6 * (size_t)depth + 6);
    mpz_set_ui(S->dm, 1);
    mpz_set_ui(S->dp, 1);
    limb *tmp = pool_get(S, 1);
    for (int i = 0; i < ns; i++) {
        anchor_t *A = &S->sa[S->ns++];
        A->q = sq[i];
        A->v = sv[i];
        A->kap = sk[i];
        A->Q = 1;
        for (int j = 0; j < sk[i]; j++)
            A->Q *= sq[i];
        limb *g = pool_get(S, 1);
        limbs_from_mpz(tmp, k, sg[i]);
        to_form(C, g, tmp);
        anchor_build(S, A, g, 0, uses, &slot_used);
        mpz_mul_ui(S->dm, S->dm, A->Q);
    }
    for (int i = 0; i < nt; i++) {
        anchor_t *A = &S->ta[S->nt++];
        A->q = tq[i];
        A->v = tv[i];
        A->kap = tk[i];
        A->Q = 1;
        for (int j = 0; j < tk[i]; j++)
            A->Q *= tq[i];
        limb *g = pool_get(S, 2);
        limbs_from_mpz(tmp, k, tg0[i]);
        to_form(C, g, tmp);
        limbs_from_mpz(tmp, k, tg1[i]);
        to_form(C, g + k, tmp);
        anchor_build(S, A, g, 1, uses, &slot_used);
        mpz_mul_ui(S->dp, S->dp, A->Q);
    }
    /* the two branches of a4_decide for the long exponent */
    if (S->nt) {
        mpz_mul(S->t1, S->dm, S->dp);
        mpz_fdiv_q(S->E, n, S->t1);
    } else {
        mpz_divexact(S->E, S->nm1, S->dm);
    }
    h_dump(S);
    h_tests(S, f);
}

__attribute__((constructor)) static void h_ctor(void)
{
    const char *path = getenv("A4H_SYN");
    if (path) {
        primes_init(4096);
        h_synthetic(path);
        exit(0);
    }
}

static void h_random(void *buf, size_t len)
{
    if (h_inside) {
        if (h_qpos >= h_qlen)
            longjmp(h_jmp, 1);
        memcpy(buf, h_queue[h_qpos++], len);
        return;
    }
    const char *path = getenv("A4H_IN");
    if (path && g_S)
        h_body(path);
    arc4random_buf(buf, len);
}
