/*
 * harness.c -- reviewer's driver for the scalar-round code path of ../../a4.c
 *
 * a4.c is included UNMODIFIED.  Three preprocessor redirections make its internals
 * testable without touching the file:
 *   - arc4random_buf is renamed, so the "OS coins" come from this file: the next coin is
 *     whatever integer the harness wants a4_uniform() to return;
 *   - the two call sites `ring_round(S)` and `scalar_round(S)` inside a4_decide() are
 *     routed to hooks (the definitions themselves are renamed *_real and stay as they
 *     are).  The trick: `ring_round(x)` pastes its first argument token, which is `a4_t`
 *     in the definition and `S` at the call site.
 *
 * Modes (one request per input line on stdin; every line of output starts with a tag):
 *
 *   A n k mode bound nb [b ...]
 *       "real state": run a4_decide(n, k) with --no-trial --no-sqft3, a4_mode = mode,
 *       -B bound (0 = default).  When the decision reaches its first ring round, the hook
 *       dumps the scalar anchors that a4_decide built, sets t1 = (n-1)/dm exactly as
 *       a4.c:1589 does, and calls the real scalar_round() with coin b for every b in
 *       [1,n-1] (nb = 0) or for the listed b.  Then it aborts the decision.
 *
 *   B n uses m  [q v kap g]*m  nb [b ...]
 *       "synthetic state": an a4_t is allocated in the same order as a4_decide does, the
 *       real anchor_build() is called for each given (q, v, kap, g) with the given
 *       `uses`, dm = prod q^kap, and the real scalar_round() is run as above.
 *
 * Output per request:
 *   R <n> hook=<0|1> verdict=<..> why=<..> a=<a> c=<c> chain=<..> dm=<dm> R=<R> r=<r> ns=<ns>
 *   H <q> <v> <kap> <T> <h>           one line per scalar anchor in use (h as plain integer)
 *   X count=<accepted> sum=<sum of accepted b mod 2^64> xor=<xor of b*K mod 2^64> total=<tested>
 *   L <accepted b ...>                 (exhaustive mode, at most 4096 values)
 *   M <0/1 string>                     (listed-b mode)
 */
#include <stddef.h>
void h_random_buf(void *buf, size_t n);
#define arc4random_buf h_random_buf
static int h_ring_round_call(void *S);
static int h_scalar_round_call(void *S);
#define ring_round(x) H_RR_##x )
#define H_RR_a4_t ring_round_real(a4_t
#define H_RR_S h_ring_round_call((void *)S
#define scalar_round(x) H_SR_##x )
#define H_SR_a4_t scalar_round_real(a4_t
#define H_SR_S h_scalar_round_call((void *)S
/* a4.c defines the program's main(); its `selftest` sub-command is routed to this
   file's driver in the same way (declaration/definition have the argument `void`, the
   call site has an empty argument):  ./harness selftest < requests */
static int h_driver(void);
#define run_selftest(x) H_ST_##x )
#define H_ST_void run_selftest_real(void
#define H_ST_ h_driver(
#include "../../a4.c"
#undef ring_round
#undef scalar_round
#undef run_selftest

/* ---------------------------------------------------------------- coins */
static mpz_t h_coin;         /* value the next a4_uniform() must return */
static unsigned long h_coin_draws;

static int h_mode_e;         /* mode E: random coins, rounds run by a4_decide itself */
static rng_t h_rng = {0x1234abcd5678ef01ULL};
static unsigned long long h_e_total, h_e_acc, h_e_t1bad, h_e_ring;

void h_random_buf(void *buf, size_t n)
{
    if (h_mode_e) {
        unsigned char *p = buf;
        while (n) {
            uint64_t x = rng_next(&h_rng);
            size_t take = n < 8 ? n : 8;
            memcpy(p, &x, take);
            p += take;
            n -= take;
        }
        return;
    }
    /* little-endian limbs of h_coin, zero padded */
    memset(buf, 0, n);
    size_t cnt = 0;
    if (mpz_sizeinbase(h_coin, 2) > 8 * n)
        die("coin too large");
    mpz_export(buf, &cnt, -1, 1, 0, 0, h_coin);
    h_coin_draws++;
}

/* ---------------------------------------------------------------- request state */
static int h_nb;             /* 0: exhaustive */
static mpz_t *h_b;
static int h_hook_reached;
static int h_in_hook;

static void dump_anchors(a4_t *S)
{
    ctx_t *C = &S->C;
    mpz_t t;
    mpz_init(t);
    limb *tmp = xmalloc(sizeof(limb) * (size_t)C->k);
    for (int i = 0; i < S->ns; i++) {
        anchor_t *A = &S->sa[i];
        from_form(C, tmp, A->h);
        mpz_from_limbs(t, tmp, C->k);
        gmp_printf("H %u %d %d %u %Zd\n", A->q, A->v, A->kap, A->T, t);
    }
    free(tmp);
    mpz_clear(t);
}

/* run the real scalar_round on the state S for the requested coins */
static void run_scalar_rounds(a4_t *S)
{
    uint64_t count = 0, sum = 0, xr = 0, total = 0;
    if (h_nb == 0) {
        if (mpz_sizeinbase(S->n, 2) > 40)
            die("exhaustive mode needs n < 2^40");
        uint64_t n = mpz_get_ui(S->n);
        uint64_t *list = xmalloc(sizeof(uint64_t) * 4096);
        size_t nl = 0;
        for (uint64_t b = 1; b < n; b++) {
            mpz_set_ui(h_coin, b);
            unsigned long before = h_coin_draws;
            bool ok = scalar_round_real(S);
            if (h_coin_draws != before + 1)
                die("scalar_round drew more than one coin");
            total++;
            if (ok) {
                count++;
                sum += b;
                xr ^= b * 0x9E3779B97F4A7C15ULL;
                if (nl < 4096)
                    list[nl++] = b;
            }
        }
        printf("X count=%llu sum=%llu xor=%llu total=%llu\n", (unsigned long long)count, (unsigned long long)sum,
               (unsigned long long)xr, (unsigned long long)total);
        printf("L");
        if (count <= 4096)
            for (size_t i = 0; i < nl; i++)
                printf(" %llu", (unsigned long long)list[i]);
        else
            printf(" -");
        printf("\n");
        free(list);
    } else {
        char *bits = xmalloc((size_t)h_nb + 1);
        for (int i = 0; i < h_nb; i++) {
            mpz_set(h_coin, h_b[i]);
            unsigned long before = h_coin_draws;
            bool ok = scalar_round_real(S);
            if (h_coin_draws != before + 1)
                die("scalar_round drew more than one coin (coin out of range?)");
            bits[i] = ok ? '1' : '0';
            count += ok;
            total++;
        }
        bits[h_nb] = 0;
        printf("X count=%llu sum=0 xor=0 total=%llu\n", (unsigned long long)count, (unsigned long long)total);
        printf("M %s\n", bits);
        free(bits);
    }
}

static int h_ring_round_call(void *Sv)
{
    a4_t *S = Sv;
    h_hook_reached = 1;
    if (h_mode_e) {
        h_e_ring++;
        return 1; /* pretend the ring round passed; a4_decide goes on to its scalar rounds */
    }
    h_in_hook = 1;
    gmp_printf("R %Zd hook=1 a=%u c=%ld chain=%d dm=%Zd R=%d r=%d ns=%d nt=%d exponent=%ld\n", S->n, S->a, S->c, S->chain,
               S->dm, S->ring_rounds, S->scalar_rounds, S->ns, S->nt, S->exponent);
    dump_anchors(S);
    /* a4.c:1589 */
    mpz_divexact(S->t1, S->nm1, S->dm);
    run_scalar_rounds(S);
    h_in_hook = 0;
    return 0; /* abort the decision ("goto done") */
}

static int h_scalar_round_call(void *Sv)
{
    a4_t *S = Sv;
    if (!h_mode_e)
        die("unexpected scalar_round call");
    /* the exponent a4_decide left in t1 must be (n-1)/dm at every scalar round */
    mpz_t e;
    mpz_init(e);
    mpz_divexact(e, S->nm1, S->dm);
    if (mpz_cmp(e, S->t1) != 0)
        h_e_t1bad++;
    mpz_clear(e);
    h_e_total++;
    if (scalar_round_real(S))
        h_e_acc++;
    return 1; /* keep going: every planned scalar round is sampled */
}

/* ---------------------------------------------------------------- mode B */
static void mode_b(const mpz_t n, int uses, int m, uint32_t *q, int *v, int *kap, mpz_t *g)
{
    a4_t *S = calloc(1, sizeof(*S));
    if (!S)
        die("out of memory");
    mpz_init_set(S->n, n);
    mpz_inits(S->nm1, S->np1, S->dm, S->dp, S->D, S->E, S->t1, S->t2, S->t3, NULL);
    mpz_sub_ui(S->nm1, n, 1);
    mpz_add_ui(S->np1, n, 1);
    ctx_init(&S->C, n, -1);
    ctx_t *C = &S->C;
    mp_size_t k = C->k;
    size_t tab = 0, nslot = 0;
    for (int i = 0; i < m; i++) {
        size_t T = q[i] <= A4_LINEAR_MAX ? q[i] : (size_t)sqrt(0.5 * q[i] * (double)uses * kap[i]) + 2;
        if (T > q[i])
            T = q[i];
        tab += T + (size_t)kap[i] + 2;
        nslot += 4 * T + 8;
    }
    int depth = 8;
    S->pool_cap = ((size_t)m * 3 + 2 * (size_t)depth + 8 + 130 + tab + 600) * (size_t)k;
    S->pool = xmalloc(sizeof(limb) * S->pool_cap);
    S->slots = calloc(nslot ? nslot : 1, sizeof(uint32_t));
    size_t slot_used = 0;
    /* same order as a4_decide */
    S->s1 = pool_get(S, 1);
    S->s2 = pool_get(S, 1);
    S->s3 = pool_get(S, 1);
    S->s4 = pool_get(S, 1);
    S->s5 = pool_get(S, 2 * (size_t)depth + 2);
    S->s6 = pool_get(S, 1);
    S->W.tab = pool_get(S, 128);
    S->W.sq = pool_get(S, 1);
    S->W.acc = pool_get(S, 1);
    S->comp = pool_get(S, (size_t)m);
    limb *gq = pool_get(S, (size_t)m);
    limb *plain = pool_get(S, 1);
    mpz_set_ui(S->dm, 1);
    for (int i = 0; i < m; i++) {
        limbs_from_mpz(plain, k, g[i]);
        to_form(C, gq + (size_t)i * k, plain);
        anchor_t *A = &S->sa[S->ns++];
        A->q = q[i];
        A->v = v[i];
        A->kap = kap[i];
        A->Q = 1;
        for (int j = 0; j < kap[i]; j++)
            A->Q *= q[i];
        anchor_build(S, A, gq + (size_t)i * k, 0, uses, &slot_used);
        mpz_mul_ui(S->dm, S->dm, A->Q);
        if (slot_used > (nslot ? nslot : 1))
            die("slot overflow in harness");
    }
    gmp_printf("R %Zd hook=1 a=0 c=0 chain=-1 dm=%Zd R=0 r=%d ns=%d nt=0 exponent=0\n", S->n, S->dm, uses, S->ns);
    dump_anchors(S);
    mpz_divexact(S->t1, S->nm1, S->dm);
    run_scalar_rounds(S);
    free(S->pool);
    free(S->slots);
    ctx_clear(&S->C);
    mpz_clears(S->n, S->nm1, S->np1, S->dm, S->dp, S->D, S->E, S->t1, S->t2, S->t3, NULL);
    free(S);
}

/* ---------------------------------------------------------------- driver */
static char *next_tok(char **p)
{
    char *s = *p;
    while (*s == ' ' || *s == '\t')
        s++;
    if (!*s || *s == '\n')
        return NULL;
    char *e = s;
    while (*e && *e != ' ' && *e != '\t' && *e != '\n')
        e++;
    if (*e)
        *e++ = 0;
    *p = e;
    return s;
}

static int h_driver(void)
{
    char *line = NULL;
    size_t cap = 0;
    mpz_t n;
    mpz_init(n);
    mpz_init(h_coin);
    a4_os_random = 1; /* coins come through the renamed arc4random_buf */
    while (getline(&line, &cap, stdin) > 0) {
        char *p = line, *tok = next_tok(&p);
        if (!tok || tok[0] == '#')
            continue;
        char mode = tok[0];
        if (mode == 'A') {
            mpz_set_str(n, next_tok(&p), 10);
            int k_target = atoi(next_tok(&p));
            a4_mode = atoi(next_tok(&p));
            a4_bound_override = (uint32_t)strtoul(next_tok(&p), NULL, 10);
            h_nb = atoi(next_tok(&p));
            h_b = xmalloc(sizeof(mpz_t) * (size_t)(h_nb ? h_nb : 1));
            for (int i = 0; i < h_nb; i++)
                mpz_init_set_str(h_b[i], next_tok(&p), 10);
            a4_no_trial = 1;
            a4_no_sqft3 = 1;
            h_hook_reached = 0;
            a4_result_t Rr;
            mpz_set_ui(h_coin, 1);
            a4_decide(n, k_target, &Rr);
            if (!h_hook_reached)
                gmp_printf("R %Zd hook=0 verdict=%s why=%s a=%u c=%ld fallback=%d\n", n, verdict_name(Rr.verdict),
                           Rr.why[0] ? Rr.why : "-", Rr.a, Rr.c, Rr.fallback);
            for (int i = 0; i < h_nb; i++)
                mpz_clear(h_b[i]);
            free(h_b);
        } else if (mode == 'B') {
            mpz_set_str(n, next_tok(&p), 10);
            int uses = atoi(next_tok(&p));
            int m = atoi(next_tok(&p));
            uint32_t q[A4_MAX_ANCHOR];
            int v[A4_MAX_ANCHOR], kap[A4_MAX_ANCHOR];
            mpz_t g[A4_MAX_ANCHOR];
            if (m < 1 || m > A4_MAX_ANCHOR)
                die("bad anchor count");
            for (int i = 0; i < m; i++) {
                q[i] = (uint32_t)strtoul(next_tok(&p), NULL, 10);
                v[i] = atoi(next_tok(&p));
                kap[i] = atoi(next_tok(&p));
                mpz_init_set_str(g[i], next_tok(&p), 10);
            }
            h_nb = atoi(next_tok(&p));
            h_b = xmalloc(sizeof(mpz_t) * (size_t)(h_nb ? h_nb : 1));
            for (int i = 0; i < h_nb; i++)
                mpz_init_set_str(h_b[i], next_tok(&p), 10);
            mode_b(n, uses, m, q, v, kap, g);
            for (int i = 0; i < h_nb; i++)
                mpz_clear(h_b[i]);
            free(h_b);
            for (int i = 0; i < m; i++)
                mpz_clear(g[i]);
        } else if (mode == 'E') {
            /* E n k mode bound trials: a4_decide runs its own scalar-round loop on random
               coins; the ring rounds are skipped.  Reports the acceptance frequency. */
            mpz_set_str(n, next_tok(&p), 10);
            int k_target = atoi(next_tok(&p));
            a4_mode = atoi(next_tok(&p));
            a4_bound_override = (uint32_t)strtoul(next_tok(&p), NULL, 10);
            long trials = atol(next_tok(&p));
            a4_no_trial = 1;
            a4_no_sqft3 = 1;
            h_mode_e = 1;
            h_e_total = h_e_acc = h_e_t1bad = h_e_ring = 0;
            a4_result_t Rr;
            int planned = -1;
            for (long i = 0; i < trials; i++) {
                a4_decide(n, k_target, &Rr);
                planned = Rr.scalar_rounds;
            }
            gmp_printf("E %Zd trials=%ld ring_calls=%llu scalar_rounds_planned=%d scalar_calls=%llu accepted=%llu t1_wrong=%llu dm=%s\n",
                       n, trials, h_e_ring, planned, h_e_total, h_e_acc, h_e_t1bad, Rr.dm[0] ? Rr.dm : "-");
            h_mode_e = 0;
        } else {
            die("unknown mode");
        }
        fflush(stdout);
    }
    free(line);
    return 0;
}
