/*
 * harness.c -- reviewer's white-box harness around the unmodified a4.c.
 *
 * a4_copy.c is produced by build.sh from ../../a4.c with one textual change: the name of
 * its main().  Nothing else is touched.  The harness intercepts three library calls by
 * macros (arc4random_buf, calloc, free) in order to
 *   - learn the address of the a4_t state of the running decision,
 *   - detect the first random draw (= start of the first ring round; everything before
 *     is deterministic), and at that moment
 *   - call the program's own ring_round() / scalar_round() with scripted coins.
 *
 * Modes
 *   scan LO HI K MODE BOUND           odd n in [LO,HI): which reach the random rounds
 *   full N K MODE BOUND [codes]       every z of R and every b: acceptance counts
 *   list N K MODE BOUND               stdin lines "z z0 z1" / "b x": evaluate those coins
 *   plan K MODE BOUND                 stdin: one n per line: dump the plan (any size)
 * MODE: 0 automatic, 1 = -S, 2 = -J.  BOUND 0 = program default.  Always --no-trial
 * unless the environment variable RV_TRIAL=1 is set; RV_NOSQFT3=1 gives --no-sqft3.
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

static void hook_random(void *buf, size_t len);
static void *hook_calloc(size_t a, size_t b);
static void hook_free(void *p);
#define arc4random_buf hook_random
#define calloc(a, b) hook_calloc(a, b)
#define free(p) hook_free(p)
#include "a4_copy.c"
#undef arc4random_buf
#undef calloc
#undef free

static a4_t *g_S;          /* state of the running decision (NULL outside) */
static int g_scripted;     /* 1: coins come from g_script */
static mpz_t g_script[4];
static int g_script_n, g_script_i;
static jmp_buf g_jmp;
static int g_first_seen;   /* first random draw of this decision already handled */
static void (*g_on_first)(a4_t *S);
static int g_reached;      /* the decision reached the random rounds */

static void *hook_calloc(size_t a, size_t b)
{
    void *p = calloc(a, b);
    if (a == 1 && b == sizeof(a4_t))
        g_S = p;
    return p;
}

static void hook_free(void *p)
{
    if (p && p == (void *)g_S)
        g_S = NULL;
    free(p);
}

static void hook_random(void *buf, size_t len)
{
    if (g_scripted) {
        if (g_script_i >= g_script_n)
            longjmp(g_jmp, 1);
        memset(buf, 0, len);
        size_t cnt = 0;
        if (mpz_sizeinbase(g_script[g_script_i], 2) > 8 * len)
            die("scripted coin too large");
        mpz_export(buf, &cnt, -1, 1, -1, 0, g_script[g_script_i]);
        g_script_i++;
        return;
    }
    if (g_S && !g_first_seen) {
        g_first_seen = 1;
        g_reached = 1;
        if (g_on_first)
            g_on_first(g_S);
    }
    arc4random_buf(buf, len);
}

static int why_code(void)
{
    if (!strcmp(a4_why, "ring round: non-unit"))
        return 1;
    if (!strcmp(a4_why, "ring round: Frobenius"))
        return 2;
    if (!strcmp(a4_why, "ring round: scalar membership"))
        return 3;
    if (!strcmp(a4_why, "ring round: torus membership"))
        return 4;
    return 7;
}

/* 0 accepted, 1..4 rejected (reason), 9 = resampled (Jacobi symbol +1) */
static int try_ring(a4_t *S)
{
    g_script_i = 0;
    g_script_n = 2;
    g_scripted = 1;
    int res;
    if (setjmp(g_jmp) == 0) {
        a4_why = "";
        res = ring_round(S) ? 0 : why_code();
    } else {
        res = 9;
    }
    g_scripted = 0;
    return res;
}

static int try_scalar(a4_t *S)
{
    g_script_i = 0;
    g_script_n = 1;
    g_scripted = 1;
    int res;
    if (setjmp(g_jmp) == 0) {
        res = scalar_round(S) ? 0 : 3;
    } else {
        res = 9;
    }
    g_scripted = 0;
    return res;
}

static void dump_plan(a4_t *S, FILE *f)
{
    ctx_t *C = &S->C;
    mp_size_t k = C->k;
    mpz_t t;
    mpz_init(t);
    limb *tmp = xmalloc(sizeof(limb) * (size_t)k);
    gmp_fprintf(f, "n=%Zd bits=%d a=%u c=%ld t=%lu chain=%d R=%d r=%d e=%ld D=%Zd dm=%Zd dp=%Zd ns=%d nt=%d sa=", S->n,
                S->bits, S->a, S->c, (unsigned long)S->tfix, S->chain, S->ring_rounds, S->scalar_rounds, S->exponent,
                S->D, S->dm, S->dp, S->ns, S->nt);
    for (int i = 0; i < S->ns; i++) {
        anchor_t *A = &S->sa[i];
        from_form(C, tmp, A->h);
        mpz_from_limbs(t, tmp, k);
        gmp_fprintf(f, "%s%u:%d:%d:%Zd", i ? ";" : "", A->q, A->v, A->kap, t);
    }
    if (!S->ns)
        fprintf(f, "-");
    fprintf(f, " ta=");
    for (int i = 0; i < S->nt; i++) {
        anchor_t *A = &S->ta[i];
        from_form(C, tmp, A->h);
        mpz_from_limbs(t, tmp, k);
        gmp_fprintf(f, "%s%u:%d:%d:%Zd", i ? ";" : "", A->q, A->v, A->kap, t);
        from_form(C, tmp, A->h + k);
        mpz_from_limbs(t, tmp, k);
        gmp_fprintf(f, ":%Zd", t);
    }
    if (!S->nt)
        fprintf(f, "-");
    free(tmp);
    mpz_clear(t);
}

/* ---- mode full ---- */
static int g_codes;

static void on_first_full(a4_t *S)
{
    unsigned long n = mpz_get_ui(S->n);
    unsigned long denom = 0, acc = 0, cnt[10] = {0};
    char *codes = g_codes ? xmalloc((size_t)n * n + 2) : NULL;
    for (unsigned long z0 = 0; z0 < n; z0++)
        for (unsigned long z1 = 0; z1 < n; z1++) {
            if (!z0 && !z1) {
                if (codes)
                    codes[0] = '8';
                continue;
            }
            mpz_set_ui(g_script[0], z0);
            mpz_set_ui(g_script[1], z1);
            int res = try_ring(S);
            cnt[res]++;
            if (res != 9)
                denom++;
            if (res == 0)
                acc++;
            if (codes)
                codes[z0 * n + z1] = (char)('0' + res);
        }
    /* scalar rounds: the exponent (n-1)/dm lives in t1 */
    mpz_divexact(S->t1, S->nm1, S->dm);
    unsigned long accb = 0;
    char *bcodes = g_codes ? xmalloc((size_t)n + 2) : NULL;
    for (unsigned long b = 1; b < n; b++) {
        mpz_set_ui(g_script[0], b);
        mpz_divexact(S->t1, S->nm1, S->dm);
        int res = try_scalar(S);
        if (res == 0)
            accb++;
        if (bcodes)
            bcodes[b - 1] = (char)('0' + res);
    }
    printf("FULL ");
    dump_plan(S, stdout);
    printf(" denom=%lu acc=%lu nonunit=%lu frob=%lu smem=%lu tmem=%lu resampled=%lu accb=%lu", denom, acc, cnt[1],
           cnt[2], cnt[3], cnt[4], cnt[9], accb);
    if (codes) {
        codes[(size_t)n * n] = 0;
        bcodes[n - 1] = 0;
        printf(" zcodes=%s bcodes=%s", codes, bcodes);
        free(codes);
        free(bcodes);
    }
    printf("\n");
}

/* ---- mode list ---- */
static void on_first_list(a4_t *S)
{
    char *line = NULL;
    size_t cap = 0;
    unsigned long nz = 0, accz = 0, nb = 0, accb = 0, cnt[10] = {0};
    char a[70000], b[70000];
    while (getline(&line, &cap, stdin) > 0) {
        if (line[0] == 'z') {
            if (sscanf(line + 1, "%69999s %69999s", a, b) != 2)
                continue;
            mpz_set_str(g_script[0], a, 10);
            mpz_set_str(g_script[1], b, 10);
            int res = try_ring(S);
            nz++;
            cnt[res]++;
            if (res == 0)
                accz++;
        } else if (line[0] == 'b') {
            if (sscanf(line + 1, "%69999s", a) != 1)
                continue;
            mpz_set_str(g_script[0], a, 10);
            mpz_divexact(S->t1, S->nm1, S->dm);
            int res = try_scalar(S);
            nb++;
            if (res == 0)
                accb++;
        }
    }
    free(line);
    printf("LIST ");
    dump_plan(S, stdout);
    printf(" nz=%lu accz=%lu nonunit=%lu frob=%lu smem=%lu tmem=%lu resampled=%lu nb=%lu accb=%lu\n", nz, accz,
           cnt[1], cnt[2], cnt[3], cnt[4], cnt[9], nb, accb);
}

static void on_first_plan(a4_t *S)
{
    printf("PLAN ");
    dump_plan(S, stdout);
    printf("\n");
}

static int is_prime_ul(unsigned long x)
{
    if (x < 2)
        return 0;
    for (unsigned long p = 2; p * p <= x; p++)
        if (x % p == 0)
            return 0;
    return 1;
}

int main(int argc, char **argv)
{
    for (int i = 0; i < 4; i++)
        mpz_init(g_script[i]);
    if (argc < 2)
        die("usage");
    a4_no_trial = getenv("RV_TRIAL") ? 0 : 1;
    a4_no_sqft3 = getenv("RV_NOSQFT3") ? 1 : 0;
    mpz_t n;
    mpz_init(n);
    a4_result_t Rr;
    if (!strcmp(argv[1], "scan") && argc >= 7) {
        unsigned long lo = strtoul(argv[2], NULL, 10), hi = strtoul(argv[3], NULL, 10);
        int k = atoi(argv[4]);
        a4_mode = atoi(argv[5]);
        a4_bound_override = (uint32_t)strtoul(argv[6], NULL, 10);
        int only_comp = argc >= 8 ? atoi(argv[7]) : 1;
        g_on_first = on_first_plan;
        for (unsigned long x = lo | 1; x < hi; x += 2) {
            int pr = is_prime_ul(x);
            if (only_comp && pr)
                g_on_first = NULL;
            else
                g_on_first = on_first_plan;
            mpz_set_ui(n, x);
            g_S = NULL;
            g_first_seen = 0;
            g_reached = 0;
            a4_decide(n, k, &Rr);
            if (pr && Rr.verdict == A4_COMPOSITE)
                printf("PRIME-REJECTED %lu why=%s\n", x, Rr.why);
            if (!pr && Rr.verdict != A4_COMPOSITE)
                printf("COMPOSITE-ACCEPTED %lu e=%ld fallback=%d why=%s\n", x, Rr.exponent, Rr.fallback, Rr.why);
        }
        return 0;
    }
    if ((!strcmp(argv[1], "full") || !strcmp(argv[1], "list")) && argc >= 6) {
        mpz_set_str(n, argv[2], 10);
        int k = atoi(argv[3]);
        a4_mode = atoi(argv[4]);
        a4_bound_override = (uint32_t)strtoul(argv[5], NULL, 10);
        g_codes = argc >= 7 && !strcmp(argv[6], "codes");
        g_on_first = !strcmp(argv[1], "full") ? on_first_full : on_first_list;
        g_S = NULL;
        g_first_seen = 0;
        g_reached = 0;
        a4_decide(n, k, &Rr);
        if (!g_reached)
            gmp_printf("NOROUNDS n=%Zd verdict=%s e=%ld fallback=%d why=%s\n", n, verdict_name(Rr.verdict), Rr.exponent,
                       Rr.fallback, Rr.why);
        return 0;
    }
    if (!strcmp(argv[1], "plan") && argc >= 5) {
        int k = atoi(argv[2]);
        a4_mode = atoi(argv[3]);
        a4_bound_override = (uint32_t)strtoul(argv[4], NULL, 10);
        char *line = NULL;
        size_t cap = 0;
        g_on_first = on_first_plan;
        while (getline(&line, &cap, stdin) > 0) {
            line[strcspn(line, "\r\n")] = 0;
            if (!*line || mpz_set_str(n, line, 10) != 0)
                continue;
            g_S = NULL;
            g_first_seen = 0;
            g_reached = 0;
            a4_decide(n, k, &Rr);
            gmp_printf("RESULT n=%Zd reached=%d verdict=%s e=%ld fallback=%d ring=%d scalar=%d why=%s\n", n, g_reached,
                       verdict_name(Rr.verdict), Rr.exponent, Rr.fallback, Rr.ring_rounds, Rr.scalar_rounds, Rr.why);
            fflush(stdout);
        }
        free(line);
        return 0;
    }
    die("usage");
    return 2;
}
