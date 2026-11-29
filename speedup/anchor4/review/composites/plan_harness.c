/*
 * plan_harness.c -- reviewer's harness around the UNMODIFIED a4.c (included below).
 *
 * a4 -v prints the plan (anchors, D, exponent) only when the verdict is not "composite".
 * For the statistical test we need the plan of every composite that reaches the random
 * rounds, whether or not a particular run accepts.  a4_decide() releases its state with
 *     mpz_clears(S->n, S->nm1, S->np1, S->dm, S->dp, S->D, S->E, S->t1, S->t2, S->t3, NULL);
 * so this file redirects mpz_clears to a function that copies dm, dp, D before clearing.
 * Nothing else is changed: the decision code is the author's translation unit.
 *
 * The program entry is harness_main (linked with -Wl,-e,_harness_main); a4.c's own main
 * is compiled but not used.
 *
 * Usage:
 *   plan_harness scan  LO HI KLIST MODES [flags]   every odd composite non-square n in [LO,HI)
 *   plan_harness list  KLIST MODES [flags]          n from stdin (one per line)
 *   plan_harness mc    N K MODE COUNT [flags]       COUNT decisions with the OS generator
 * KLIST: comma separated targets; MODES: string over the letters A (automatic), S, J.
 * flags: notrial, nosqft3, B=<bound>, all (print also inputs that do not reach the rounds)
 * Output (scan/list), one line per (n, k, mode) that reaches the random rounds or a fallback:
 *   n k mode verdict fallback E R r chain t a c dm dp D why
 */
#include <gmp.h>
#include <stdarg.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static mpz_t cap_dm, cap_dp, cap_D;
static int cap_valid;

static void harness_clears(mpz_ptr x, ...)
{
    mpz_ptr arr[32];
    int cnt = 0;
    va_list ap;
    va_start(ap, x);
    for (mpz_ptr p = x; p != NULL && cnt < 32; p = va_arg(ap, mpz_ptr))
        arr[cnt++] = p;
    va_end(ap);
    if (cnt == 10) { /* the call at the end of a4_decide */
        mpz_set(cap_dm, arr[3]);
        mpz_set(cap_dp, arr[4]);
        mpz_set(cap_D, arr[5]);
        cap_valid = 1;
    }
    for (int i = 0; i < cnt; i++)
        mpz_clear(arr[i]);
}
#undef mpz_clears
#define mpz_clears harness_clears

#include "../../a4.c"

static int reaches_rounds(const a4_result_t *R)
{
    if (R->fallback)
        return 0;
    if (R->verdict == A4_PROBABLE)
        return 1;
    return !strncmp(R->why, "ring round", 10) || !strncmp(R->why, "scalar round", 12);
}

static void emit(const mpz_t n, int k, char mode, const a4_result_t *R)
{
    gmp_printf("%Zd %d %c %s %d %ld %d %d %d %lu %u %ld %Zd %Zd %Zd %s\n", n, k, mode, verdict_name(R->verdict),
               R->fallback, R->exponent, R->ring_rounds, R->scalar_rounds, R->chain, R->tfix, R->a, R->c, cap_dm,
               cap_dp, cap_D, R->why[0] ? R->why : "-");
}

static int parse_klist(const char *s, int *ks)
{
    int nk = 0;
    char *dup = strdup(s), *tok = strtok(dup, ",");
    while (tok && nk < 64) {
        ks[nk++] = atoi(tok);
        tok = strtok(NULL, ",");
    }
    free(dup);
    return nk;
}

static void set_mode(char m)
{
    a4_mode = m == 'S' ? 1 : m == 'J' ? 2 : 0;
}

int harness_main(int argc, char **argv)
{
    mpz_inits(cap_dm, cap_dp, cap_D, NULL);
    if (argc < 2) {
        fprintf(stderr, "usage: see the head of plan_harness.c\n");
        exit(2);
    }
    int print_all = 0, first_flag = 0;
    if (!strcmp(argv[1], "scan"))
        first_flag = 6;
    else if (!strcmp(argv[1], "list"))
        first_flag = 4;
    else if (!strcmp(argv[1], "mc"))
        first_flag = 6;
    else {
        fprintf(stderr, "unknown command\n");
        exit(2);
    }
    for (int i = first_flag; i < argc; i++) {
        if (!strcmp(argv[i], "notrial"))
            a4_no_trial = 1;
        else if (!strcmp(argv[i], "nosqft3"))
            a4_no_sqft3 = 1;
        else if (!strncmp(argv[i], "B=", 2))
            a4_bound_override = (uint32_t)strtoul(argv[i] + 2, NULL, 10);
        else if (!strcmp(argv[i], "all"))
            print_all = 1;
        else {
            fprintf(stderr, "unknown flag %s\n", argv[i]);
            exit(2);
        }
    }
    mpz_t n;
    mpz_init(n);
    a4_result_t R;
    if (!strcmp(argv[1], "mc")) {
        /* COUNT decisions on one n with the OS generator: prints accepted count */
        mpz_set_str(n, argv[2], 0);
        int k = atoi(argv[3]);
        set_mode(argv[4][0]);
        unsigned long count = strtoul(argv[5], NULL, 10), acc = 0;
        long e_seen = -1;
        int mixed = 0;
        a4_os_random = 1;
        for (unsigned long i = 0; i < count; i++) {
            a4_decide(n, k, &R);
            if (R.verdict == A4_PROBABLE) {
                acc++;
                if (e_seen >= 0 && e_seen != R.exponent)
                    mixed = 1;
                e_seen = R.exponent;
            }
        }
        gmp_printf("%Zd k=%d mode=%c count=%lu accepted=%lu E=%ld mixedE=%d R=%d r=%d fallback=%d dm=%Zd dp=%Zd D=%Zd\n", n,
                   k, argv[4][0], count, acc, e_seen, mixed, R.ring_rounds, R.scalar_rounds, R.fallback, cap_dm, cap_dp,
                   cap_D);
        exit(0);
    }
    int ks[64], nk;
    const char *modes;
    a4_os_random = 0; /* the plan does not depend on the coins */
    if (!strcmp(argv[1], "scan")) {
        unsigned long lo = strtoul(argv[2], NULL, 10), hi = strtoul(argv[3], NULL, 10);
        nk = parse_klist(argv[4], ks);
        modes = argv[5];
        /* sieve of smallest prime factors below hi */
        unsigned char *comp = calloc(hi + 1, 1);
        for (unsigned long i = 3; i * i <= hi; i += 2)
            if (!comp[i])
                for (unsigned long j = i * i; j <= hi; j += 2 * i)
                    comp[j] = 1;
        if (lo < 3)
            lo = 3;
        if (!(lo & 1))
            lo++;
        for (unsigned long x = lo; x < hi; x += 2) {
            if (!comp[x])
                continue;
            mpz_set_ui(n, x);
            if (mpz_perfect_square_p(n))
                continue;
            for (const char *m = modes; *m; m++) {
                set_mode(*m);
                for (int j = 0; j < nk; j++) {
                    cap_valid = 0;
                    mpz_set_ui(cap_dm, 0);
                    mpz_set_ui(cap_dp, 0);
                    mpz_set_ui(cap_D, 0);
                    a4_decide(n, ks[j], &R);
                    if (print_all || reaches_rounds(&R))
                        emit(n, ks[j], *m, &R);
                }
            }
        }
        free(comp);
    } else {
        nk = parse_klist(argv[2], ks);
        modes = argv[3];
        char *line = NULL;
        size_t cap = 0;
        while (getline(&line, &cap, stdin) > 0) {
            line[strcspn(line, "\r\n")] = 0;
            if (!*line || line[0] == '#')
                continue;
            if (mpz_set_str(n, line, 0) != 0)
                continue;
            for (const char *m = modes; *m; m++) {
                set_mode(*m);
                for (int j = 0; j < nk; j++) {
                    cap_valid = 0;
                    mpz_set_ui(cap_dm, 0);
                    mpz_set_ui(cap_dp, 0);
                    mpz_set_ui(cap_D, 0);
                    a4_decide(n, ks[j], &R);
                    if (print_all || reaches_rounds(&R) || R.fallback)
                        emit(n, ks[j], *m, &R);
                }
            }
        }
        free(line);
    }
    fflush(stdout);
    exit(0);
}
