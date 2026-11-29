/*
 * wb.c -- reviewer's white-box driver.  It includes the unmodified ../../a4.c and calls
 * its static planning functions directly.  A constructor takes over before a4's own main
 * when the environment variable A4_WB is set; commands are read from stdin:
 *
 *   ce bits D R d r        -> certified_exponent
 *   ae bits D R d r        -> approx_exponent (printed with %.17g)
 *   bp bits D d k cost     -> best_plan: cost R r
 *   sq k                   -> sqft3_rounds(k) and the exponent reported by the fallback
 *   sqd n t seed           -> sqft3_os (seeded) and reference decide() with the same seed:
 *                             ok state | verdict reason state rounds
 *   tl q v                 -> tested_level: kap Q
 *   ab bits                -> anchor_bound
 *
 * Build (from speedup/anchor4):
 *   cc -isystem /opt/homebrew/opt/gmp/include -O2 -std=gnu11 review/theorem-planner/wb.c \
 *      -L/opt/homebrew/opt/gmp/lib -lgmp -lm -o review/theorem-planner/wb
 */
#include "../../a4.c"

__attribute__((constructor)) static void wb_hook(void)
{
    if (!getenv("A4_WB"))
        return;
    char cmd[8];
    mpz_t D, d;
    mpz_init(D);
    mpz_init(d);
    while (scanf("%7s", cmd) == 1) {
        if (!strcmp(cmd, "ce") || !strcmp(cmd, "ae")) {
            int bits, R, r;
            if (gmp_scanf("%d %Zd %d %Zd %d", &bits, D, &R, d, &r) != 5)
                break;
            if (cmd[0] == 'c')
                printf("%ld\n", certified_exponent(bits, D, R, d, r));
            else
                printf("%.17g\n", approx_exponent(bits, log2z(D), R, log2z(d), r));
        } else if (!strcmp(cmd, "bp")) {
            int bits, k, R, r;
            double cost;
            if (gmp_scanf("%d %Zd %Zd %d %lf", &bits, D, d, &k, &cost) != 5)
                break;
            double c = best_plan(bits, D, d, k, cost, &R, &r);
            printf("%.17g %d %d\n", c, R, r);
        } else if (!strcmp(cmd, "sq")) {
            int k;
            if (scanf("%d", &k) != 1)
                break;
            int tt = sqft3_rounds(k);
            printf("%d %ld\n", tt, (long)floor(tt * log2(331776.0) - 4.0));
        } else if (!strcmp(cmd, "sqd")) {
            /* differential test of sqft3_os against the reference decide(): with seeded coins
               both draw the same stream, so verdicts and final generator states must agree */
            mpz_t n;
            int t;
            unsigned long long seed;
            mpz_init(n);
            if (gmp_scanf("%Zd %d %llu", n, &t, &seed) != 3)
                break;
            a4_os_random = 0;
            a4_seeded.s = seed;
            unsigned long m1, s1, r1;
            int ok = sqft3_os(n, t, &m1, &s1, &r1);
            uint64_t st1 = a4_seeded.s;
            decision_t Dd = {0};
            rng_t rg = {seed};
            decide(n, t, 3, 0, &rg, &Dd, 0);
            printf("%d %llu %d %d %llu %d\n", ok, (unsigned long long)st1, Dd.verdict_prime, Dd.reason,
                   (unsigned long long)rg.s, Dd.nrounds);
            free(Dd.trace);
            mpz_clear(n);
        } else if (!strcmp(cmd, "tl")) {
            unsigned q;
            int v;
            uint64_t Q;
            if (scanf("%u %d", &q, &v) != 2)
                break;
            int kap = tested_level(q, v, &Q);
            printf("%d %llu\n", kap, (unsigned long long)Q);
        } else if (!strcmp(cmd, "ab")) {
            int bits;
            if (scanf("%d", &bits) != 1)
                break;
            printf("%u\n", anchor_bound(bits));
        } else {
            break;
        }
    }
    mpz_clear(D);
    mpz_clear(d);
    fflush(stdout);
    exit(0);
}
