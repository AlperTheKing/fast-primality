/*
 * harness_hook.c -- the acceptance code of a4v2.c on chosen witnesses, in the state that
 * a4_decide() itself prepared.
 *
 * Includes a4v2_hook_copy.c: the copy of ../../a4v2.c in which, besides the include path
 * and the name of main(), ONE call is redirected: where `a4v2 count` calls a4_count() in
 * place of the random rounds, the copy calls harness_hook() (see make_copies.py and
 * logs/copy_a4v2_hook_copy.c.diff).  So trial division, the fixed chains, the anchors,
 * the plan, setup_joint_root and the learning set-up are those of a4_decide(), for a
 * modulus of any size, and the hook then puts given elements through ring_accept() and
 * scalar_accept() exactly as a4_count() does (first round with learn_now, later round
 * without).
 *
 * stdin:
 *   D <options of a4v2 ...> <n>     run a4_decide(n) in counting mode with these options
 *                                   (-k K, -B b, -S, -J, -P, -a A, -t T, --no-trial,
 *                                   --no-sqft3, --no-lift, --no-dyadic, --no-learn,
 *                                   --no-ladder, --no-fallback, --force-dyadic)
 *   Z z0 z1      ring round for z = z0 + z1 X
 *   B b          scalar round for the base b (with the anchors currently installed)
 *   LR g         install g as the root learnt at q (what a4_decide does after the rings)
 *   LU           remove it again
 *   END          leave the hook; a4_decide finishes
 * stdout:
 *   PLAN ... / SA ... / TA ... / J2 ...   the state (anchors in plain representation)
 *   or NOPLAN verdict=.. why=..           the random rounds were not reached
 *   Z: "jac later first lo root why"      jac = Jacobi symbol of the norm; later/first =
 *        verdicts of ring_accept without / with learn_now (first = -1 without learning);
 *        lo = learned_order after an accepted first round (-9 otherwise), root = the
 *        learnt element; why = a4_why of the later round ("-" if accepted).
 *        jac = 0: the program rejects in sample_negative; ring_accept is not called.
 *   B: 0/1
 */
#ifndef A4_MUTANT_PREINCLUDED /* mutants.py pre-includes a mutated copy instead */
#include "a4v2_hook_copy.c"
#endif

static char *g_line = NULL;
static size_t g_cap = 0;
static int g_hook_called = 0;

static void put_res(ctx_t *C, const limb *x, limb *tmp, mpz_t t)
{
    from_form(C, tmp, x);
    mpz_from_limbs(t, tmp, C->k);
    gmp_printf("%Zd", t);
}

static void put_anchor(a4_t *S, const char *tag, anchor_t *A, int ring, limb *tmp, mpz_t t)
{
    ctx_t *C = &S->C;
    printf("%s q=%u v=%d kap=%d gap=%d Q=%llu projection=%llu T=%u mask=%u h=", tag, A->q, A->v, A->kap, A->gap,
           (unsigned long long)A->Q, (unsigned long long)A->projection, A->T, A->mask);
    put_res(C, A->h, tmp, t);
    if (ring) {
        printf(",");
        put_res(C, A->h + C->k, tmp, t);
    }
    printf("\n");
}

static void harness_hook(a4_t *S, int R, int r, int fewer, unsigned q, size_t *slot_used)
{
    ctx_t *C = &S->C;
    mp_size_t k = C->k;
    g_hook_called = 1;
    limb *tmp = xmalloc(sizeof(limb) * 2 * (size_t)k);
    mpz_t t, z0, z1, Efirst, Elater;
    mpz_inits(t, z0, z1, Efirst, Elater, NULL);
    mpz_set(Efirst, S->E);
    mpz_set(Elater, S->E);
    if (q)
        mpz_mul_ui(Elater, Elater, q);
    gmp_printf("PLAN n=%Zd bits=%d k=%d a=%u c=%ld t=%lu chain=%d ladder=%d sa=%s ta=%s D=%Zd dm=%Zd em=%Zd dp=%Zd ep=%Zd J2=%d "
               "ring=%d scalar=%d q=%u fewer=%d exponent=%ld ns=%d nt=%d E=%Zd\n",
               S->n, S->bits, (int)k, S->a, S->c, (unsigned long)S->tfix, S->chain, S->ladder, S->sa_str[0] ? S->sa_str : "-",
               S->ta_str[0] ? S->ta_str : "-", S->D, S->dm, S->em, S->dp, S->ep, S->joint_two, R, r, q, fewer, S->exponent, S->ns,
               S->nt, S->E);
    for (int i = 0; i < S->ns; i++)
        put_anchor(S, "SA", &S->sa[i], 0, tmp, t);
    for (int i = 0; i < S->nt; i++)
        put_anchor(S, "TA", &S->ta[i], 1, tmp, t);
    if (S->joint_two) {
        printf("J2 inverse=");
        put_res(C, S->joint_inverse, tmp, t);
        printf(" fixed_half=");
        put_res(C, S->fixed_half, tmp, t);
        gmp_printf(" odd=%Zd odd_half=%Zd\n", S->joint_odd, S->joint_odd_half);
    }
    int installed = 0, ns0 = 0;
    size_t pool0 = 0, slot0 = 0;
    while (getline(&g_line, &g_cap, stdin) > 0) {
        if (!strncmp(g_line, "END", 3)) {
            printf("END\n");
            break;
        }
        if (g_line[0] == 'Z') {
            if (gmp_sscanf(g_line + 1, "%Zd %Zd", z0, z1) != 2 || mpz_cmp(z0, S->n) >= 0 || mpz_cmp(z1, S->n) >= 0)
                die("hook: bad Z line");
            limbs_from_mpz(tmp, k, z0);
            to_form(C, S->z.e0, tmp);
            limbs_from_mpz(tmp, k, z1);
            to_form(C, S->z.e1, tmp);
            r_norm(C, S->s3, &S->z);
            from_form(C, S->s4, S->s3);
            mpz_from_limbs(S->t1, S->s4, k);
            int j = mpz_jacobi(S->t1, S->n);
            if (j == 0) {
                printf("0 0 -1 -9 0 ring round: non-unit\n");
                continue;
            }
            S->learn_now = 0;
            mpz_set(S->E, Elater);
            a4_why = "";
            int later = ring_accept(S);
            const char *why = later ? "-" : a4_why;
            int first = -1, lo = -9;
            mpz_set_ui(t, 0);
            if (q) {
                S->learn_now = q;
                mpz_set(S->E, Efirst);
                first = ring_accept(S);
                if (first) {
                    lo = learned_order(S, q);
                    from_form(C, tmp, S->learn_root);
                    mpz_from_limbs(t, tmp, k);
                }
                S->learn_now = 0;
                mpz_set(S->E, Elater);
            }
            gmp_printf("%d %d %d %d %Zd %s\n", j, later, first, lo, t, why);
        } else if (g_line[0] == 'B') {
            if (gmp_sscanf(g_line + 1, "%Zd", z0) != 1 || mpz_sgn(z0) <= 0 || mpz_cmp(z0, S->n) >= 0)
                die("hook: bad B line");
            limbs_from_mpz(S->s6, k, z0);
            to_form(C, S->s5, S->s6);
            mpz_divexact(S->Es, S->nm1, S->em);
            printf("%d\n", scalar_accept(S) ? 1 : 0);
        } else if (!strncmp(g_line, "LR", 2)) {
            if (!q || installed || fewer <= 0 || gmp_sscanf(g_line + 2, "%Zd", z0) != 1)
                die("hook: bad LR line");
            limbs_from_mpz(tmp, k, z0);
            to_form(C, S->learn_root, tmp);
            ns0 = S->ns;
            pool0 = S->pool_used;
            slot0 = *slot_used;
            mpz_mul_ui(S->em, S->em, q);
            anchor_t *axis = &S->sa[S->ns++];
            memset(axis, 0, sizeof(*axis));
            axis->q = q;
            axis->v = axis->kap = 1;
            axis->Q = axis->projection = q;
            anchor_build(S, axis, S->learn_root, 0, fewer, slot_used);
            installed = 1;
            printf("LR ok\n");
        } else if (!strncmp(g_line, "LU", 2)) {
            if (!installed)
                die("hook: LU without LR");
            mpz_divexact_ui(S->em, S->em, q);
            S->ns = ns0;
            S->pool_used = pool0;
            *slot_used = slot0;
            installed = 0;
            printf("LU ok\n");
        } else {
            die("hook: unknown command");
        }
    }
    if (installed) {
        mpz_divexact_ui(S->em, S->em, q);
        S->ns = ns0;
        S->pool_used = pool0;
        *slot_used = slot0;
    }
    S->learn_now = 0;
    mpz_set(S->E, Elater);
    mpz_clears(t, z0, z1, Efirst, Elater, NULL);
    free(tmp);
}

int main(void)
{
    mpz_t n;
    mpz_init(n);
    static char obuf[1 << 16];
    setvbuf(stdout, obuf, _IOFBF, sizeof(obuf));
    while (getline(&g_line, &g_cap, stdin) > 0) {
        if (g_line[0] != 'D' || g_line[1] != ' ')
            die("harness: D line expected");
        int k_target = 128;
        a4_bound_override = 0;
        a4_mode = 0;
        a4_no_sqft3 = a4_no_trial = a4_prime_first = 0;
        a4_no_lift = a4_no_dyadic = a4_no_learn = a4_no_ladder = 0;
        a4_force_a = a4_force_t = 0;
        a4_no_fallback = a4_force_dyadic = 0;
        a4_counting = 1;
        a4_os_random = 0;
        char *save = NULL, *last = NULL;
        for (char *tok = strtok_r(g_line + 2, " \t\r\n", &save); tok; tok = strtok_r(NULL, " \t\r\n", &save)) {
            last = tok;
            if (!strcmp(tok, "-k"))
                k_target = atoi(strtok_r(NULL, " \t\r\n", &save));
            else if (!strcmp(tok, "-B"))
                a4_bound_override = (uint32_t)strtoul(strtok_r(NULL, " \t\r\n", &save), NULL, 10);
            else if (!strcmp(tok, "-a"))
                a4_force_a = (uint32_t)strtoul(strtok_r(NULL, " \t\r\n", &save), NULL, 10);
            else if (!strcmp(tok, "-t"))
                a4_force_t = (uint32_t)strtoul(strtok_r(NULL, " \t\r\n", &save), NULL, 10);
            else if (!strcmp(tok, "-S"))
                a4_mode = 1;
            else if (!strcmp(tok, "-J"))
                a4_mode = 2;
            else if (!strcmp(tok, "-P"))
                a4_prime_first = 1;
            else if (!strcmp(tok, "--no-sqft3"))
                a4_no_sqft3 = 1;
            else if (!strcmp(tok, "--no-trial"))
                a4_no_trial = 1;
            else if (!strcmp(tok, "--no-lift"))
                a4_no_lift = 1;
            else if (!strcmp(tok, "--no-dyadic"))
                a4_no_dyadic = 1;
            else if (!strcmp(tok, "--no-learn"))
                a4_no_learn = 1;
            else if (!strcmp(tok, "--no-ladder"))
                a4_no_ladder = 1;
            else if (!strcmp(tok, "--no-fallback"))
                a4_no_fallback = 1;
            else if (!strcmp(tok, "--force-dyadic"))
                a4_force_dyadic = 1;
            else if (tok[0] == '-')
                die("harness: unknown option");
        }
        if (!last || mpz_set_str(n, last, 10) != 0 || mpz_sgn(n) <= 0)
            die("harness: modulus expected at the end of the D line");
        g_hook_called = 0;
        a4_result_t Rr;
        int v = a4_decide(n, k_target, &Rr);
        if (!g_hook_called) {
            printf("NOPLAN verdict=%d why=%s\n", v, Rr.why && Rr.why[0] ? Rr.why : "-");
            while (getline(&g_line, &g_cap, stdin) > 0) {
                if (!strncmp(g_line, "END", 3)) {
                    printf("END\n");
                    break;
                }
                printf("SKIP\n");
            }
        }
        fflush(stdout);
    }
    mpz_clear(n);
    free(g_line);
    return 0;
}
