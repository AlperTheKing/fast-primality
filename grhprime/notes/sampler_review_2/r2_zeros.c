/*
 * Referee 2, program 3: zeros and special values of one Dirichlet L-function with FLINT/Arb
 * (independent of mpmath, which both derivations used).
 *
 *   r2_zeros q m H step
 *
 * q: modulus, m: Conrey number of a PRIMITIVE character mod q, zeros gamma with |gamma| <= H are
 * located by sign changes of the Hardy Z-function on a grid of the given step and refined by
 * bisection.  Output (text, stdout):
 *   header, table of chi(n) as exponents, the zeros, L'/L at sigma = 5/4, (1+sqrt3)/2, 3/2, 2,
 *   and the Taylor jets (3 coefficients) of L at s = 0 and s = -1.
 *
 * build: cc -O2 r2_zeros.c -o r2_zeros $(pkg-config --cflags --libs flint)
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <flint/flint.h>
#include <flint/arb.h>
#include <flint/acb.h>
#include <flint/dirichlet.h>
#include <flint/acb_dirichlet.h>

static dirichlet_group_t G;
static dirichlet_char_t chi;

static double hardyz(double t, slong prec)
{
    acb_t s, z;
    double r;
    acb_init(s); acb_init(z);
    acb_set_d(s, t);
    acb_dirichlet_hardy_z(z, s, G, chi, 1, prec);
    r = arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR);
    acb_clear(s); acb_clear(z);
    return r;
}

static void print_acb(const char *name, const acb_t z)
{
    printf("%s %.17g %.17g\n", name,
           arf_get_d(arb_midref(acb_realref(z)), ARF_RND_NEAR),
           arf_get_d(arb_midref(acb_imagref(z)), ARF_RND_NEAR));
}

int main(int argc, char **argv)
{
    if (argc < 5) { fprintf(stderr, "usage: r2_zeros q m H step\n"); return 1; }
    ulong q = strtoul(argv[1], NULL, 10);
    ulong m = strtoul(argv[2], NULL, 10);
    double H = atof(argv[3]);
    double step = atof(argv[4]);
    slong prec = 96;

    dirichlet_group_init(G, q);
    dirichlet_char_init(chi, G);
    dirichlet_char_log(chi, G, m);
    ulong cond = dirichlet_conductor_char(G, chi);
    int par = dirichlet_parity_char(G, chi);
    ulong ord = dirichlet_order_char(G, chi);
    if (cond != q) { fprintf(stderr, "character is not primitive (conductor %lu)\n", cond); return 2; }
    printf("q %lu\nm %lu\nparity %d\norder %lu\nexpo %lu\nH %.6f\nstep %.6f\n", q, m, par, ord, G->expo, H, step);
    printf("chi");
    for (ulong n = 0; n < q; n++)
    {
        ulong e = dirichlet_chi(G, chi, n);
        if (e == DIRICHLET_CHI_NULL) printf(" -1"); else printf(" %lu", e);
    }
    printf("\n");

    /* special values */
    {
        acb_t s; acb_ptr jet = _acb_vec_init(3); acb_t r;
        acb_init(s); acb_init(r);
        double sig[4] = {1.25, 0.0, 1.5, 2.0};
        sig[1] = (1.0 + sqrt(3.0)) / 2.0;
        for (int i = 0; i < 4; i++)
        {
            if (i == 1)
            {   /* sigma_0 = (1+sqrt 3)/2 to full precision */
                arb_t x; arb_init(x);
                arb_sqrt_ui(x, 3, 128); arb_add_ui(x, x, 1, 128); arb_mul_2exp_si(x, x, -1);
                acb_set_arb(s, x); arb_clear(x);
            }
            else acb_set_d(s, sig[i]);
            acb_dirichlet_l_jet(jet, s, G, chi, 0, 2, 128);
            acb_div(r, jet + 1, jet, 128);
            char nm[64]; snprintf(nm, sizeof nm, "logder %.15f", sig[i]);
            print_acb(nm, r);
        }
        for (int i = 0; i >= -1; i--)
        {
            acb_set_si(s, i);
            acb_dirichlet_l_jet(jet, s, G, chi, 0, 3, 128);
            char nm[64];
            for (int k = 0; k < 3; k++) { snprintf(nm, sizeof nm, "jet %d %d", i, k); print_acb(nm, jet + k); }
        }
        acb_clear(s); acb_clear(r); _acb_vec_clear(jet, 3);
    }

    /* zeros */
    slong n = (slong) floor(2 * H / step + 0.5);
    double tprev = -H, zprev = hardyz(tprev, prec);
    slong count = 0;
    for (slong i = 1; i <= n; i++)
    {
        double t = -H + i * step;
        double z = hardyz(t, prec);
        if ((zprev < 0 && z > 0) || (zprev > 0 && z < 0))
        {
            double a = tprev, b = t, fa = zprev;
            for (int it = 0; it < 60 && b - a > 1e-13; it++)
            {
                double c = 0.5 * (a + b), fc = hardyz(c, prec);
                if ((fa < 0 && fc < 0) || (fa > 0 && fc > 0)) { a = c; fa = fc; } else b = c;
            }
            printf("zero %.15f\n", 0.5 * (a + b));
            count++;
        }
        else if (z == 0.0) { printf("zero %.15f\n", t); count++; z = 1e-300; }
        tprev = t; zprev = z;
    }
    printf("count %ld\n", (long) count);
    return 0;
}
