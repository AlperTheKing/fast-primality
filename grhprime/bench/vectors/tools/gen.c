/*
 * gen.c: certified-prime generator for the test-vector corpus (GMP only).
 *
 * Maurer-style recursive construction with Pocklington certificates.
 *
 * Usage:
 *   gen SEED A MOD R MLO MHI U1 [U2 ...]
 *
 *   SEED     : decimal seed for GMP's Mersenne-twister generator
 *   A        : decimal multiplier
 *   MOD, R   : congruence m = R (mod MOD) on m (MOD = 1 means none)
 *   MLO, MHI : hex bounds for m (inclusive)
 *   U1..Ut   : small decimal multipliers
 *
 * Finds a certified prime Q and an integer c with m = c*Q in [MLO, MHI],
 * m = R (mod MOD), such that every n_i = A*U_i*m + 1 is prime, with
 * Q^2 > max n_i.  For each n_i a witness a_i is found with
 *   a_i^(n_i - 1) = 1 (mod n_i)  and  gcd(a_i^((n_i-1)/Q) - 1, n_i) = 1,
 * which proves n_i prime by Pocklington's theorem (F = Q > sqrt(n_i)).
 * Q is certified recursively the same way (A = 2, one form), down to a
 * prime below 2^32 that is certified by trial division.
 *
 * Output (stdout):
 *   STEP <n hex> <q hex> <a>   one line per level of Q's chain, top first
 *   LEAF <n hex>               the final prime < 2^32
 *   TOP <n_i hex> <a_i>        one line per form, in the order given
 *   STATS tests=<k> seconds=<cpu>
 */
#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

typedef struct { mpz_t n, q; unsigned long a; } step_t;
static step_t chain[64];
static int nchain = 0;
static mpz_t leaf;
static gmp_randstate_t rs;
static unsigned long *sp = NULL; /* sieve primes */
static long nsp = 0;
static long tests = 0;

static void make_sieve_primes(unsigned long B) {
    char *c = calloc(B + 1, 1);
    sp = malloc(sizeof(unsigned long) * (B / 2 + 10));
    for (unsigned long i = 2; i <= B; i++) {
        if (c[i]) continue;
        sp[nsp++] = i;
        for (unsigned long j = i * i; j <= B; j += i) c[j] = 1;
    }
    free(c);
}

static int is_prime_td(unsigned long n) { /* n < 2^32 */
    if (n < 2) return 0;
    for (unsigned long d = 2; d * d <= n; d++) if (n % d == 0) return 0;
    return 1;
}

static unsigned long inv_mod(unsigned long a, unsigned long m) { /* a invertible mod m */
    long t = 0, nt = 1; long r = (long)m, nr = (long)(a % m);
    while (nr) { long q = r / nr, x; x = t - q * nt; t = nt; nt = x; x = r - q * nr; r = nr; nr = x; }
    if (t < 0) t += (long)m;
    return (unsigned long)t;
}

/* Try to certify n with factor Q of n-1.  Returns witness a, or 0 if n is
   shown composite (or no witness below 300 was found). */
static unsigned long pock_witness(const mpz_t n, const mpz_t Q) {
    mpz_t e, b, g, nm1;
    mpz_inits(e, b, g, nm1, NULL);
    mpz_sub_ui(nm1, n, 1);
    mpz_divexact(e, nm1, Q);
    unsigned long res = 0;
    for (unsigned long a = 2; a < 300; a++) {
        mpz_set_ui(b, a);
        mpz_powm(b, b, e, n);
        mpz_sub_ui(g, b, 1);
        mpz_gcd(g, g, n);
        int gok = (mpz_cmp_ui(g, 1) == 0);
        mpz_powm(b, b, Q, n);
        tests++;
        if (mpz_cmp_ui(b, 1) != 0) break; /* Fermat fails: composite */
        if (gok) { res = a; break; }
    }
    mpz_clears(e, b, g, nm1, NULL);
    return res;
}

static void cert_range(mpz_t out, const mpz_t L, const mpz_t H);

/* Core search.  Q is produced here (appended to the chain first). */
static void search_forms(mpz_t *outn, unsigned long *outa, const mpz_t A, const unsigned long *u, int t,
                         unsigned long MOD, unsigned long R, const mpz_t mlo, const mpz_t mhi) {
    mpz_t Q, top, L, H, cmin, cmax, c, tmp, n;
    mpz_inits(Q, top, L, H, cmin, cmax, c, tmp, n, NULL);
    unsigned long umax = 0;
    for (int i = 0; i < t; i++) if (u[i] > umax) umax = u[i];
    mpz_mul_ui(top, A, umax); mpz_mul(top, top, mhi); mpz_add_ui(top, top, 1);
    size_t qb = (mpz_sizeinbase(top, 2) + 1) / 2 + 1; /* Q >= 2^(qb-1), Q^2 >= 2^(2qb-2) > top */
    int myidx = nchain;           /* slot for the level that n's chain starts with Q */
    mpz_set_ui(L, 1); mpz_mul_2exp(L, L, qb - 1);
    mpz_set_ui(H, 1); mpz_mul_2exp(H, H, qb); mpz_sub_ui(H, H, 1);
    (void)myidx;
    cert_range(Q, L, H);
    /* c range */
    mpz_cdiv_q(cmin, mlo, Q);
    mpz_fdiv_q(cmax, mhi, Q);
    if (mpz_cmp(cmin, cmax) > 0) { fprintf(stderr, "empty c range\n"); exit(2); }
    unsigned long step = MOD, c0 = 0;
    if (MOD > 1) {
        unsigned long qm = mpz_fdiv_ui(Q, MOD);
        c0 = (unsigned long)(((unsigned __int128)R * inv_mod(qm, MOD)) % MOD);
    }
    /* sieve bound by size */
    unsigned long B = mpz_sizeinbase(top, 2) * 256;
    if (B > (1UL << 22)) B = 1UL << 22;
    if (B < 4096) B = 4096;
    if (!sp) make_sieve_primes(1UL << 22);
    long np = 0; while (np < nsp && sp[np] <= B) np++;
    unsigned long W = 1UL << 16;
    char *bad = malloc(W);
    unsigned long *K = malloc(sizeof(unsigned long) * t);
    mpz_t *Kz = malloc(sizeof(mpz_t) * t);
    for (int i = 0; i < t; i++) { mpz_init(Kz[i]); mpz_mul_ui(Kz[i], A, u[i]); mpz_mul(Kz[i], Kz[i], Q); }
    for (;;) {
        /* random start c = cmin + rand, adjusted to c = c0 mod step */
        mpz_sub(tmp, cmax, cmin); mpz_add_ui(tmp, tmp, 1);
        mpz_urandomm(c, rs, tmp); mpz_add(c, c, cmin);
        if (step > 1) {
            unsigned long r = mpz_fdiv_ui(c, step);
            mpz_add_ui(c, c, (c0 + step - r) % step);
        }
        /* window length limited by range */
        mpz_sub(tmp, cmax, c);
        if (mpz_sgn(tmp) < 0) continue;
        mpz_fdiv_q_ui(tmp, tmp, step);
        unsigned long w = W;
        if (mpz_cmp_ui(tmp, W - 1) < 0) w = mpz_get_ui(tmp) + 1;
        memset(bad, 0, w);
        for (long k = 0; k < np; k++) {
            unsigned long l = sp[k];
            unsigned long cm = mpz_fdiv_ui(c, l), sm = step % l;
            for (int i = 0; i < t; i++) {
                unsigned long Km = mpz_fdiv_ui(Kz[i], l);
                if (Km == 0) continue; /* n_i = 1 mod l */
                unsigned long v = (unsigned long)((1 + (unsigned __int128)Km * cm) % l); /* n_i(0) mod l */
                unsigned long d = (unsigned long)(((unsigned __int128)Km * sm) % l);
                if (d == 0) { if (v == 0) memset(bad, 1, w); continue; }
                unsigned long j0 = (unsigned long)(((unsigned __int128)(l - v) % l * inv_mod(d, l)) % l);
                for (unsigned long j = j0; j < w; j += l) bad[j] = 1;
            }
        }
        for (unsigned long j = 0; j < w; j++) {
            if (bad[j]) continue;
            mpz_set(tmp, c); mpz_add_ui(tmp, tmp, j * step); /* tmp = c_j */
            int ok = 1;
            for (int i = 0; i < t && ok; i++) {
                mpz_mul(n, Kz[i], tmp); mpz_add_ui(n, n, 1);
                unsigned long a = pock_witness(n, Q);
                if (!a) ok = 0; else { mpz_set(outn[i], n); outa[i] = a; }
            }
            if (ok) {
                for (int i = 0; i < t; i++) mpz_clear(Kz[i]);
                free(Kz); free(K); free(bad);
                mpz_clears(Q, top, L, H, cmin, cmax, c, tmp, n, NULL);
                return;
            }
        }
    }
}

/* Certified prime in [L, H]; appends its chain. */
static void cert_range(mpz_t out, const mpz_t L, const mpz_t H) {
    if (mpz_sizeinbase(H, 2) <= 32) {
        unsigned long lo = mpz_get_ui(L), hi = mpz_get_ui(H);
        for (;;) {
            unsigned long x = lo + gmp_urandomm_ui(rs, hi - lo + 1);
            if (is_prime_td(x)) { mpz_set_ui(out, x); mpz_set_ui(leaf, x); return; }
        }
    }
    mpz_t A, mlo, mhi, n; unsigned long a; unsigned long u1 = 1;
    mpz_inits(A, mlo, mhi, n, NULL);
    mpz_set_ui(A, 2);
    mpz_sub_ui(mlo, L, 1); mpz_cdiv_q_ui(mlo, mlo, 2);
    mpz_sub_ui(mhi, H, 1); mpz_fdiv_q_ui(mhi, mhi, 2);
    int idx = nchain++;          /* reserve slot before recursing (top first) */
    /* the recursion inside search_forms appends deeper levels after idx */
    mpz_t *outn = malloc(sizeof(mpz_t)); mpz_init(outn[0]);
    /* we need Q: capture by reading chain after search: search_forms calls cert_range(Q) */
    int before = nchain;
    search_forms(outn, &a, A, &u1, 1, 1, 0, mlo, mhi);
    mpz_set(out, outn[0]);
    mpz_init_set(chain[idx].n, outn[0]);
    /* Q is the n of the level at index 'before' if a STEP, else the leaf */
    if (before < nchain) mpz_init_set(chain[idx].q, chain[before].n);
    else mpz_init_set(chain[idx].q, leaf);
    chain[idx].a = a;
    mpz_clear(outn[0]); free(outn);
    mpz_clears(A, mlo, mhi, n, NULL);
}

int main(int argc, char **argv) {
    if (argc < 8) { fprintf(stderr, "usage: gen SEED A MOD R MLO MHI U1 [U2 ...]\n"); return 1; }
    clock_t t0 = clock();
    mpz_init(leaf);
    gmp_randinit_mt(rs);
    gmp_randseed_ui(rs, strtoul(argv[1], NULL, 10));
    mpz_t A, mlo, mhi;
    mpz_init_set_str(A, argv[2], 10);
    unsigned long MOD = strtoul(argv[3], NULL, 10), R = strtoul(argv[4], NULL, 10);
    mpz_init_set_str(mlo, argv[5], 16);
    mpz_init_set_str(mhi, argv[6], 16);
    int t = argc - 7;
    unsigned long *u = malloc(sizeof(unsigned long) * t);
    for (int i = 0; i < t; i++) u[i] = strtoul(argv[7 + i], NULL, 10);
    mpz_t *outn = malloc(sizeof(mpz_t) * t);
    unsigned long *outa = malloc(sizeof(unsigned long) * t);
    for (int i = 0; i < t; i++) mpz_init(outn[i]);
    search_forms(outn, outa, A, u, t, MOD, R, mlo, mhi);
    for (int i = 0; i < nchain; i++) gmp_printf("STEP %Zx %Zx %lu\n", chain[i].n, chain[i].q, chain[i].a);
    gmp_printf("LEAF %Zx\n", leaf);
    for (int i = 0; i < t; i++) gmp_printf("TOP %Zx %lu\n", outn[i], outa[i]);
    printf("STATS tests=%ld seconds=%.2f\n", tests, (double)(clock() - t0) / CLOCKS_PER_SEC);
    return 0;
}
