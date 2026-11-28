/*
 * sim.c -- referee's Monte Carlo simulator of the procedures of SPEC.md 2.2-2.4,
 * written from the wording of the specification (own code, GMP arithmetic).
 *
 * Pre-screens (2.2), in order: even / prime factor <= B (default 997); perfect
 * square; 8N+1 square; N = 1 (mod 8) and 16N+9 square; branch S7 / Phi4 / Phi8.
 * Base law (2.3): three independent uniform words below T = 2^b (default b = 64),
 * m = their minimum, accepted if m is an odd prime (exact test); if the accepted
 * prime divides N: composite.   --bases wide : uniform on [2, N-2] (2.1).
 * Procedures (2.4): S7, Phi4, Phi8 exactly as worded.  --k K --m M runs the
 * general anchored test (z = base^((N-1)/2^K), M retained bases) instead.
 *
 * Deviations that must be switched on explicitly (needed to run on small N):
 *   --trial B     trial-division bound (0 = only the factor 2)
 *   --noscreen    skip the 8N+1 and 16N+9 screens (to measure the excluded families)
 *   --jac0 redraw wide bases only: a base with Jacobi symbol 0 is drawn again
 *                 instead of ending the run with "composite" (the SPEC does not say
 *                 which; default is "composite", as for short bases)
 * The routing "N <= 2^64: exact deterministic test" of 2.1 is not simulated.
 * Randomness: xoshiro256** (short bases) and GMP's Mersenne twister (wide bases),
 * seeded from --seed; the SPEC asks for the OS generator, which is irrelevant for
 * a simulation.
 *
 * Output: one line of key=value pairs.  reach[j]/pass[j] count the trials that
 * started / passed round j (0-based).
 *
 * build: cc -O2 -o sim sim.c $(pkg-config --cflags --libs gmp)
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <gmp.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

static u64 xs[4];
static inline u64 rotl(u64 x, int k) { return (x << k) | (x >> (64 - k)); }
static inline u64 rnd(void) {
    u64 r = rotl(xs[1] * 5, 7) * 9, t = xs[1] << 17;
    xs[2] ^= xs[0]; xs[3] ^= xs[1]; xs[1] ^= xs[2]; xs[0] ^= xs[3]; xs[2] ^= t; xs[3] = rotl(xs[3], 45);
    return r;
}
static u64 splitmix(u64 *x) {
    u64 z = (*x += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL; z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

/* Montgomery arithmetic modulo an odd 64-bit n (R = 2^64) */
static inline u64 mont_mul(u64 a, u64 b, u64 n, u64 nneg) {
    u128 t = (u128)a * b;
    u64 tlo = (u64)t, thi = (u64)(t >> 64);
    u64 m = tlo * nneg;
    u64 mnhi = (u64)(((u128)m * n) >> 64);
    u128 r = (u128)thi + mnhi + (tlo != 0);      /* low words cancel; carry iff tlo != 0 */
    if (r >= n) r -= n;
    return (u64)r;
}
/* exact for every 64-bit n: trial division by the first twelve primes, then the
   strong test to these twelve bases (a proof of primality for n < 3.18e23,
   Sorenson-Webster 2017) */
static int is_prime_u64(u64 n) {
    static const u64 sp[12] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    if (n < 2) return 0;
    for (int i = 0; i < 12; i++) { if (n % sp[i] == 0) return n == sp[i]; }
    u64 inv = n;                                  /* n^-1 mod 2^64 by Newton iteration */
    for (int i = 0; i < 6; i++) inv *= 2 - n * inv;
    u64 nneg = (u64)0 - inv;
    u64 one = ((u64)0 - n) % n;                   /* R mod n */
    u64 r2 = (u64)(((u128)one * one) % n);        /* R^2 mod n */
    u64 mone = n - one;
    u64 d = n - 1; int s = 0;
    while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) {
        u64 b = mont_mul(sp[i], r2, n, nneg), x = one;
        for (u64 e = d; e; e >>= 1) { if (e & 1) x = mont_mul(x, b, n, nneg); b = mont_mul(b, b, n, nneg); }
        if (x == one || x == mone) continue;
        int ok = 0;
        for (int j = 1; j < s; j++) { x = mont_mul(x, x, n, nneg); if (x == mone) { ok = 1; break; } }
        if (!ok) return 0;
    }
    return 1;
}

static int bbits = 64, wide = 0, jac0_redraw = 0;
static gmp_randstate_t gst;
static mpz_t N, Nm1, Nm3, dodd, base, x, z, z1, tmp, ek;
static int s2;
static unsigned long long draws, discarded, factor_exit, reach[64], pass[64];
#define MAXSET 4096
static mpz_t accset[MAXSET];
static int naccset;

/* one base from the law of SPEC 2.3 (or 2.1 for wide).  returns 0 if the run
   must end with "composite" because the accepted prime divides N */
static int draw_base(void) {
    draws++;
    if (wide) {
        mpz_urandomm(base, gst, Nm3);      /* 0 .. N-4 */
        mpz_add_ui(base, base, 2);         /* 2 .. N-2 */
        return 1;
    }
    for (;;) {
        u64 a = rnd(), b = rnd(), c = rnd();
        if (bbits < 64) { a >>= (64 - bbits); b >>= (64 - bbits); c >>= (64 - bbits); }
        u64 m = a < b ? a : b; if (c < m) m = c;
        if ((m & 1) && is_prime_u64(m)) {
            if (mpz_divisible_ui_p(N, m)) return 0;
            mpz_set_ui(base, m);
            return 1;
        }
    }
}

static int trial_S(int rounds) {
    for (int r = 0; r < rounds; r++) {
        reach[r]++;
        if (!draw_base()) { factor_exit++; return 0; }
        mpz_powm(x, base, dodd, N);
        int ok = (mpz_cmp_ui(x, 1) == 0 || mpz_cmp(x, Nm1) == 0);
        for (int j = 1; j < s2 && !ok; j++) {
            mpz_mul(x, x, x); mpz_mod(x, x, N);
            if (mpz_cmp(x, Nm1) == 0) ok = 1;
        }
        if (!ok) return 0;
        pass[r]++;
    }
    return 1;
}

static int trial_Phi(int k, int m) {
    for (int r = 0; r < m; r++) {
        reach[r]++;
        for (;;) {                       /* draw until the Jacobi symbol is -1 */
            if (!draw_base()) { factor_exit++; return 0; }
            int j = mpz_jacobi(base, N);
            if (j == -1) break;
            if (j == 0) {
                if (jac0_redraw) continue;
                factor_exit++; return 0;
            }
            discarded++;
        }
        mpz_powm(z, base, ek, N);        /* z = base^((N-1)/2^k) */
        if (r == 0) {
            mpz_set(tmp, z);
            for (int i = 0; i < k - 1; i++) { mpz_mul(tmp, tmp, tmp); mpz_mod(tmp, tmp, N); }
            if (mpz_cmp(tmp, Nm1) != 0) return 0;          /* z^(2^(k-1)) = -1 required */
            mpz_set(z1, z);
            /* accepted residues of the later rounds: k = 2: z1, -z1; k = 3: z1, -z1, z1^3, -z1^3;
               general k: the odd powers of z1 */
            naccset = 1 << (k - 1);
            mpz_mul(tmp, z1, z1); mpz_mod(tmp, tmp, N);    /* z1^2 */
            mpz_set(accset[0], z1);
            for (int i = 1; i < naccset; i++) { mpz_mul(accset[i], accset[i - 1], tmp); mpz_mod(accset[i], accset[i], N); }
        } else {
            int ok = 0;
            for (int i = 0; i < naccset && !ok; i++) if (mpz_cmp(z, accset[i]) == 0) ok = 1;
            if (!ok) return 0;
        }
        pass[r]++;
    }
    return 1;
}

static int is_sq(mpz_t v) { return mpz_perfect_square_p(v); }

/* --selftest: the exact 64-bit primality test against a sieve (all n < 2^22), against
   GMP on random 64-bit values and on minima of three words, and on known hard cases */
static int selftest(void) {
    unsigned long long bad = 0, np = 0;
    const unsigned LIM = 1u << 22;
    unsigned char *sv = calloc(LIM, 1);
    for (unsigned i = 2; i < LIM; i++) if (!sv[i]) { for (unsigned long long j = (unsigned long long)i * i; j < LIM; j += i) sv[j] = 1; }
    for (unsigned i = 0; i < LIM; i++) { int p = (i >= 2 && !sv[i]); if (p) np++; if (is_prime_u64(i) != p) bad++; }
    printf("selftest: sieve below 2^22: %llu primes, disagreements %llu\n", np, bad);
    mpz_t t; mpz_init(t);
    unsigned long long badr = 0, npr = 0;
    for (int i = 0; i < 2000000; i++) {
        u64 v;
        if (i & 1) { u64 a = rnd(), b = rnd(), c = rnd(); v = a < b ? a : b; if (c < v) v = c; }
        else v = rnd() >> (rnd() % 40);
        v |= 1;
        mpz_set_ui(t, v);
        int g = mpz_probab_prime_p(t, 30) != 0, m = is_prime_u64(v);
        if (m) npr++;
        if (g != m) badr++;
    }
    printf("selftest: 2000000 random odd values up to 64 bits against mpz_probab_prime_p: %llu primes, disagreements %llu\n", npr, badr);
    struct { u64 n; int prime; } known[] = {
        {561, 0}, {1729, 0}, {2047, 0}, {3215031751ULL, 0}, {341550071728321ULL, 0},
        {3825123056546413051ULL, 0}, {18446744073709551557ULL, 1}, {18446744073709551615ULL, 0},
        {18446744073709551533ULL, 1}, {4294967291ULL, 1}, {4294967297ULL, 0}, {1000000007ULL, 1},
        {9223372036854775783ULL, 1}, {7156857700403137441ULL, 0}, {2305843009213693951ULL, 1}};
    unsigned long long badk = 0;
    for (unsigned i = 0; i < sizeof known / sizeof known[0]; i++) {
        mpz_set_ui(t, known[i].n);
        int g = mpz_probab_prime_p(t, 40) != 0;
        if (is_prime_u64(known[i].n) != known[i].prime || g != known[i].prime) badk++;
    }
    printf("selftest: %u known cases (Carmichael numbers, strong pseudoprimes to many bases, large primes): disagreements %llu\n",
           (unsigned)(sizeof known / sizeof known[0]), badk);
    mpz_clear(t); free(sv);
    return (bad || badr || badk) ? 1 : 0;
}


int main(int argc, char **argv) {
    unsigned long long trials = 1000000, seed = 1;
    int B = 997, noscreen = 0, K = 0, Mr = 0, Srounds = 0;
    const char *nstr = 0;
    for (int i = 1; i < argc; i++) {
        if (!strcmp(argv[i], "--bases")) wide = !strcmp(argv[++i], "wide");
        else if (!strcmp(argv[i], "--T")) bbits = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--trials")) trials = strtoull(argv[++i], 0, 10);
        else if (!strcmp(argv[i], "--seed")) seed = strtoull(argv[++i], 0, 10);
        else if (!strcmp(argv[i], "--trial")) B = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--noscreen")) noscreen = 1;
        else if (!strcmp(argv[i], "--jac0")) jac0_redraw = !strcmp(argv[++i], "redraw");
        else if (!strcmp(argv[i], "--k")) K = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--m")) Mr = atoi(argv[++i]);
        else if (!strcmp(argv[i], "--srounds")) Srounds = atoi(argv[++i]);
        else nstr = argv[i];
    }
    if (nstr && !strcmp(nstr, "--selftest")) {
        u64 sm0 = 20261127; for (int i = 0; i < 4; i++) xs[i] = splitmix(&sm0);
        return selftest();
    }
    if (!nstr) { fprintf(stderr, "usage: sim [options] N   |   sim --selftest\n"); return 1; }
    mpz_inits(N, Nm1, Nm3, dodd, base, x, z, z1, tmp, ek, NULL);
    for (int i = 0; i < MAXSET; i++) mpz_init(accset[i]);
    mpz_set_str(N, nstr, 10);
    u64 sm = seed; for (int i = 0; i < 4; i++) xs[i] = splitmix(&sm);
    gmp_randinit_mt(gst); gmp_randseed_ui(gst, seed);
    /* ---- SPEC 2.2 ---- */
    const char *verdict = 0;
    if (mpz_even_p(N)) verdict = "composite:even";
    for (unsigned p = 3; !verdict && p <= (unsigned)B; p += 2) {
        int pr = 1; for (unsigned f = 3; f * f <= p; f += 2) if (p % f == 0) { pr = 0; break; }
        if (pr && mpz_divisible_ui_p(N, p) && mpz_cmp_ui(N, p) != 0) verdict = "composite:trial";
    }
    if (!verdict && is_sq(N)) verdict = "composite:square";
    mpz_mul_ui(tmp, N, 8); mpz_add_ui(tmp, tmp, 1);
    if (!verdict && !noscreen && is_sq(tmp)) verdict = "composite:8N+1";
    mpz_mul_ui(tmp, N, 16); mpz_add_ui(tmp, tmp, 9);
    if (!verdict && !noscreen && mpz_fdiv_ui(N, 8) == 1 && is_sq(tmp)) verdict = "composite:16N+9";
    if (verdict) { printf("N=%s prescreen=%s\n", nstr, verdict); return 0; }
    mpz_sub_ui(Nm1, N, 1); mpz_sub_ui(Nm3, N, 3);
    s2 = (int)mpz_scan1(Nm1, 0);
    mpz_fdiv_q_2exp(dodd, Nm1, s2);
    unsigned r8 = (unsigned)mpz_fdiv_ui(N, 8);
    const char *branch = (r8 == 1) ? "Phi8" : (r8 == 5) ? "Phi4" : "S7";
    int k = 0, m = 0;
    if (K) { k = K; m = Mr ? Mr : 2; branch = "PhiGeneral"; }
    else if (Srounds) { branch = "S"; }
    else if (r8 == 1) { k = 3; m = 3; }
    else if (r8 == 5) { k = 2; m = 4; }
    if (k) {
        if (s2 < k) { fprintf(stderr, "2^k does not divide N-1\n"); return 1; }
        if (k > 13) { fprintf(stderr, "k too large\n"); return 1; }
        mpz_fdiv_q_2exp(ek, Nm1, k);
    }
    int rounds = k ? m : (Srounds ? Srounds : 7);
    unsigned long long acc = 0;
    for (unsigned long long t = 0; t < trials; t++) acc += k ? trial_Phi(k, m) : trial_S(rounds);
    printf("N=%s branch=%s k=%d rounds=%d bases=%s T=2^%d jac0=%s trialdiv=%d noscreen=%d seed=%llu trials=%llu accepted=%llu "
           "factor_exits=%llu draws=%llu discarded=%llu",
           nstr, branch, k, rounds, wide ? "wide" : "short", wide ? 0 : bbits, jac0_redraw ? "redraw" : "composite",
           B, noscreen, seed, trials, acc, factor_exit, draws, discarded);
    for (int r = 0; r < rounds; r++) printf(" reach%d=%llu pass%d=%llu", r, reach[r], r, pass[r]);
    printf("\n");
    return 0;
}
