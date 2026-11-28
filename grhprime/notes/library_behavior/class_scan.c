/* class_scan.c -- does the cost of Baillie-PSW depend on the residue class of n?  (Part 2, second experiment)
 *
 * usage: class_scan BITS K REPS OUT_CSV
 *
 * For each of the six cells
 *     cell 0: n = 1 (mod 8), (5/n) = -1      cell 1: n = 1 (mod 8), (5/n) = +1
 *     cell 2: n = 5 (mod 8), (5/n) = -1      cell 3: n = 5 (mod 8), (5/n) = +1
 *     cell 4: n = 3 (mod 4), (5/n) = -1      cell 5: n = 3 (mod 4), (5/n) = +1
 * K fresh probable primes of BITS bits are generated (seeded, same procedure as gen_inputs.c) and for each
 * of them the following routines are run REPS times, interleaved:
 *     U      mpz_powm(r, B, (n-1)/2, n), B wide          (the unit)
 *     powm2  mpz_powm(r, 2, (n-1)/2, n)
 *     gmp24  mpz_probab_prime_p(n, 24)
 *     gmpLuc __gmpz_stronglucas(n, V, Qk)                (internal symbol of libgmp 6.3.0)
 *     flint  fmpz_is_probabprime(n)
 *     flLuc  fmpz_is_probabprime_lucas(n)
 * One CSV line per prime: minimum thread CPU time, minimum cycles and (deterministic) retired instructions of
 * every routine, plus D (Selfridge method A), the 2-adic valuations of n-1 and n+1 and the low 64 bits of n. */
#include <stdio.h>
#include <stdlib.h>
#include <time.h>
#include <unistd.h>
#include <libproc.h>
#include <gmp.h>
#include <flint/flint.h>
#include <flint/fmpz.h>

extern int __gmpz_stronglucas(mpz_srcptr, mpz_ptr, mpz_ptr);

#define SEED_BASE 20261127500000UL
#define SIEVE_LIMIT 65536
static unsigned long chunk[4000];
static int chunk_first[4001];
static unsigned small[7000];
static int nsmall, nchunk;

static void build_sieve(void) {
    static char comp[SIEVE_LIMIT];
    for (unsigned i = 3; i < SIEVE_LIMIT; i += 2) {
        if (comp[i]) continue;
        small[nsmall++] = i;
        for (unsigned long j = (unsigned long)i * i; j < SIEVE_LIMIT; j += 2 * i) comp[j] = 1;
    }
    int k = 0;
    while (k < nsmall) {
        unsigned long p = 1;
        chunk_first[nchunk] = k;
        while (k < nsmall && p <= (~0UL) / small[k]) p *= small[k++];
        chunk[nchunk++] = p;
    }
    chunk_first[nchunk] = nsmall;
}
static int sieve_ok(const mpz_t c) {
    for (int i = 0; i < nchunk; i++) {
        unsigned long r = mpz_fdiv_ui(c, chunk[i]);
        for (int k = chunk_first[i]; k < chunk_first[i + 1]; k++)
            if (r % small[k] == 0) return 0;
    }
    return 1;
}
static void rand_prime(mpz_t c, gmp_randstate_t rs, int bits, int mod8, int fib) {
    for (;;) {
        mpz_urandomb(c, rs, bits);
        mpz_setbit(c, bits - 1);
        if (mod8 == 1 || mod8 == 5) { mpz_clrbit(c, 0); mpz_clrbit(c, 1); mpz_clrbit(c, 2); mpz_add_ui(c, c, mod8); }
        else { mpz_setbit(c, 0); mpz_setbit(c, 1); }
        unsigned long r5 = mpz_fdiv_ui(c, 5);
        int isfib = (r5 == 2 || r5 == 3);
        if (r5 == 0 || isfib != fib) continue;
        if (!sieve_ok(c)) continue;
        if (mpz_probab_prime_p(c, 24) == 0) continue;
        if (mpz_probab_prime_p(c, 50) > 0) return;
    }
}

static double cpu_now(void) { struct timespec ts; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
static void counters(unsigned long long *ins, unsigned long long *cyc) {
    struct rusage_info_v4 ri;
    proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t *)&ri);
    *ins = ri.ri_instructions; *cyc = ri.ri_cycles;
}

enum { X_U, X_POWM2, X_GMP24, X_GMPLUC, X_FLINT, X_FLLUC, NX };
static mpz_t n, B, E, two, r, V, Qk, t;
static fmpz_t nf;
static volatile long sink;   /* every result is used: gmp.h declares mpz_probab_prime_p "pure" */

static int run(int x) {
    switch (x) {
    case X_U:      mpz_powm(r, B, E, n); return 1;
    case X_POWM2:  mpz_powm(r, two, E, n); return 1;
    case X_GMP24:  return mpz_probab_prime_p(n, 24);
    case X_GMPLUC: return __gmpz_stronglucas(n, V, Qk);
    case X_FLINT:  return fmpz_is_probabprime(nf);
    case X_FLLUC:  return fmpz_is_probabprime_lucas(nf);
    }
    return -1;
}

static int selfridge_D(const mpz_t m) {
    for (int a = 5;; a += 2) {
        int D = (a % 4 == 1) ? a : -a;
        if (mpz_si_kronecker(D, m) == -1) return D;
    }
}

int main(int argc, char **argv) {
    if (argc < 5) { fprintf(stderr, "usage: %s BITS K REPS OUT_CSV\n", argv[0]); return 2; }
    int bits = atoi(argv[1]), K = atoi(argv[2]), reps = atoi(argv[3]);
    FILE *out = fopen(argv[4], "w");
    if (!out) { perror("out"); return 1; }
    build_sieve();
    mpz_inits(n, B, E, two, r, V, Qk, t, NULL);
    fmpz_init(nf);
    mpz_set_ui(two, 2);
    fprintf(out, "bits,cell,idx,D,v2m,v2p,low64");
    static const char *nm[NX] = {"U", "powm2", "gmp24", "gmpLuc", "flint", "flLuc"};
    for (int x = 0; x < NX; x++) fprintf(out, ",%s_cpu_ns,%s_cyc,%s_ins", nm[x], nm[x], nm[x]);
    fprintf(out, "\n");
    static const int m8[3] = {1, 5, 3};
    for (int cell = 0; cell < 6; cell++) {
        gmp_randstate_t rs; gmp_randinit_mt(rs);
        gmp_randseed_ui(rs, SEED_BASE + 10UL * (unsigned long)bits + (unsigned long)cell);
        for (int idx = 0; idx < K; idx++) {
            rand_prime(n, rs, bits, m8[cell / 2], (cell % 2) == 0);
            mpz_sub_ui(t, n, 3); mpz_urandomm(B, rs, t); mpz_add_ui(B, B, 2);
            mpz_sub_ui(E, n, 1); mpz_fdiv_q_2exp(E, E, 1);
            mpz_realloc2(V, bits + 128); mpz_realloc2(Qk, 2 * bits + 128);
            fmpz_set_mpz(nf, n);
            double best[NX]; unsigned long long bcyc[NX], bins[NX];
            for (int x = 0; x < NX; x++) { best[x] = 1e30; bcyc[x] = ~0ULL; bins[x] = ~0ULL; if (run(x) <= 0) { fprintf(stderr, "unexpected result\n"); return 1; } }
            for (int rep = 0; rep < reps; rep++)
                for (int j = 0; j < NX; j++) {
                    int x = (j + rep) % NX;
                    unsigned long long i0, c0, i1, c1;
                    counters(&i0, &c0); double t0 = cpu_now();
                    sink += run(x);
                    double t1 = cpu_now(); counters(&i1, &c1);
                    if (t1 - t0 < best[x]) best[x] = t1 - t0;
                    if (c1 - c0 < bcyc[x]) bcyc[x] = c1 - c0;
                    if (i1 - i0 < bins[x]) bins[x] = i1 - i0;
                }
            mpz_sub_ui(t, n, 1); unsigned long v2m = mpz_scan1(t, 0);
            mpz_add_ui(t, n, 1); unsigned long v2p = mpz_scan1(t, 0);
            fprintf(out, "%d,%d,%d,%d,%lu,%lu,%016lx", bits, cell, idx, selfridge_D(n), v2m, v2p, mpz_getlimbn(n, 0));
            for (int x = 0; x < NX; x++) fprintf(out, ",%.0f,%llu,%llu", best[x] * 1e9, bcyc[x], bins[x]);
            fprintf(out, "\n");
            fflush(out);
        }
        gmp_randclear(rs);
    }
    fclose(out);
    return 0;
}
