/* bench.c -- measurement program for notes/library_behavior.md (Part 2).
 *
 * usage: bench INPUTS OUT_CSV BITS REPS INNER [ID ...]
 *   INPUTS : file with lines "BITS ID KIND HEX" (see gen_inputs.c); KIND is P (probable prime) or S (semiprime)
 *   BITS   : only inputs of this size are measured;  ID ... : restrict to these ids (default: all)
 *   REPS   : interleaved repetitions per input;  INNER : calls per timed sample (use > 1 for small sizes)
 *
 * One process, one thread.  For every input, every repetition runs all routines once, in an order that is
 * rotated from repetition to repetition; the unit (mpz_powm, wide base) is run before every fourth
 * routine, so that there are four unit samples per repetition, spread over the repetition.
 *
 * Per sample the program records
 *   cpu  : thread CPU time, clock_gettime(CLOCK_THREAD_CPUTIME_ID)          (the prescribed measure)
 *   wall : CLOCK_MONOTONIC                                                  (only to see preemption)
 *   ins, cyc : retired instructions and cycles of the process, proc_pid_rusage(RUSAGE_INFO_V4)
 *              (the process is single-threaded; instructions do not depend on load, on core type or on
 *               frequency scaling and serve as a cross-check of the time ratios)
 *   res  : value returned by the routine.
 *
 * Internal symbols of libgmp 6.3.0 that are used (exported by the shared library, not part of its API):
 *   __gmpz_millerrabin(n, reps)   = everything mpz_probab_prime_p does after its trial division
 *   __gmpz_stronglucas(n, V, Qk)  = the strong Lucas step of GMP's Baillie-PSW test
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <unistd.h>
#include <libproc.h>
#include <gmp.h>
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/mpn_extras.h>

extern int __gmpz_millerrabin(mpz_srcptr, int);
extern int __gmpz_stronglucas(mpz_srcptr, mpz_ptr, mpz_ptr);

enum { R_UNIT, R_GMP24, R_GMP31, R_FLINT, R_FPOWM, R_POWM2, R_POWM1L, R_GMPMR24, R_GMPSLUCAS,
       R_FLSPRP2, R_FLLUCAS, R_FLBPSW, R_MR1WIDE, R_FLTRIAL, NR };
static const char *rname[NR] = { "unit_mpz_powm_wide", "mpz_probab_prime_p_24", "mpz_probab_prime_p_31",
    "fmpz_is_probabprime", "fmpz_powm_wide", "mpz_powm_base2", "mpz_powm_base_1limb", "gmpz_millerrabin_24",
    "gmpz_stronglucas", "fmpz_is_strong_probabprime_2", "fmpz_is_probabprime_lucas",
    "fmpz_is_probabprime_BPSW", "strong_test_wide_base", "flint_mpn_factor_trial" };

static mpz_t n, B, E, q, nm1, two, b64, r, y, V, Qk, tmp;
static fmpz_t nf, Bf, Ef, rf, twof;
static unsigned long k2;       /* 2-adic valuation of n-1 */
static slong ftrial_stop;      /* the "stop" argument FLINT 3.5.0 passes to flint_mpn_factor_trial */

static double cpu_now(void) { struct timespec ts; clock_gettime(CLOCK_THREAD_CPUTIME_ID, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
static double wall_now(void) { struct timespec ts; clock_gettime(CLOCK_MONOTONIC, &ts); return ts.tv_sec + 1e-9 * ts.tv_nsec; }
static void counters(unsigned long long *ins, unsigned long long *cyc) {
    struct rusage_info_v4 ri;
    proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t *)&ri);
    *ins = ri.ri_instructions; *cyc = ri.ri_cycles;
}

/* one strong probable prime test to the wide base B, written as in GMP's static millerrabin() */
static int strong_wide(void) {
    mpz_powm(y, B, q, n);
    if (mpz_cmp_ui(y, 1) == 0 || mpz_cmp(y, nm1) == 0) return 1;
    for (unsigned long i = 1; i < k2; i++) {
        mpz_powm_ui(y, y, 2, n);
        if (mpz_cmp(y, nm1) == 0) return 1;
        if (mpz_cmp_ui(y, 1) == 0) return 0;
    }
    return 0;
}

static int run(int id) {
    switch (id) {
    case R_UNIT:      mpz_powm(r, B, E, n); return 1;
    case R_GMP24:     return mpz_probab_prime_p(n, 24);
    case R_GMP31:     return mpz_probab_prime_p(n, 31);
    case R_FLINT:     return fmpz_is_probabprime(nf);
    case R_FPOWM:     fmpz_powm(rf, Bf, Ef, nf); return 1;
    case R_POWM2:     mpz_powm(r, two, E, n); return 1;
    case R_POWM1L:    mpz_powm(r, b64, E, n); return 1;
    case R_GMPMR24:   return __gmpz_millerrabin(n, 24);
    case R_GMPSLUCAS: return __gmpz_stronglucas(n, V, Qk);
    case R_FLSPRP2:   return fmpz_is_strong_probabprime(nf, twof);
    case R_FLLUCAS:   return fmpz_is_probabprime_lucas(nf);
    case R_FLBPSW:    return fmpz_is_probabprime_BPSW(nf);
    case R_MR1WIDE:   return strong_wide();
    case R_FLTRIAL:   return flint_mpn_factor_trial(mpz_limbs_read(n), mpz_size(n), 1, ftrial_stop) != 0;
    }
    return -1;
}

static FILE *out;
static volatile long sink;   /* every result is used: gmp.h declares mpz_probab_prime_p "pure" */
static void sample(int bits, int id, char kind, int rep, int pos, int rt, int inner) {
    unsigned long long i0, c0, i1, c1;
    int res = 0;
    counters(&i0, &c0);
    double w0 = wall_now(), t0 = cpu_now();
    for (int j = 0; j < inner; j++) { res = run(rt); sink += res; }
    double t1 = cpu_now(), w1 = wall_now();
    counters(&i1, &c1);
    fprintf(out, "%d,%d,%c,%d,%d,%s,%d,%.0f,%.0f,%llu,%llu,%d\n", bits, id, kind, rep, pos, rname[rt], inner,
            (t1 - t0) * 1e9, (w1 - w0) * 1e9, i1 - i0, c1 - c0, res);
}

int main(int argc, char **argv) {
    if (argc < 6) { fprintf(stderr, "usage: %s INPUTS OUT_CSV BITS REPS INNER [ID ...]\n", argv[0]); return 2; }
    FILE *in = fopen(argv[1], "r");
    out = fopen(argv[2], "w");
    int want_bits = atoi(argv[3]), reps = atoi(argv[4]), inner = atoi(argv[5]);
    if (!in || !out) { perror("open"); return 1; }
    fprintf(out, "bits,id,kind,rep,pos,routine,inner,cpu_ns,wall_ns,instructions,cycles,result\n");
    mpz_inits(n, B, E, q, nm1, two, b64, r, y, V, Qk, tmp, NULL);
    fmpz_init(nf); fmpz_init(Bf); fmpz_init(Ef); fmpz_init(rf); fmpz_init(twof);
    static char line[1 << 16];
    int bits, id; char kind; static char hex[1 << 16];
    while (fgets(line, sizeof line, in)) {
        if (line[0] == '#' || sscanf(line, "%d %d %c %s", &bits, &id, &kind, hex) != 4) continue;
        if (bits != want_bits) continue;
        if (argc > 6) { int ok = 0; for (int a = 6; a < argc; a++) ok |= (atoi(argv[a]) == id); if (!ok) continue; }
        mpz_set_str(n, hex, 16);
        if ((int)mpz_sizeinbase(n, 2) != bits) { fprintf(stderr, "size mismatch\n"); return 1; }

        /* per-input data; the wide base and the one-limb base come from a fixed seed */
        gmp_randstate_t rs; gmp_randinit_mt(rs);
        gmp_randseed_ui(rs, 777000000UL + 10UL * (unsigned long)bits + (unsigned long)id);
        mpz_sub_ui(nm1, n, 1);
        mpz_fdiv_q_2exp(E, nm1, 1);                    /* E = (n-1)/2 : bits-1 bits */
        k2 = mpz_scan1(nm1, 0);
        mpz_fdiv_q_2exp(q, nm1, k2);                   /* n-1 = 2^k2 * q */
        mpz_sub_ui(tmp, n, 3); mpz_urandomm(B, rs, tmp); mpz_add_ui(B, B, 2);   /* uniform in [2, n-2] */
        mpz_urandomb(b64, rs, 64); mpz_setbit(b64, 63); mpz_setbit(b64, 0);     /* odd 64-bit base */
        mpz_set_ui(two, 2);
        mpz_realloc2(V, bits + 128); mpz_realloc2(Qk, 2 * bits + 128);          /* as in mpz_millerrabin */
        fmpz_set_mpz(nf, n); fmpz_set_mpz(Bf, B); fmpz_set_mpz(Ef, E); fmpz_set_ui(twof, 2);
        ftrial_stop = (slong)mpz_size(n) * 64 + (slong)(64 - __builtin_clzl(mpz_getlimbn(n, mpz_size(n) - 1)));
        gmp_randclear(rs);

        /* sanity checks, untimed */
        mpz_powm(r, B, E, n); fmpz_powm(rf, Bf, Ef, nf); fmpz_get_mpz(tmp, rf);
        if (mpz_cmp(tmp, r) != 0) { fprintf(stderr, "fmpz_powm != mpz_powm\n"); return 1; }
        mpz_add(tmp, n, two); mpz_powm(y, tmp, E, n); mpz_powm(r, two, E, n);   /* base 2+n takes the generic path */
        if (mpz_cmp(y, r) != 0) { fprintf(stderr, "base-2 path disagrees with generic path\n"); return 1; }
        for (int rt = 0; rt < NR; rt++) (void)run(rt);                          /* warm-up */

        for (int rep = 0; rep < reps; rep++) {
            int shift = (rep * 5) % (NR - 1), pos = 0;
            for (int j = 0; j < NR - 1; j++) {
                if (j % 4 == 0) sample(bits, id, kind, rep, pos++, R_UNIT, inner);
                sample(bits, id, kind, rep, pos++, 1 + (j + shift) % (NR - 1), inner);
            }
            fflush(out);
        }
        fprintf(stderr, "done bits=%d id=%d kind=%c\n", bits, id, kind);
    }
    fclose(out);
    return 0;
}
