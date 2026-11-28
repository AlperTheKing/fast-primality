/* facts.c -- behavioural checks that back the source reading in notes/library_behavior.md (Part 1).
 *
 * usage: facts INPUTS
 *
 * Section A: which primes GMP 6.3.0's mpz_probab_prime_p really divides by.
 *            (1) simulation of the loop in mpz/pprime_p.c for several bit sizes;
 *            (2) measurement at 1024 bits: for every odd prime q < 1100 a composite n_q = q*P of exactly
 *                1024 bits is built (P has no prime factor below 2^16) and the retired instructions of
 *                mpz_probab_prime_p(n_q, 24) are counted.  A cheap call means "found by trial division".
 * Section B: the same measurement for FLINT 3.5.0's fmpz_is_probabprime around the predicted cut-off
 *            index of its prime table (size*64 + bit length of the top limb).
 * Section C: per benchmark input: residues, the Lucas parameters D and Q chosen by Selfridge's method A
 *            (first D in 5, -7, 9, -11, ... with Jacobi symbol (D/n) = -1; P = 1, Q = (1-D)/4), the code path
 *            GMP takes, and the 2-adic valuations of n-1 and n+1.
 * Section D: the "random" Miller-Rabin bases of mpz_probab_prime_p(n, reps > 24), reproduced with the
 *            public API exactly as mpz/millerrabin.c draws them (gmp_randinit_default without seeding).
 * Section E: instruction counts of mpz_powm for base 2, base 3, a 64-bit base, and a full-width base.
 * Section F: the meaning of reps: return values on both sides of 35*2^46, and the instruction count of
 *            mpz_probab_prime_p(n, reps) for several reps on one 1024-bit prime.
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include <libproc.h>
#include <gmp.h>
#include <flint/flint.h>
#include <flint/fmpz.h>
#include <flint/ulong_extras.h>

static unsigned long long instr(void) {
    struct rusage_info_v4 ri;
    proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t *)&ri);
    return ri.ri_instructions;
}

static int isprime_ul(unsigned long t) {
    if (t < 2) return 0;
    if (t % 2 == 0) return t == 2;
    for (unsigned long d = 3; d * d <= t; d += 2) if (t % d == 0) return 0;
    return 1;
}

/* Simulation of the second trial-division loop of mpz_probab_prime_p (GMP 6.3.0, 64-bit limbs:
 * PP = 3*5*...*53, PP_FIRST_OMITTED = 59).  tested[q] = 1 if q is really divided into n. */
static void gmp_trial_sim(unsigned long ln2, char *tested, unsigned long tsize) {
    static const unsigned pp[] = {3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53};
    memset(tested, 0, tsize);
    for (unsigned i = 0; i < sizeof pp / sizeof pp[0]; i++) tested[pp[i]] = 1;
    unsigned primes[15]; int nprimes = 0;
    unsigned long p = 1;
    for (unsigned long q = 59; q < ln2; q += 2) {
        if (!isprime_ul(q)) continue;
        unsigned __int128 w = (unsigned __int128)p * q;
        if ((unsigned long)(w >> 64) != 0) {
            while (--nprimes >= 0) tested[primes[nprimes]] = 1;
            p = q; nprimes = 0;
        } else p = (unsigned long)w;
        primes[nprimes++] = (unsigned)q;
    }
    /* the batch still held in primes[] when the loop ends is never divided into n */
}

/* smallest odd P >= start with no prime factor below 2^16 */
static void rough_at_least(mpz_t P, const mpz_t start) {
    mpz_set(P, start);
    if (mpz_even_p(P)) mpz_add_ui(P, P, 1);
    for (;;) {
        int ok = 1;
        for (unsigned long d = 3; d < 65536 && ok; d += 2)
            if (isprime_ul(d) && mpz_fdiv_ui(P, d) == 0) ok = 0;
        if (ok) return;
        mpz_add_ui(P, P, 2);
    }
}

/* n = q*P with exactly `bits` bits, P rough */
static void make_nq(mpz_t nq, unsigned long q, int bits) {
    mpz_t s, P; mpz_inits(s, P, NULL);
    mpz_set_ui(s, 3); mpz_mul_2exp(s, s, bits - 2); mpz_fdiv_q_ui(s, s, q);   /* 1.5 * 2^(bits-1) / q */
    rough_at_least(P, s);
    mpz_mul_ui(nq, P, q);
    if ((int)mpz_sizeinbase(nq, 2) != bits) { fprintf(stderr, "make_nq size\n"); exit(1); }
    mpz_clears(s, P, NULL);
}

static int selfridge_D(const mpz_t n) {
    for (int a = 5;; a += 2) {
        int D = (a % 4 == 1) ? a : -a;
        if (mpz_si_kronecker(D, n) == -1) return D;
    }
}

int main(int argc, char **argv) {
    if (argc < 2) { fprintf(stderr, "usage: %s INPUTS\n", argv[0]); return 2; }
    static char tested[70000];
    mpz_t n, nq, t, x, nm, E, r, b;
    mpz_inits(n, nq, t, x, nm, E, r, b, NULL);
    fmpz_t f; fmpz_init(f);

    printf("== A1. GMP 6.3.0 mpz_probab_prime_p: primes really used for trial division (simulation of mpz/pprime_p.c)\n");
    printf("%7s %8s %14s %10s   %s\n", "bits", "#tested", "largest tested", "#skipped", "primes below the bit length that are NOT tested (final batch)");
    int sizes[] = {1024, 2048, 4096, 8192, 16384};
    for (int si = 0; si < 5; si++) {
        unsigned long ln2 = sizes[si];
        gmp_trial_sim(ln2, tested, sizeof tested);
        unsigned long cnt = 0, largest = 0, skipped = 0;
        for (unsigned long q = 3; q < ln2; q += 2) if (isprime_ul(q)) { if (tested[q]) { cnt++; largest = q; } else skipped++; }
        printf("%7lu %8lu %14lu %10lu  ", ln2, cnt, largest, skipped);
        for (unsigned long q = 3; q < ln2; q += 2) if (isprime_ul(q) && !tested[q]) printf(" %lu", q);
        printf("\n");
    }

    printf("\n== A2. GMP measurement at 1024 bits: instructions of mpz_probab_prime_p(q*P, 24), q odd prime < 1100\n");
    {
        gmp_trial_sim(1024, tested, sizeof tested);
        int mism = 0, nq_cnt = 0; unsigned long long cheap_max = 0, dear_min = ~0ULL;
        printf("primes q whose multiple was NOT found by trial division (cost of a full base-2 test):");
        for (unsigned long q = 3; q < 1100; q += 2) {
            if (!isprime_ul(q)) continue;
            make_nq(nq, q, 1024);
            (void)mpz_probab_prime_p(nq, 24);
            unsigned long long i0 = instr(); int res = mpz_probab_prime_p(nq, 24); unsigned long long d = instr() - i0;
            if (res != 0) { printf("\nUNEXPECTED: composite accepted, q=%lu\n", q); return 1; }
            int cheap = d < 1000000ULL;
            if (cheap) { if (d > cheap_max) cheap_max = d; } else { if (d < dear_min) dear_min = d; printf(" %lu", q); }
            int predicted = (q < 1024) && tested[q];
            if (cheap != predicted) { mism++; printf("[MISMATCH]"); }
            nq_cnt++;
        }
        printf("\n%d primes checked; instructions: at most %llu when found by trial division, at least %llu otherwise; "
               "disagreements with the simulation: %d\n", nq_cnt, cheap_max, dear_min, mism);
    }

    printf("\n== B. FLINT 3.5.0 fmpz_is_probabprime: cut-off of trial division (instructions of fmpz_is_probabprime(q*P))\n");
    {
        int cases[][2] = {{1024, 1088}, {1000, 1064}, {2048, 2112}};   /* bits of n, predicted stop = size*64 + bits of top limb */
        for (int c = 0; c < 3; c++) {
            int bits = cases[c][0], stop = cases[c][1];
            printf("n of %d bits (%d limbs): predicted: prime number j (p_1 = 2) is tried iff 2 <= j <= %d\n", bits, (bits + 63) / 64, stop);
            for (int j = stop - 2; j <= stop + 2; j++) {
                unsigned long q = n_nth_prime(j);
                make_nq(nq, q, bits);
                fmpz_set_mpz(f, nq);
                (void)fmpz_is_probabprime(f);
                unsigned long long i0 = instr(); int res = fmpz_is_probabprime(f); unsigned long long d = instr() - i0;
                printf("   j=%d q=%lu result=%d instructions=%llu\n", j, q, res, d);
            }
        }
        printf("   reference: p_%d=%lu p_%d=%lu p_%d=%lu p_%d=%lu p_%d=%lu\n", 1088, n_nth_prime(1088), 2112, n_nth_prime(2112),
               4160, n_nth_prime(4160), 8256, n_nth_prime(8256), 16448, n_nth_prime(16448));
        printf("   OpenSSL table: primes[127]=p_128=%lu primes[383]=p_384=%lu primes[1023]=p_1024=%lu primes[2047]=p_2048=%lu\n",
               n_nth_prime(128), n_nth_prime(384), n_nth_prime(1024), n_nth_prime(2048));
    }

    printf("\n== C. benchmark inputs\n");
    printf("%5s %2s %4s %5s %5s %5s %5s %6s %6s %-22s %8s %8s\n", "bits", "id", "kind", "mod8", "mod5", "(5/n)", "D", "Q", "mod3", "GMP Lucas path", "v2(n-1)", "v2(n+1)");
    FILE *in = fopen(argv[1], "r");
    if (!in) { perror("inputs"); return 1; }
    static char line[1 << 16], hex[1 << 16]; int bits, id; char kind;
    while (fgets(line, sizeof line, in)) {
        if (line[0] == '#' || sscanf(line, "%d %d %c %s", &bits, &id, &kind, hex) != 4) continue;
        mpz_set_str(n, hex, 16);
        int D = selfridge_D(n);
        mpz_sub_ui(t, n, 1); unsigned long v1 = mpz_scan1(t, 0);
        mpz_add_ui(t, n, 1); unsigned long v2 = mpz_scan1(t, 0);
        printf("%5d %2d %4c %5lu %5lu %5d %5d %6d %6lu %-22s %8lu %8lu\n", bits, id, kind, mpz_fdiv_ui(n, 8), mpz_fdiv_ui(n, 5),
               mpz_si_kronecker(5, n), D, (1 - D) / 4, mpz_fdiv_ui(n, 3), D == 5 ? "mpn_strongfibo" : "mpz_lucas_mod", v1, v2);
    }

    printf("\n== D. bases of the extra Miller-Rabin rounds of mpz_probab_prime_p (reproduction with the public API)\n");
    rewind(in);
    while (fgets(line, sizeof line, in)) {
        if (line[0] == '#' || sscanf(line, "%d %d %c %s", &bits, &id, &kind, hex) != 4) continue;
        if (bits != 1024 || kind != 'P') continue;
        mpz_set_str(n, hex, 16);
        mpz_tdiv_q_2exp(nm, n, 1); mpz_sub_ui(nm, nm, 2);          /* (n-5)/2, as in mpz_millerrabin */
        for (int pass = 0; pass < 2; pass++) {
            gmp_randstate_t rs; gmp_randinit_default(rs);          /* no seeding, as in mpz_millerrabin */
            printf("1024-bit input id %d, pass %d: top 64 bits of the first 4 bases:", id, pass);
            for (int j = 0; j < 4; j++) {
                mpz_urandomm(x, rs, nm); mpz_add_ui(x, x, 3);
                mpz_tdiv_q_2exp(t, x, mpz_sizeinbase(x, 2) > 64 ? mpz_sizeinbase(x, 2) - 64 : 0);
                gmp_printf(" %Zx(%zu bits)", t, mpz_sizeinbase(x, 2));
            }
            printf("\n");
            gmp_randclear(rs);
        }
    }
    fclose(in);

    printf("\n== E. instructions of one mpz_powm(r, base, (n-1)/2, n), minimum of five calls; n a random odd modulus with exactly k bits (seeded)\n");
    printf("%6s %14s %14s %14s %14s   %s\n", "bits", "base 2", "base 3", "64-bit base", "wide base", "ratios to wide base");
    {
        gmp_randstate_t rs; gmp_randinit_mt(rs); gmp_randseed_ui(rs, 4242);
        for (int si = 0; si < 4; si++) {
            int bits2 = sizes[si];
            mpz_urandomb(n, rs, bits2); mpz_setbit(n, bits2 - 1); mpz_setbit(n, 0);
            mpz_sub_ui(E, n, 1); mpz_fdiv_q_2exp(E, E, 1);
            unsigned long long d[4];
            for (int which = 0; which < 4; which++) {
                if (which == 0) mpz_set_ui(b, 2);
                else if (which == 1) mpz_set_ui(b, 3);
                else if (which == 2) { mpz_urandomb(b, rs, 64); mpz_setbit(b, 63); }
                else mpz_urandomm(b, rs, n);
                mpz_powm(r, b, E, n);
                d[which] = ~0ULL;
                for (int rep = 0; rep < 5; rep++) {     /* minimum of five calls */
                    unsigned long long i0 = instr(); mpz_powm(r, b, E, n); unsigned long long dd = instr() - i0;
                    if (dd < d[which]) d[which] = dd;
                }
            }
            printf("%6d %14llu %14llu %14llu %14llu   %.4f %.4f %.4f\n", bits2, d[0], d[1], d[2], d[3],
                   (double)d[0] / d[3], (double)d[1] / d[3], (double)d[2] / d[3]);
        }
        gmp_randclear(rs);
    }

    printf("\n== F. reps\n");
    {
        mpz_t lim; mpz_init(lim);
        mpz_set_ui(lim, 35); mpz_mul_2exp(lim, lim, 46);
        mpz_sub_ui(t, lim, 100000); mpz_nextprime(x, t);            /* a prime just below 35*2^46 */
        mpz_nextprime(nq, lim);                                     /* a prime just above */
        int r_below = mpz_probab_prime_p(x, 31), r_above24 = mpz_probab_prime_p(nq, 24), r_above31 = mpz_probab_prime_p(nq, 31);
        gmp_printf("35*2^46 = %Zd; prime below %Zd -> mpz_probab_prime_p(.,31) = %d; prime above %Zd -> (.,24) = %d, (.,31) = %d\n",
                   lim, x, r_below, nq, r_above24, r_above31);
        in = fopen(argv[1], "r");
        while (in && fgets(line, sizeof line, in))
            if (line[0] != '#' && sscanf(line, "%d %d %c %s", &bits, &id, &kind, hex) == 4 && bits == 1024 && id == 0) break;
        if (in) fclose(in);
        mpz_set_str(n, hex, 16);
        mpz_sub_ui(E, n, 1); mpz_fdiv_q_2exp(E, E, 1);
        gmp_randstate_t rs; gmp_randinit_mt(rs); gmp_randseed_ui(rs, 5); mpz_urandomm(b, rs, n); gmp_randclear(rs);
        volatile long sink = 0;
        mpz_powm(r, b, E, n);
        unsigned long long i0 = instr(); mpz_powm(r, b, E, n); unsigned long long unit = instr() - i0;
        int repsv[] = {-5, 0, 1, 24, 25, 26, 31, 40};
        printf("1024-bit input id 0; unit (one wide mpz_powm) = %llu instructions\n", unit);
        unsigned long long base24 = 0;
        for (int k = 0; k < 8; k++) {
            sink += mpz_probab_prime_p(n, repsv[k]);
            i0 = instr(); int res = mpz_probab_prime_p(n, repsv[k]); unsigned long long d = instr() - i0; sink += res;
            if (repsv[k] == 24) base24 = d;
            printf("   reps=%3d result=%d instructions=%llu = %.3f units", repsv[k], res, d, (double)d / unit);
            if (repsv[k] > 24 && base24) printf("   (minus reps=24: %.3f units)", (double)(d - base24) / unit);
            printf("\n");
        }
        mpz_clear(lim);
    }
    return 0;
}
