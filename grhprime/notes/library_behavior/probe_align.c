/* probe_align.c -- how much does the cycle count of the same call change when only the stack position of
 * the caller changes?  (GMP allocates most temporaries with alloca, so their addresses move with the frame.)
 *
 * usage: probe_align INPUTS BITS ID REPS STEP COUNT
 *
 * For the stack paddings 0, STEP, ..., (COUNT-1)*STEP bytes, visited REPS times in a freshly shuffled order
 * (seeded; a disturbance in time cannot line up with one padding), the program calls with the same arguments
 *     U      mpz_powm(r, B, (n-1)/2, n), B wide
 *     powm2  mpz_powm(r, 2, (n-1)/2, n)
 *     gmp24  mpz_probab_prime_p(n, 24)
 *     flint  fmpz_is_probabprime(n)
 * and prints, per routine, the minimum cycles for every padding; then the lowest, the median and the highest
 * of these per-padding minima, and the ratios to the unit.  Retired instructions are printed too; they must
 * not depend on the padding.
 *
 * Note: gmp.h declares mpz_probab_prime_p with the "pure" attribute, so a compiler may delete a call whose
 * result is unused.  Every result is therefore added to a volatile sink.  (A first version of this probe
 * discarded the result and measured an empty call; bench.c and class_scan.c were checked against this: their
 * instruction counts for mpz_probab_prime_p agree with those of __gmpz_millerrabin, which has no attribute.) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <alloca.h>
#include <unistd.h>
#include <libproc.h>
#include <gmp.h>
#include <flint/flint.h>
#include <flint/fmpz.h>

static void counters(unsigned long long *ins, unsigned long long *cyc) {
    struct rusage_info_v4 ri;
    proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t *)&ri);
    *ins = ri.ri_instructions; *cyc = ri.ri_cycles;
}

static mpz_t n, B, E, two, r;
static fmpz_t nf;
static volatile long sink;

__attribute__((noinline)) static int call_padded(int which, size_t pad) {
    volatile char *p = alloca(pad + 16);
    p[0] = 0;
    switch (which) {
    case 0: mpz_powm(r, B, E, n); return (int)(mpz_getlimbn(r, 0) & 1);
    case 1: mpz_powm(r, two, E, n); return (int)(mpz_getlimbn(r, 0) & 1);
    case 2: return mpz_probab_prime_p(n, 24);
    default: return fmpz_is_probabprime(nf);
    }
}
static int cmpu(const void *a, const void *b) { unsigned long long x = *(const unsigned long long *)a, y = *(const unsigned long long *)b; return (x > y) - (x < y); }

#define NW 4
int main(int argc, char **argv) {
    if (argc < 7) { fprintf(stderr, "usage: %s INPUTS BITS ID REPS STEP COUNT\n", argv[0]); return 2; }
    int want_bits = atoi(argv[2]), want_id = atoi(argv[3]), reps = atoi(argv[4]), step = atoi(argv[5]), count = atoi(argv[6]);
    FILE *in = fopen(argv[1], "r");
    if (!in) { perror("inputs"); return 1; }
    static char line[1 << 16], hex[1 << 16]; int bits, id, found = 0; char kind;
    mpz_inits(n, B, E, two, r, NULL);
    fmpz_init(nf);
    while (fgets(line, sizeof line, in))
        if (line[0] != '#' && sscanf(line, "%d %d %c %s", &bits, &id, &kind, hex) == 4 && bits == want_bits && id == want_id) { found = 1; break; }
    if (!found) { fprintf(stderr, "input not found\n"); return 1; }
    mpz_set_str(n, hex, 16);
    fmpz_set_mpz(nf, n);
    gmp_randstate_t rs; gmp_randinit_mt(rs); gmp_randseed_ui(rs, 99);
    mpz_urandomm(B, rs, n); mpz_sub_ui(E, n, 1); mpz_fdiv_q_2exp(E, E, 1); mpz_set_ui(two, 2);
    unsigned long long *best = malloc(sizeof(*best) * NW * count), ilo[NW], ihi[NW];
    int *order = malloc(sizeof(int) * count);
    for (int i = 0; i < NW * count; i++) best[i] = ~0ULL;
    for (int w = 0; w < NW; w++) { ilo[w] = ~0ULL; ihi[w] = 0; sink += call_padded(w, 0); }
    for (int rep = 0; rep < reps; rep++) {
        for (int i = 0; i < count; i++) order[i] = i;
        for (int i = count - 1; i > 0; i--) { int j = (int)gmp_urandomm_ui(rs, i + 1); int t = order[i]; order[i] = order[j]; order[j] = t; }
        for (int k = 0; k < count; k++)
            for (int w = 0; w < NW; w++) {
                unsigned long long i0, c0, i1, c1;
                counters(&i0, &c0);
                sink += call_padded(w, (size_t)order[k] * step);
                counters(&i1, &c1);
                if (c1 - c0 < best[w * count + order[k]]) best[w * count + order[k]] = c1 - c0;
                if (i1 - i0 < ilo[w]) ilo[w] = i1 - i0;
                if (i1 - i0 > ihi[w]) ihi[w] = i1 - i0;
            }
    }
    const char *nm[NW] = {"U (mpz_powm wide)", "mpz_powm base 2", "mpz_probab_prime_p(n,24)", "fmpz_is_probabprime"};
    printf("input: bits=%d id=%d kind=%c; paddings 0..%d step %d; %d visits per padding, shuffled\n", bits, id, kind, (count - 1) * step, step, reps);
    unsigned long long lo[NW], med[NW], hi[NW];
    for (int w = 0; w < NW; w++) {
        printf("%-26s per-padding minimum cycles /10000:", nm[w]);
        for (int i = 0; i < count; i++) printf(" %llu", best[w * count + i] / 10000);
        printf("\n");
        qsort(best + w * count, count, sizeof(*best), cmpu);
        lo[w] = best[w * count]; med[w] = best[w * count + count / 2]; hi[w] = best[w * count + count - 1];
        printf("%-26s lowest %llu  median %llu  highest %llu  (highest/lowest %.3f); instructions %llu..%llu\n",
               nm[w], lo[w], med[w], hi[w], (double)hi[w] / lo[w], ilo[w], ihi[w]);
    }
    for (int w = 1; w < NW; w++)
        printf("ratio %-26s to U: lowest/lowest %.3f  median/median %.3f  lowest/highest %.3f  highest/lowest %.3f\n", nm[w],
               (double)lo[w] / lo[0], (double)med[w] / med[0], (double)lo[w] / hi[0], (double)hi[w] / lo[0]);
    printf("sink=%ld\n", (long)sink);
    return 0;
}
