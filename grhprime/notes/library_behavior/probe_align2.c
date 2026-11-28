/* probe_align2.c -- second placement probe: is the cycle count of one mpz_powm a function of the stack
 * position of the caller?
 *
 * usage: probe_align2 INPUTS BITS ID REPS STEP COUNT
 *
 * Paddings 0, STEP, 2*STEP, ..., (COUNT-1)*STEP bytes are visited REPS times in a freshly shuffled order
 * (seeded), so that a disturbance in time cannot line up with one padding.  Only the unit is called:
 * mpz_powm(r, B, (n-1)/2, n) with a wide base.  Output per padding: the three lowest cycle counts and the
 * median, and the instruction count range. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <alloca.h>
#include <unistd.h>
#include <libproc.h>
#include <gmp.h>

static void counters(unsigned long long *ins, unsigned long long *cyc) {
    struct rusage_info_v4 ri;
    proc_pid_rusage(getpid(), RUSAGE_INFO_V4, (rusage_info_t *)&ri);
    *ins = ri.ri_instructions; *cyc = ri.ri_cycles;
}
static mpz_t n, B, E, r;
static volatile long sink;
__attribute__((noinline)) static int call_padded(size_t pad) {
    volatile char *p = alloca(pad + 16);
    p[0] = 0;
    mpz_powm(r, B, E, n);
    return (int)mpz_getlimbn(r, 0) & 1;
}
static int cmpu(const void *a, const void *b) { unsigned long long x = *(const unsigned long long *)a, y = *(const unsigned long long *)b; return (x > y) - (x < y); }

int main(int argc, char **argv) {
    if (argc < 7) { fprintf(stderr, "usage: %s INPUTS BITS ID REPS STEP COUNT\n", argv[0]); return 2; }
    int want_bits = atoi(argv[2]), want_id = atoi(argv[3]), reps = atoi(argv[4]), step = atoi(argv[5]), count = atoi(argv[6]);
    FILE *in = fopen(argv[1], "r");
    if (!in) { perror("inputs"); return 1; }
    static char line[1 << 16], hex[1 << 16]; int bits, id, found = 0; char kind;
    mpz_inits(n, B, E, r, NULL);
    while (fgets(line, sizeof line, in))
        if (line[0] != '#' && sscanf(line, "%d %d %c %s", &bits, &id, &kind, hex) == 4 && bits == want_bits && id == want_id) { found = 1; break; }
    if (!found) { fprintf(stderr, "input not found\n"); return 1; }
    mpz_set_str(n, hex, 16);
    gmp_randstate_t rs; gmp_randinit_mt(rs); gmp_randseed_ui(rs, 99);
    mpz_urandomm(B, rs, n); mpz_sub_ui(E, n, 1); mpz_fdiv_q_2exp(E, E, 1);
    unsigned long long *cyc = malloc(sizeof(*cyc) * count * reps), ilo = ~0ULL, ihi = 0;
    int *order = malloc(sizeof(int) * count);
    sink += call_padded(0);
    for (int rep = 0; rep < reps; rep++) {
        for (int i = 0; i < count; i++) order[i] = i;
        for (int i = count - 1; i > 0; i--) { int j = (int)gmp_urandomm_ui(rs, i + 1); int t = order[i]; order[i] = order[j]; order[j] = t; }
        for (int k = 0; k < count; k++) {
            unsigned long long i0, c0, i1, c1;
            counters(&i0, &c0);
            sink += call_padded((size_t)order[k] * step);
            counters(&i1, &c1);
            cyc[order[k] * reps + rep] = c1 - c0;
            if (i1 - i0 < ilo) ilo = i1 - i0;
            if (i1 - i0 > ihi) ihi = i1 - i0;
        }
    }
    printf("bits=%d id=%d: %d paddings (step %d), %d visits each in shuffled order; instructions %llu..%llu\n", bits, id, count, step, reps, ilo, ihi);
    printf("%8s %12s %12s %12s %12s\n", "padding", "lowest", "2nd", "3rd", "median");
    unsigned long long glo = ~0ULL, ghi = 0;
    for (int i = 0; i < count; i++) {
        qsort(cyc + i * reps, reps, sizeof(*cyc), cmpu);
        printf("%8d %12llu %12llu %12llu %12llu\n", i * step, cyc[i * reps], cyc[i * reps + 1], cyc[i * reps + 2], cyc[i * reps + reps / 2]);
        if (cyc[i * reps] < glo) glo = cyc[i * reps];
        if (cyc[i * reps] > ghi) ghi = cyc[i * reps];
    }
    printf("lowest of the per-padding minima %llu, highest %llu, spread %.2f%%\n", glo, ghi, 100.0 * (ghi - glo) / glo);
    return 0;
}
