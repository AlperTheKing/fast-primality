/* Baillie-PSW timing for the comparison in the paper: median of seven runs of FLINT's
   fmpz_is_probabprime_BPSW, one thread, for every number of a file (one decimal per line).
   Build: cc -O2 bpsw_time.c -I<flint>/include -L<flint>/lib -lflint -lgmp -o bpsw_time
   Output: bits line milliseconds verdict */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include <gmp.h>
#include <flint/flint.h>
#include <flint/fmpz.h>

static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec + 1e-9 * t.tv_nsec; }
static int cmp(const void *a, const void *b) { double x = *(const double *)a, y = *(const double *)b; return (x > y) - (x < y); }

int main(int argc, char **argv)
{
    if (argc != 2) return 2;
    FILE *f = fopen(argv[1], "r");
    if (!f) return 2;
    char *line = NULL; size_t cap = 0; long k = 0;
    flint_set_num_threads(1);
    while (getline(&line, &cap, f) > 0) {
        if (line[0] == '#' || line[0] == '\n') continue;
        line[strcspn(line, "\r\n")] = 0;
        fmpz_t n; fmpz_init(n);
        if (fmpz_set_str(n, line, 10)) return 2;
        double t[7]; int res = 0;
        for (int r = 0; r < 7; r++) { double t0 = now(); res = fmpz_is_probabprime_BPSW(n); t[r] = now() - t0; }
        qsort(t, 7, sizeof(double), cmp);
        printf("%zu %ld %.4f %s\n", fmpz_bits(n), k, 1e3 * t[3], res ? "probable-prime" : "composite");
        fflush(stdout);
        fmpz_clear(n); k++;
    }
    return 0;
}
