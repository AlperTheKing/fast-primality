/* Single-thread time for a proof by the native library on a corpus prime. */
#define _POSIX_C_SOURCE 200809L
#include <stdio.h>
#include <gmp.h>
#include <flint/fmpz.h>
#include <stdint.h>
#include <stdlib.h>
#include <time.h>
#include <inttypes.h>

static uint64_t ns(clockid_t clock) {
    struct timespec t;
    if (clock_gettime(clock, &t)) abort();
    return (uint64_t)t.tv_sec * UINT64_C(1000000000) + (uint64_t)t.tv_nsec;
}

int main(int argc, char **argv) {
    if (argc != 2) return 2;
    FILE *input = fopen(argv[1], "r");
    if (!input) return 2;
    mpz_t z;
    mpz_init(z);
    if (!mpz_inp_str(z, input, 0)) return 2;
    fclose(input);
    fmpz_t n;
    fmpz_init(n);
    fmpz_set_mpz(n, z);
    flint_set_num_threads(1);
    uint64_t wall = ns(CLOCK_MONOTONIC);
    uint64_t cpu = ns(CLOCK_PROCESS_CPUTIME_ID);
    int verdict = fmpz_is_prime(n);
    cpu = ns(CLOCK_PROCESS_CPUTIME_ID) - cpu;
    wall = ns(CLOCK_MONOTONIC) - wall;
    printf("file,bits,method,prime,workers,wall_ns,cpu_ns\n");
    printf("%s,%zu,fmpz_is_prime,%d,1,%" PRIu64 ",%" PRIu64 "\n",
           argv[1], mpz_sizeinbase(z, 2), verdict, wall, cpu);
    fmpz_clear(n);
    mpz_clear(z);
    return verdict == 1 ? 0 : 1;
}
