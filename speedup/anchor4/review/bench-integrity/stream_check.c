/*
 * stream_check.c -- reviewer's independent primality filter (GMP only, no A4 code).
 * Reads hexadecimal integers, one per line; prints "1" (probable prime) or "0" per line.
 * A number is "1" when it has no prime factor below 2^20 and mpz_probab_prime_p(n, 25)
 * (Baillie-PSW plus one Miller-Rabin round in GMP 6.3) accepts it.
 *
 * Build: cc -isystem /opt/homebrew/opt/gmp/include -O2 -std=c11 stream_check.c \
 *           -L/opt/homebrew/opt/gmp/lib -lgmp -o stream_check
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <gmp.h>

#define LIMIT (1u << 20)

int main(void)
{
    /* sieve and group products below 2^64 */
    unsigned char *s = calloc(LIMIT + 1, 1);
    uint32_t *pr = malloc(sizeof(uint32_t) * 90000);
    size_t np = 0;
    for (uint64_t i = 2; i <= LIMIT; i++) {
        if (s[i])
            continue;
        pr[np++] = (uint32_t)i;
        for (uint64_t j = i * i; j <= LIMIT; j += i)
            s[j] = 1;
    }
    free(s);
    uint64_t *grp = malloc(sizeof(uint64_t) * np);
    size_t ng = 0, i = 1;
    while (i < np) {
        uint64_t prod = 1;
        while (i < np && prod <= UINT64_MAX / pr[i])
            prod *= pr[i++];
        grp[ng++] = prod;
    }
    mpz_t n, g;
    mpz_init(n);
    mpz_init(g);
    char *line = NULL;
    size_t cap = 0;
    while (getline(&line, &cap, stdin) > 0) {
        line[strcspn(line, "\r\n")] = 0;
        if (!*line)
            continue;
        if (mpz_set_str(n, line, 16) != 0) {
            fprintf(stderr, "bad input\n");
            return 2;
        }
        int ok = 1;
        for (size_t j = 0; j < ng && ok; j++) {
            uint64_t r = mpn_mod_1(mpz_limbs_read(n), (mp_size_t)mpz_size(n), grp[j]);
            /* gcd(r, group product) != 1  <=>  a prime of the group divides n */
            uint64_t a = grp[j], b = r;
            while (b) {
                uint64_t t = a % b;
                a = b;
                b = t;
            }
            if (a != 1)
                ok = 0;
        }
        if (ok)
            ok = mpz_probab_prime_p(n, 25) != 0;
        puts(ok ? "1" : "0");
        fflush(stdout);
    }
    return 0;
}
