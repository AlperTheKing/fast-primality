/*
 * psi_search.c: exhaustive check of the least strong pseudoprimes psi_1..psi_4.
 *
 * Usage: psi_search LO HI      (odd n with LO <= n < HI, HI < 2^63)
 *
 * For every odd composite n in the range that is a strong probable prime to
 * base 2, prints "HIT n k" where k is the number of leading prime bases
 * 2,3,5,7,11,13 that n passes.  Compositeness is decided by trial division.
 * n coprime to 210 is not assumed for base 2; candidates divisible by 3, 5 or
 * 7 can only reach k = 1, 2, 3 respectively, which the k value reflects.
 */
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>

typedef unsigned __int128 u128;

static int sprp(uint64_t n, uint64_t a) {
    uint64_t d = n - 1; int s = 0;
    while (!(d & 1)) { d >>= 1; s++; }
    uint64_t x = 1, b = a % n;
    while (d) { if (d & 1) x = (u128)x * b % n; b = (u128)b * b % n; d >>= 1; }
    if (x == 1 || x == n - 1) return 1;
    for (int i = 1; i < s; i++) { x = (u128)x * x % n; if (x == n - 1) return 1; }
    return 0;
}

static int composite(uint64_t n) {
    for (uint64_t d = 3; d * d <= n; d += 2) if (n % d == 0) return 1;
    return 0;
}

int main(int argc, char **argv) {
    uint64_t lo = strtoull(argv[1], NULL, 10), hi = strtoull(argv[2], NULL, 10);
    static const uint64_t B[] = {2, 3, 5, 7, 11, 13};
    if (lo < 3) lo = 3;
    if (!(lo & 1)) lo++;
    for (uint64_t n = lo; n < hi; n += 2) {
        if (!sprp(n, 2)) continue;
        if (!composite(n)) continue;
        int k = 1;
        while (k < 6 && n % B[k] != 0 && sprp(n, B[k])) k++;
        printf("HIT %llu %d\n", (unsigned long long)n, k);
    }
    printf("RANGE %llu %llu\n", (unsigned long long)lo, (unsigned long long)hi);
    return 0;
}
