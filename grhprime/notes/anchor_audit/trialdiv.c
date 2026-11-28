/* trialdiv.c - certify primality by trial division up to the square root.
 * Reads positive integers below 2^64 from stdin, one per line; prints
 * "n prime" or "n composite f" (f the smallest prime factor).
 * Used to certify every prime factor quoted in anchor_audit.md independently
 * of the Miller-Rabin routines in carm3.c and families.py. */
#include <stdio.h>
#include <stdint.h>
int main(void) {
    unsigned long long x;
    int bad = 0, n = 0;
    while (scanf("%llu", &x) == 1) {
        uint64_t f = 0;
        if (x < 2) f = 1;
        else if (x % 2 == 0 && x != 2) f = 2;
        else for (uint64_t d = 3; d <= x / d; d += 2) if (x % d == 0) { f = d; break; }
        n++;
        if (f) { bad++; printf("%llu composite %llu\n", x, (unsigned long long)f); }
        else printf("%llu prime\n", x);
    }
    fprintf(stderr, "%d numbers, %d composite\n", n, bad);
    return 0;
}
