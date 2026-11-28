/* tdiv.c -- referee's primality certificates by trial division up to the square root
   (no theorem needed).  usage: tdiv n1 n2 ...   (each < 2^63) */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
int main(int argc, char **argv) {
    int bad = 0;
    for (int i = 1; i < argc; i++) {
        uint64_t n = strtoull(argv[i], 0, 10), f = 0;
        if (n < 2) f = 1;
        else if (n % 2 == 0 && n != 2) f = 2;
        else for (uint64_t d = 3; d * d <= n; d += 2) if (n % d == 0) { f = d; break; }
        if (f) { printf("%llu COMPOSITE (factor %llu)\n", (unsigned long long)n, (unsigned long long)f); bad++; }
        else printf("%llu prime (trial division to sqrt)\n", (unsigned long long)n);
    }
    printf("%d numbers, %d composite\n", argc - 1, bad);
    return bad != 0;
}
