/* carm3.c - all Carmichael numbers N = p q r (p < q < r primes) whose smallest
 * prime factor p lies in [PLO, PHI].  Complete for those p.
 *
 * Method (elementary).  Korselt: p-1 | qr-1, q-1 | pr-1, r-1 | pq-1.  Put
 *   pq - 1 = h3 (r - 1)   (2 <= h3 <= p-1 because q <= r-1 < pq-1),
 *   pr - 1 = h2 (q - 1),  Delta = h2 h3 - p^2.
 * Eliminating r gives (q - 1) Delta = (p - 1)(p + h3), so Delta > 0,
 * Delta = -p^2 (mod h3), Delta | (p-1)(p+h3) and Delta < p + h3 (as q > p).
 * The program runs over p, h3 and the admissible Delta, forms q and r, tests
 * both for primality (deterministic Miller-Rabin, valid below 3.3e24) and then
 * re-checks all three Korselt divisibilities directly.
 *
 * usage: carm3 PLO PHI      output lines: p q r N
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;

static u64 mulmod(u64 a, u64 b, u64 n) { return (u64)((u128)a * b % n); }
static u64 powmod(u64 b, u64 e, u64 n) {
    u64 r = 1; b %= n;
    while (e) { if (e & 1) r = mulmod(r, b, n); b = mulmod(b, b, n); e >>= 1; }
    return r;
}
static int is_prime(u64 n) {
    static const u64 B[12] = {2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37};
    if (n < 2) return 0;
    for (int i = 0; i < 12; i++) { if (n == B[i]) return 1; if (n % B[i] == 0) return 0; }
    u64 d = n - 1; int s = 0;
    while (!(d & 1)) { d >>= 1; s++; }
    for (int i = 0; i < 12; i++) {
        u64 x = powmod(B[i], d, n);
        if (x == 1 || x == n - 1) continue;
        int ok = 0;
        for (int j = 1; j < s; j++) { x = mulmod(x, x, n); if (x == n - 1) { ok = 1; break; } }
        if (!ok) return 0;
    }
    return 1;
}
static void pr128(u128 x) {
    char buf[48]; int i = 47; buf[i] = 0;
    if (!x) buf[--i] = '0';
    while (x) { buf[--i] = (char)('0' + (int)(x % 10)); x /= 10; }
    fputs(buf + i, stdout);
}

int main(int argc, char **argv) {
    if (argc != 3) { fprintf(stderr, "usage: carm3 PLO PHI\n"); return 2; }
    u64 PLO = strtoull(argv[1], 0, 10), PHI = strtoull(argv[2], 0, 10);
    for (u64 p = PLO | 1; p <= PHI; p += 2) {
        if (p < 3 || !is_prime(p)) continue;
        for (u64 h3 = 2; h3 < p; h3++) {
            u64 T = (p - 1) * (p + h3);
            u64 d0 = (h3 - (p * p) % h3) % h3;          /* Delta = -p^2 (mod h3) */
            if (d0 == 0) d0 = h3;
            for (u64 D = d0; D < p + h3; D += h3) {
                if (T % D) continue;
                u64 q = 1 + T / D;
                if (q <= p || (p * q - 1) % h3) continue;
                u64 r = 1 + (p * q - 1) / h3;
                if (r <= q) continue;
                if ((u64)(((u128)q * r - 1) % (p - 1))) continue;
                if ((u64)(((u128)p * r - 1) % (q - 1))) continue;
                if (!is_prime(q) || !is_prime(r)) continue;
                printf("%llu %llu %llu ", (unsigned long long)p, (unsigned long long)q,
                       (unsigned long long)r);
                pr128((u128)p * q * r);
                putchar('\n');
            }
        }
    }
    return 0;
}
