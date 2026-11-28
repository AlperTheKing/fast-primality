/* Screening of all products of three distinct primes in [LO, HI] with the one-round
 * formulas of spec section 6.2 (validated against brute force and the dlog counter):
 * for every inert/split pattern with an odd number of inert primes,
 *   P8 = 8^-2 prod g_p/U_p  if (C1) and (C3) hold, else 0,
 *   SQFT3 = P8 3^-B (1 + 8 S).
 * Also the quantity of the three-inert lemma used by the paper: prod rho_p * (p1^2 - 1)
 * with rho_p = gcd(n/p - 1, p^2 - 1)/(p^2 - 1) (no 2-adic conditions).
 * Output: the top triples for each quantity.
 * Build: cc -O2 -o triple_screen triple_screen.c -lm
 * Run:   ./triple_screen LO HI MINFACTOR_FOR_SQFT3
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
typedef unsigned long long u64;
typedef __uint128_t u128;

static u64 gcd(u64 a, u64 b) { while (b) { u64 t = a % b; a = b; b = t; } return a; }
static int v2(u64 m) { return m ? __builtin_ctzll(m) : 99; }
static int v3(u64 m) { int e = 0; while (m && m % 3 == 0) { m /= 3; e++; } return e; }

#define TOP 12
typedef struct { double val; u64 p[3]; int pat; } ent;
static void push(ent *t, double val, u64 *p, int pat) {
    if (val <= t[TOP - 1].val) return;
    int i = TOP - 1;
    while (i > 0 && t[i - 1].val < val) { t[i] = t[i - 1]; i--; }
    t[i].val = val; t[i].p[0] = p[0]; t[i].p[1] = p[1]; t[i].p[2] = p[2]; t[i].pat = pat;
}
static void show(const char *name, ent *t) {
    printf("%s\n", name);
    for (int i = 0; i < TOP && t[i].val > 0; i++)
        printf("   %.6e  %llu*%llu*%llu = %llu  inert-mask=%d\n", t[i].val, t[i].p[0], t[i].p[1], t[i].p[2],
               t[i].p[0] * t[i].p[1] * t[i].p[2], t[i].pat);
}

int main(int argc, char **argv) {
    u64 lo = strtoull(argv[1], 0, 10), hi = strtoull(argv[2], 0, 10), lo3 = strtoull(argv[3], 0, 10);
    char *sv = calloc(hi + 1, 1);
    u64 *P = malloc(sizeof(u64) * (hi + 1)); int np = 0;
    for (u64 i = 2; i <= hi; i++) if (!sv[i]) { if (i >= lo) P[np++] = i; for (u64 j = i * i; j <= hi; j += i) sv[j] = 1; }
    ent lemma[TOP] = {{0}}, sq1[TOP] = {{0}}, sq3[TOP] = {{0}}, sq1all[TOP] = {{0}};
    double lemma_max = 0; u64 cnt = 0, nacc = 0, over1 = 0, over3 = 0, lemma_viol = 0;
    const double B1 = 1.0 / 4096, B3 = 16.0 / 331776;
    for (int a = 0; a < np; a++) for (int b = a + 1; b < np; b++) for (int c = b + 1; c < np; c++) {
        u64 p[3] = {P[a], P[b], P[c]};
        u64 n = p[0] * p[1] * p[2];
        cnt++;
        int e2 = v2(n - 1) + v2(n + 1);
        int e3 = v3(n - 1) + v3(n + 1);
        (void)e3;
        u64 gi[3], gs[3]; double ri[3], rs[3];
        for (int t = 0; t < 3; t++) {
            u64 M = p[t] * p[t] - 1, Q = p[t] - 1;
            gi[t] = gcd((n / p[t] - 1) % M, M);
            u64 nq = n % Q; u64 x = (u64)(((u128)nq * nq + Q - 1) % Q);
            gs[t] = gcd(x, Q);
            ri[t] = (double)gi[t] / (double)M;
            rs[t] = (double)gs[t] / ((double)Q * Q);
        }
        double lem = ri[0] * ri[1] * ri[2] * (double)(p[0] * p[0] - 1);
        if (lem > lemma_max) lemma_max = lem;
        if (lem >= 1.0) lemma_viol++;
        push(lemma, lem, p, 7);
        for (int mask = 1; mask < 8; mask++) {
            if (!(__builtin_popcount(mask) & 1)) continue;
            double P8 = 1.0 / 64; int C1 = 1, C3 = 0, B = 0, bmin = 99;
            for (int t = 0; t < 3; t++) {
                int inert = (mask >> t) & 1;
                u64 g = inert ? gi[t] : gs[t];
                P8 *= inert ? ri[t] : rs[t];
                if (v2(g) != e2) C1 = 0;
                if (inert && v2(p[t] * p[t] - 1) == e2) C3 ^= 1;
                int bb = v3(g); B += bb; if (bb < bmin) bmin = bb;
            }
            push(sq1all, P8, p, mask);
            if (!(C1 && C3)) continue;
            double S = 0; for (int k = 1; k <= bmin; k++) S += pow(3.0, 3.0 * (k - 1));
            double s3 = P8 * pow(3.0, -B) * (1 + 8 * S);
            nacc++;
            push(sq1, P8, p, mask);
            if (p[0] >= lo3) push(sq3, s3, p, mask);
            if (P8 > B1) over1++;
            if (p[0] >= lo3 && s3 > B3) over3++;
        }
    }
    printf("triples of primes in [%llu, %llu]: %llu; (triple, pattern) with accepting elements: %llu\n", lo, hi, cnt, nacc);
    printf("lemma quantity prod rho_p * (p1^2-1): max %.6f, triples with value >= 1: %llu\n", lemma_max, lemma_viol);
    show("top lemma quantity (three inert, no 2-adic conditions):", lemma);
    show("top P8 ignoring (C1),(C3) (upper bound on one SQFT round):", sq1all);
    show("top exact one-round SQFT (formula, (C1),(C3) applied):", sq1);
    printf("SQFT3 restricted to smallest factor >= %llu\n", lo3);
    show("top exact one-round SQFT3, state 1 (formula):", sq3);
    printf("exceeding 2^-12: %llu ; exceeding 16/331776 (factors >= %llu): %llu\n", over1, lo3, over3);
    return 0;
}
