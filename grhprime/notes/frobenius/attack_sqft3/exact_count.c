/* Exact acceptance counts of one SQFT round and one SQFT3 round (state 1) for a
 * composite n, over z uniform on U_-1(n, c) = { z : (N(z)/n) = -1 }.
 *
 * Two independent methods:
 *   dlog  : n squarefree with known prime factors.  By the Chinese remainder theorem
 *           R(n, c) = prod R(p, c).  Each local unit group is written with generators
 *           (F_{p^2}^* = <g> for (c/p) = -1, F_p^* x F_p^* = <gam> x <gam> for
 *           (c/p) = +1) and every local unit is visited once (all exponents k, or all
 *           pairs (k1, k2)).  The round's tests become exponent congruences; conj(g) =
 *           g^p is checked on the ring element, Phi_3 is evaluated on ring elements.
 *   brute : every nonzero z = e0 + e1 x mod n, literal ring arithmetic mod n (small n,
 *           any n, squarefree or not).
 * Both evaluate every anchor eps with eps^4 = -1 in R(n, c).
 *
 * Input lines:  mode n c w p_1 ... p_w e0 e1        (e0 e1 = MR2's anchor, or -1 -1)
 * Output lines: n c Uminus1 Zzero nanch ncompat  sqftMax sqft3Max
 *               sqftCompatMin sqftCompatMax sqft3CompatMin sqft3CompatMax a0CompatMax
 *               incompatMax  mr2Sqft mr2Sqft3  [checks]
 * (counts are numbers of z; probabilities are count / Uminus1.)
 *
 * Build: cc -O2 -o exact_count exact_count.c
 */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>

typedef unsigned long long u64;
typedef __uint128_t u128;
typedef long long i64;

static u64 mulmod(u64 a, u64 b, u64 m) {
    if (m <= 0xFFFFFFFFULL && a < m && b < m) return a * b % m;
    return (u64)((u128)a * b % m);
}
static u64 powmod(u64 a, u64 e, u64 m) {
    u64 r = 1 % m; a %= m;
    while (e) { if (e & 1) r = mulmod(r, a, m); e >>= 1; if (e) a = mulmod(a, a, m); }
    return r;
}
static int jacobi(u64 a, u64 n) {          /* n odd > 0 */
    int r = 1; a %= n;
    while (a) {
        while (!(a & 1)) { a >>= 1; u64 t = n & 7; if (t == 3 || t == 5) r = -r; }
        u64 t = a; a = n; n = t;
        if ((a & 3) == 3 && (n & 3) == 3) r = -r;
        a %= n;
    }
    return n == 1 ? r : 0;
}

typedef struct { u64 a, b; } el;           /* a + b x */
static el emul(el x, el y, u64 cm, u64 m) {
    el r;
    r.a = (mulmod(x.a, y.a, m) + mulmod(mulmod(x.b, y.b, m), cm, m)) % m;
    r.b = (mulmod(x.a, y.b, m) + mulmod(x.b, y.a, m)) % m;
    return r;
}
static el epow(el x, u64 e, u64 cm, u64 m) {
    el r = {1 % m, 0};
    while (e) { if (e & 1) r = emul(r, x, cm, m); e >>= 1; if (e) x = emul(x, x, cm, m); }
    return r;
}
static el epow128(el x, u128 e, u64 cm, u64 m) {
    el r = {1 % m, 0};
    while (e) { if (e & 1) r = emul(r, x, cm, m); e >>= 1; if (e) x = emul(x, x, cm, m); }
    return r;
}
static int eeq(el x, el y) { return x.a == y.a && x.b == y.b; }
static el econj(el x, u64 m) { el r = {x.a, (m - x.b) % m}; return r; }
static el eneg(el x, u64 m) { el r = {(m - x.a) % m, (m - x.b) % m}; return r; }
static int ephi3zero(el y, u64 cm, u64 m) {
    el s = emul(y, y, cm, m);
    return (s.a + y.a + 1) % m == 0 && (s.b + y.b) % m == 0;
}

static void print128(u128 v) {
    char buf[64]; int i = 63; buf[i] = 0;
    if (v == 0) { printf("0"); return; }
    while (v) { buf[--i] = '0' + (int)(v % 10); v /= 10; }
    printf("%s", buf + i);
}

static int distinct_prime_factors(u64 m, u64 *f) {
    int k = 0;
    for (u64 d = 2; d * d <= m; d++)
        if (m % d == 0) { f[k++] = d; while (m % d == 0) m /= d; }
    if (m > 1) f[k++] = m;
    return k;
}

#define UMAX 70
#define NM 81
/* local table T[sym][m][i][f]: sym 0 for +1, 1 for -1; m target index; i = i_p
 * (UMAX+1 = none); f = Phi_3 flag at i_p (1 for i_p = 0) */
typedef struct {
    int split;               /* 0 inert, 1 split */
    u64 p, M;                /* M = p^2-1 (inert) or p-1 (split) */
    u64 units[2];
    u64 *T;                  /* 2 * NM * (UMAX+2) * 2 */
    int nanch;               /* 4 (inert), 16 (split, 8 | p-1) or 0 */
    int anch[16][2];         /* exponent multipliers a (inert: anch[i][0]) */
    int compat[16];
    int mr2_idx;             /* index of MR2's anchor among anch, or -1 */
} local_t;

static u64 *Tptr(local_t *L, int s, int m, int i, int f) {
    return &L->T[(((size_t)s * NM + m) * (UMAX + 2) + i) * 2 + f];
}

static int U3;          /* u = v_3(n^2-1) */
static u128 R3[UMAX + 1]; /* 3^j r */

static void build_local(local_t *L, u64 n, i64 c, u64 p, int have_eps, u64 E0, u64 E1) {
    u64 cm = (u64)(((c % (i64)p) + (i64)p) % (i64)p);
    int leg = jacobi(cm, p);
    if (leg == 0) { fprintf(stderr, "p | c\n"); exit(2); }
    memset(L, 0, sizeof(*L));
    L->p = p;
    L->T = calloc((size_t)2 * NM * (UMAX + 2) * 2, sizeof(u64));
    L->mr2_idx = -1;
    u128 n128 = n;
    u128 E = (n128 * n128 - 1) / 8;
    u64 fac[64]; int nf;
    if (leg == -1) {
        u64 M = p * p - 1;
        L->split = 0; L->M = M;
        nf = distinct_prime_factors(M, fac);
        el g = {0, 0};
        for (u64 a = 0; a < p && !g.b; a++) for (u64 b = 1; b < p; b++) {
            el y = {a, b}; int ok = 1;
            for (int t = 0; t < nf && ok; t++) { el r = epow(y, M / fac[t], cm, p); if (r.a == 1 && r.b == 0) ok = 0; }
            if (ok) { g = y; break; }
        }
        if (!g.b) { fprintf(stderr, "no generator\n"); exit(2); }
        /* checks: conj(g) = g^p; g has order M */
        if (!eeq(econj(g, p), epow(g, p, cm, p))) { fprintf(stderr, "conj(g) != g^p\n"); exit(2); }
        u64 Ng = (mulmod(g.a, g.a, p) + p - mulmod(cm, mulmod(g.b, g.b, p), p)) % p;
        int symg = jacobi(Ng, p);
        u64 nm = (n - p) % M, EM = (u64)(E % M);
        u64 R3M[UMAX + 1];
        for (int j = 0; j <= U3; j++) R3M[j] = (u64)(R3[j] % M);
        for (u64 k = 0; k < M; k++) {
            int s = (symg == -1 && (k & 1)) ? 1 : 0;
            L->units[s]++;
            if (mulmod(k, nm, M) != 0) continue;          /* step 2 fails */
            u64 eE = mulmod(k, EM, M);
            int mm = (eE % (M / 8) == 0) ? (int)(eE / (M / 8)) : 8;
            int ip = UMAX + 1;
            for (int j = 0; j <= U3; j++) if (mulmod(k, R3M[j], M) == 0) { ip = j; break; }
            int f = 1;
            if (ip >= 1 && ip <= U3) {
                el y = epow(g, mulmod(k, R3M[ip - 1], M), cm, p);
                f = ephi3zero(y, cm, p);
            }
            (*Tptr(L, s, mm, ip, f))++;
        }
        L->nanch = 4;
        el h = epow(g, M / 8, cm, p);
        for (int t = 0; t < 4; t++) {
            int a = 2 * t + 1;
            L->anch[t][0] = a;
            L->compat[t] = mulmod((u64)a * (M / 8) % M, nm, M) == 0;
            if (have_eps) {
                el e = {E0 % p, E1 % p};
                if (eeq(epow(h, a, cm, p), e)) L->mr2_idx = t;
            }
        }
        if (have_eps && L->mr2_idx < 0) { fprintf(stderr, "MR2 anchor not of order 8 mod %llu\n", p); exit(2); }
    } else {
        u64 Q = p - 1;
        L->split = 1; L->M = Q;
        u64 sq = 0;
        for (u64 s = 1; s < p; s++) if (mulmod(s, s, p) == cm) { sq = s; break; }
        nf = distinct_prime_factors(Q, fac);
        u64 gam = 0;
        for (u64 a = 2; a < p; a++) {
            int ok = 1;
            for (int t = 0; t < nf && ok; t++) if (powmod(a, Q / fac[t], p) == 1) ok = 0;
            if (ok) { gam = a; break; }
        }
        if (p == 2 || !gam) { fprintf(stderr, "no generator mod %llu\n", p); exit(2); }
        int symgam = jacobi(gam, p);
        u64 nQ = n % Q, EQ = (u64)(E % Q);
        u64 R3Q[UMAX + 1];
        for (int j = 0; j <= U3; j++) R3Q[j] = (u64)(R3[j] % Q);
        int q8 = (Q % 8 == 0);
        /* check the coordinates z = e0 + e1 x -> (e0 + e1 sq, e0 - e1 sq): products go to
         * componentwise products, conj to the swap, the norm to the product A*B */
        for (u64 t = 0; t < 64; t++) {
            el y = {(t * 7919 + 13) % p, (t * 104729 + 7) % p}, y2 = {(t * 31 + 5) % p, (t * 17 + 3) % p};
            el pr = emul(y, y2, cm, p), cj = econj(y, p);
            u64 A = (y.a + mulmod(y.b, sq, p)) % p, B = (y.a + p - mulmod(y.b, sq, p)) % p;
            u64 A2 = (y2.a + mulmod(y2.b, sq, p)) % p, B2 = (y2.a + p - mulmod(y2.b, sq, p)) % p;
            u64 Ap = (pr.a + mulmod(pr.b, sq, p)) % p, Bp = (pr.a + p - mulmod(pr.b, sq, p)) % p;
            u64 Ac = (cj.a + mulmod(cj.b, sq, p)) % p, Bc = (cj.a + p - mulmod(cj.b, sq, p)) % p;
            u64 Ny = (mulmod(y.a, y.a, p) + p - mulmod(cm, mulmod(y.b, y.b, p), p)) % p;
            if (Ap != mulmod(A, A2, p) || Bp != mulmod(B, B2, p) || Ac != B || Bc != A || Ny != mulmod(A, B, p)) {
                fprintf(stderr, "split coordinates wrong mod %llu\n", p); exit(2);
            }
        }
        for (u64 k1 = 0; k1 < Q; k1++) {
            for (u64 k2 = 0; k2 < Q; k2++) {
                int s = (symgam == -1 && ((k1 + k2) & 1)) ? 1 : 0;
                L->units[s]++;
                if (mulmod(k1, nQ, Q) != k2 || mulmod(k2, nQ, Q) != k1) continue;
                int m1 = 8, m2 = 8;
                if (q8) {
                    u64 x1 = mulmod(k1, EQ, Q), x2 = mulmod(k2, EQ, Q);
                    if (x1 % (Q / 8) == 0) m1 = (int)(x1 / (Q / 8));
                    if (x2 % (Q / 8) == 0) m2 = (int)(x2 / (Q / 8));
                }
                int mm = m1 * 9 + m2;
                int ip = UMAX + 1;
                for (int j = 0; j <= U3; j++)
                    if (mulmod(k1, R3Q[j], Q) == 0 && mulmod(k2, R3Q[j], Q) == 0) { ip = j; break; }
                int f = 1;
                if (ip >= 1 && ip <= U3) {
                    u64 y1 = powmod(gam, mulmod(k1, R3Q[ip - 1], Q), p);
                    u64 y2 = powmod(gam, mulmod(k2, R3Q[ip - 1], Q), p);
                    f = ((mulmod(y1, y1, p) + y1 + 1) % p == 0) && ((mulmod(y2, y2, p) + y2 + 1) % p == 0);
                }
                (*Tptr(L, s, mm, ip, f))++;
            }
        }
        L->nanch = 0;
        if (q8) {
            u64 h = powmod(gam, Q / 8, p);
            u64 A = 0, B = 0;
            if (have_eps) {
                u64 e0 = E0 % p, e1 = E1 % p;
                A = (e0 + mulmod(e1, sq, p)) % p;
                B = (e0 + p - mulmod(e1, sq, p)) % p;
            }
            for (int t1 = 0; t1 < 4; t1++) for (int t2 = 0; t2 < 4; t2++) {
                int a1 = 2 * t1 + 1, a2 = 2 * t2 + 1, idx = L->nanch++;
                L->anch[idx][0] = a1; L->anch[idx][1] = a2;
                u64 x1 = (u64)a1 * (Q / 8) % Q, x2 = (u64)a2 * (Q / 8) % Q;
                L->compat[idx] = (mulmod(x1, nQ, Q) == x2) && (mulmod(x2, nQ, Q) == x1);
                if (have_eps && powmod(h, a1, p) == A && powmod(h, a2, p) == B) L->mr2_idx = idx;
            }
        }
        if (have_eps && L->mr2_idx < 0) { fprintf(stderr, "MR2 anchor not of order 8 mod %llu (split)\n", p); exit(2); }
    }
}

static int target_index(local_t *L, int aidx, int j) {
    if (!L->split) return (L->anch[aidx][0] * j) % 8;
    return ((L->anch[aidx][0] * j) % 8) * 9 + (L->anch[aidx][1] * j) % 8;
}

/* counts for one anchor assignment */
static void count_anchor(local_t *Ls, int w, int *aidx, u128 *sqft, u128 *sqft3, u128 *a0) {
    u128 S1 = 0, S3 = 0, A0 = 0;
    for (int j = 1; j < 8; j += 2) {
        int tgt[8];
        for (int t = 0; t < w; t++) tgt[t] = target_index(&Ls[t], aidx[t], j);
        for (int sv = 0; sv < (1 << w); sv++) {
            int par = __builtin_popcount(sv) & 1;    /* product of symbols = (-1)^popcount */
            if (!par) continue;
            u128 prod_all = 1, prod0 = 1;
            for (int t = 0; t < w; t++) {
                int s = (sv >> t) & 1;
                u128 tot = 0;
                for (int i = 0; i <= UMAX + 1; i++) tot += *Tptr(&Ls[t], s, tgt[t], i, 0) + *Tptr(&Ls[t], s, tgt[t], i, 1);
                prod_all *= tot;
                prod0 *= *Tptr(&Ls[t], s, tgt[t], 0, 0) + *Tptr(&Ls[t], s, tgt[t], 0, 1);
            }
            S1 += prod_all;
            A0 += prod0;
            S3 += prod0;
            for (int i = 1; i <= U3; i++) {
                u128 pr = 1;
                for (int t = 0; t < w && pr; t++) pr *= *Tptr(&Ls[t], (sv >> t) & 1, tgt[t], i, 1);
                S3 += pr;
            }
        }
    }
    *sqft = S1; *sqft3 = S3; *a0 = A0;
}

static void set_u3(u64 n) {
    u128 N2 = (u128)n * n - 1;
    int u = 0; u128 r = N2;
    while (r % 3 == 0) { r /= 3; u++; }
    if (u > UMAX) { fprintf(stderr, "u too large\n"); exit(2); }
    U3 = u;
    u128 x = r;
    for (int j = 0; j <= u; j++) { R3[j] = x; x *= 3; }
}

static void run_dlog(u64 n, i64 c, int w, u64 *ps, int have_eps, u64 E0, u64 E1) {
    set_u3(n);
    local_t Ls[8];
    for (int t = 0; t < w; t++) build_local(&Ls[t], n, c, ps[t], have_eps, E0, E1);
    u128 units = 1, um1 = 0;
    for (int sv = 0; sv < (1 << w); sv++) {
        if (!(__builtin_popcount(sv) & 1)) continue;
        u128 pr = 1;
        for (int t = 0; t < w; t++) pr *= Ls[t].units[(sv >> t) & 1];
        um1 += pr;
    }
    for (int t = 0; t < w; t++) units *= (u128)Ls[t].units[0] + Ls[t].units[1];
    u128 zzero = (u128)n * n - 1 - units;
    int nanch = 1;
    for (int t = 0; t < w; t++) nanch *= Ls[t].nanch;
    u128 mx1 = 0, mx3 = 0, c1min = 0, c1max = 0, c3min = 0, c3max = 0, a0max = 0, incmax = 0;
    int ncompat = 0;
    u128 mr1 = 0, mr3 = 0; int mr_seen = 0;
    int aidx[8];
    for (int code = 0; code < nanch; code++) {
        int x = code, compat = 1, ismr = have_eps;
        for (int t = 0; t < w; t++) {
            aidx[t] = x % Ls[t].nanch; x /= Ls[t].nanch;
            compat &= Ls[t].compat[aidx[t]];
            if (aidx[t] != Ls[t].mr2_idx) ismr = 0;
        }
        u128 s1, s3, a0;
        count_anchor(Ls, w, aidx, &s1, &s3, &a0);
        if (s1 > mx1) mx1 = s1;
        if (s3 > mx3) mx3 = s3;
        if (compat) {
            if (!ncompat || s1 < c1min) c1min = s1;
            if (!ncompat || s1 > c1max) c1max = s1;
            if (!ncompat || s3 < c3min) c3min = s3;
            if (!ncompat || s3 > c3max) c3max = s3;
            if (a0 > a0max) a0max = a0;
            ncompat++;
        } else if (s1 > incmax) incmax = s1;
        if (ismr) { mr1 = s1; mr3 = s3; mr_seen = 1; }
    }
    printf("%llu %lld ", n, c); print128(um1); printf(" "); print128(zzero);
    printf(" %d %d ", nanch, ncompat);
    print128(mx1); printf(" "); print128(mx3); printf(" ");
    print128(c1min); printf(" "); print128(c1max); printf(" ");
    print128(c3min); printf(" "); print128(c3max); printf(" ");
    print128(a0max); printf(" "); print128(incmax); printf(" ");
    if (mr_seen) { print128(mr1); printf(" "); print128(mr3); } else printf("- -");
    printf("\n");
    for (int t = 0; t < w; t++) free(Ls[t].T);
}

/* ------------------------------------------------------------------ brute force */
static void run_brute(u64 n, i64 c, int have_eps, u64 E0, u64 E1) {
    u64 cm = (u64)(((c % (i64)n) + (i64)n) % (i64)n);
    set_u3(n);
    u128 E = ((u128)n * n - 1) / 8;
    /* anchors: all y with y^4 = -1 */
    int cap = 4096, na = 0;
    el *anch = malloc(sizeof(el) * cap);
    el minus1 = {n - 1, 0};
    for (u64 a = 0; a < n; a++) for (u64 b = 0; b < n; b++) {
        el y = {a, b};
        el y2 = emul(y, y, cm, n), y4 = emul(y2, y2, cm, n);
        if (eeq(y4, minus1)) { if (na == cap) { cap *= 2; anch = realloc(anch, sizeof(el) * cap); } anch[na++] = y; }
    }
    /* target sets */
    el (*tg)[4] = malloc(sizeof(el[4]) * (na ? na : 1));
    int *compat = calloc(na ? na : 1, sizeof(int));
    int mr = -1;
    for (int t = 0; t < na; t++) {
        el e3 = epow(anch[t], 3, cm, n);
        tg[t][0] = anch[t]; tg[t][1] = eneg(anch[t], n); tg[t][2] = e3; tg[t][3] = eneg(e3, n);
        compat[t] = eeq(epow(anch[t], n, cm, n), econj(anch[t], n));
        if (have_eps && anch[t].a == E0 % n && anch[t].b == E1 % n) mr = t;
    }
    if (have_eps && mr < 0) { fprintf(stderr, "brute: MR2 anchor not found\n"); exit(2); }
    u128 *acc1 = calloc(na ? na : 1, sizeof(u128)), *acc3 = calloc(na ? na : 1, sizeof(u128)), *acc0 = calloc(na ? na : 1, sizeof(u128));
    u128 um1 = 0, zzero = 0;
    el one = {1 % n, 0};
    for (u64 a = 0; a < n; a++) for (u64 b = 0; b < n; b++) {
        if (!a && !b) continue;
        u64 N = (mulmod(a, a, n) + n - mulmod(cm, mulmod(b, b, n), n)) % n;
        int J = jacobi(N, n);
        if (J == 0) { zzero++; continue; }
        if (J == 1) continue;
        um1++;
        el z = {a, b};
        if (!eeq(epow(z, n, cm, n), econj(z, n))) continue;     /* step 2 */
        el wv = epow128(z, E, cm, n);
        /* SQFT3 part, independent of the anchor */
        int i = -1;
        for (int j = 0; j <= U3; j++) if (eeq(epow128(z, R3[j], cm, n), one)) { i = j; break; }
        int pass3 = 0, ifz = 0;
        if (i == 0) { pass3 = 1; ifz = 1; }
        else if (i > 0) pass3 = ephi3zero(epow128(z, R3[i - 1], cm, n), cm, n);
        for (int t = 0; t < na; t++) {
            int in = 0;
            for (int q = 0; q < 4; q++) if (eeq(wv, tg[t][q])) in = 1;
            if (!in) continue;
            if (i < 0) { fprintf(stderr, "brute: no index\n"); exit(2); }
            acc1[t]++;
            if (pass3) acc3[t]++;
            if (ifz) acc0[t]++;
        }
    }
    u128 mx1 = 0, mx3 = 0, c1min = 0, c1max = 0, c3min = 0, c3max = 0, a0max = 0, incmax = 0;
    int ncompat = 0;
    for (int t = 0; t < na; t++) {
        if (acc1[t] > mx1) mx1 = acc1[t];
        if (acc3[t] > mx3) mx3 = acc3[t];
        if (compat[t]) {
            if (!ncompat || acc1[t] < c1min) c1min = acc1[t];
            if (!ncompat || acc1[t] > c1max) c1max = acc1[t];
            if (!ncompat || acc3[t] < c3min) c3min = acc3[t];
            if (!ncompat || acc3[t] > c3max) c3max = acc3[t];
            if (acc0[t] > a0max) a0max = acc0[t];
            ncompat++;
        } else if (acc1[t] > incmax) incmax = acc1[t];
    }
    printf("%llu %lld ", n, c); print128(um1); printf(" "); print128(zzero);
    printf(" %d %d ", na, ncompat);
    print128(mx1); printf(" "); print128(mx3); printf(" ");
    print128(c1min); printf(" "); print128(c1max); printf(" ");
    print128(c3min); printf(" "); print128(c3max); printf(" ");
    print128(a0max); printf(" "); print128(incmax); printf(" ");
    if (mr >= 0) { print128(acc1[mr]); printf(" "); print128(acc3[mr]); } else printf("- -");
    printf("\n");
    free(anch); free(tg); free(compat); free(acc1); free(acc3); free(acc0);
}

int main(void) {
    char mode[16];
    u64 n; i64 c; int w;
    while (scanf("%15s %llu %lld %d", mode, &n, &c, &w) == 4) {
        u64 ps[16];
        for (int t = 0; t < w; t++) if (scanf("%llu", &ps[t]) != 1) return 1;
        i64 e0, e1;
        if (scanf("%lld %lld", &e0, &e1) != 2) return 1;
        int have = e0 >= 0;
        if (!strcmp(mode, "dlog")) run_dlog(n, c, w, ps, have, (u64)e0, (u64)e1);
        else run_brute(n, c, have, (u64)e0, (u64)e1);
        fflush(stdout);
    }
    return 0;
}
