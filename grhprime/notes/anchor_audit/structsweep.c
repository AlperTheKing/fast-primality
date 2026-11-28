/* structsweep.c - exact acceptance statistics of the strong test and of the
 * anchored tests Phi_{2^k} from the GROUP STRUCTURE of (Z/N)^*, i.e. from the
 * factorisation N = prod p_i^e_i and the isomorphism
 *     (Z/N)^*  =  prod_i Z/n_i   (additive),   n_i = p_i^(e_i-1) (p_i - 1),
 * a <-> (k_i) with a = g_i^k_i mod p_i^e_i, g_i a primitive root.  Under it
 *     a^E        <->  (E k_i mod n_i),        -1 <-> (n_i/2),
 *     (a/p_i)    =    (-1)^k_i,               (a/N) = prod_i (-1)^(e_i k_i).
 * Everything is obtained by counting solutions of linear congruences
 * E k = c (mod n) (with the parity of k tracked for the Jacobi symbol); the
 * closed formulas of the notes (Monier's formula, A = 2^(1-r)/D, ...) are NOT
 * used for the counts, only compared against them afterwards.
 *
 * usage: structsweep dump LO HI     per-N lines in exactly the format of brute.c
 *        structsweep sum  LO HI     records for the interesting N and summary
 *
 * 'sum' output (stdout):
 *   R N cls r fac spf sq tri q16 carm s phi L M F c2 c3 P
 *       for every odd composite N whose applicable procedure (S7 if N = 3 mod 4,
 *       Phi4 if N = 5 mod 8, Phi8 if N = 1 mod 8) accepts with probability
 *       P >= 1e-7 under uniform bases, and for every Carmichael number;
 *       c2, c3 = size of the later-round accepting set at level 2, 3.
 *   T proc Tdiv lvl eligible num den Nfirst nbest
 *       maximum acceptance statistic over the N that survive: trial division
 *       by the primes <= Tdiv, the square screen (always), the 8N+1 screen
 *       (lvl >= 1), the 16N+9 screen for N = 1 mod 8 (lvl = 2).
 *       S7: num/den = max liar density L/phi (per round);
 *       Phi4/Phi8: num/den = max of the full acceptance probability.
 *   C name value      counters of consistency checks (failures must be 0)
 */
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>

typedef uint64_t u64;
typedef unsigned __int128 u128;
#define MAXF 12
#define KCAP 10
#define KSUM 6
#define SEG (1u << 16)

typedef struct { int r; u64 p[MAXF]; int e[MAXF]; u64 n[MAXF]; } fact_t;
typedef struct {
    u64 N; int s; u64 phi, L, M, F, Fp;
    int nk; int k[KCAP + 1];
    u64 nanch[KCAP + 1], W[KCAP + 1], cmin[KCAP + 1], cmax[KCAP + 1];
    u128 S2[KCAP + 1], S3[KCAP + 1], S4[KCAP + 1];
    int skipped;
} stat_t;

static void pr128(u128 x) {
    char buf[48]; int i = 47; buf[i] = 0;
    if (!x) buf[--i] = '0';
    while (x) { buf[--i] = (char)('0' + (int)(x % 10)); x /= 10; }
    fputs(buf + i, stdout);
}
static u64 gcd64(u64 a, u64 b) { while (b) { u64 t = a % b; a = b; b = t; } return a; }

/* number of k in Z/n with E k = c (mod n), split by the parity of k (n even).
 * Solvable iff g = gcd(E, n) divides c; then the solutions are one class mod n/g.
 * If n/g is even all solutions have the parity of c/g (E/g is odd then);
 * if n/g is odd, g is even and the g solutions alternate in parity. */
static void sol(u64 E, u64 c, u64 n, u64 *ev, u64 *od) {
    u64 g = gcd64(E % n, n);
    if (c % g) { *ev = *od = 0; return; }
    if ((n / g) & 1) { *ev = *od = g / 2; }
    else if ((c / g) & 1) { *ev = 0; *od = g; }
    else { *ev = g; *od = 0; }
}

/* #{a : E k_i = c_i (mod n_i) for all i}, split by the Jacobi symbol of a */
static void count_jac(const fact_t *f, u64 E, const u64 *c, u64 *plus, u64 *minus) {
    u64 P = 1, Q = 0;
    for (int i = 0; i < f->r; i++) {
        u64 ev, od;
        sol(E, c[i], f->n[i], &ev, &od);
        if (f->e[i] & 1) { u64 np = P * ev + Q * od, nq = P * od + Q * ev; P = np; Q = nq; }
        else { P *= ev + od; Q *= ev + od; }
    }
    *plus = P; *minus = Q;
}

static void analyse(const fact_t *f, u64 N, int kcap, stat_t *st) {
    int r = f->r;
    u64 c[MAXF], half[MAXF], zero[MAXF], pl, mi;
    memset(st, 0, sizeof *st);
    st->N = N;
    int s = __builtin_ctzll(N - 1);
    u64 d = (N - 1) >> s;
    st->s = s;
    st->phi = 1;
    for (int i = 0; i < r; i++) { st->phi *= f->n[i]; half[i] = f->n[i] / 2; zero[i] = 0; }
    count_jac(f, 0, zero, &pl, &mi);            /* all units */
    st->M = mi;
    count_jac(f, d, zero, &pl, &mi);            /* a^d = 1 */
    st->L = pl + mi;
    for (int j = 0; j < s; j++) {               /* a^(2^j d) = -1 */
        count_jac(f, d << j, half, &pl, &mi);
        st->L += pl + mi;
        if (j == s - 1) { st->F = mi; st->Fp = pl; }
    }
    if (st->F == 0 || s < 2) return;
    for (int k = (s < kcap ? s : kcap); k >= 2; k--) {
        u64 E = (N - 1) >> k;
        /* local anchors: kappa in Z/n_i, in the image of k -> E k, with 2^(k-1) kappa = n_i/2 */
        static u64 R[MAXF][1 << (KCAP - 1)];
        int nR[MAXF];
        double total = 1;
        for (int i = 0; i < r; i++) {
            nR[i] = 0;
            u64 n = f->n[i], g = gcd64(E % n, n);
            if (n % ((u64)1 << k) == 0)
                for (u64 jj = 0; jj < ((u64)1 << (k - 1)); jj++) {
                    u64 kap = (n >> k) * (2 * jj + 1);
                    if (kap % g == 0) R[i][nR[i]++] = kap;
                }
            total *= nR[i];
        }
        if (total > (double)(1 << 22)) { st->skipped++; continue; }
        int idx[MAXF]; memset(idx, 0, sizeof idx);
        u64 nanch = 0, W = 0, cmin = ~0ull, cmax = 0;
        u128 S2 = 0, S3 = 0, S4 = 0;
        int done = (total == 0);
        while (!done) {
            for (int i = 0; i < r; i++) c[i] = R[i][idx[i]];
            count_jac(f, E, c, &pl, &mi);
            u64 wt = mi;
            if (wt > 0) {
                u64 cc = 0;
                for (u64 q = 1; q < ((u64)1 << k); q += 2) {
                    u64 cq[MAXF];
                    for (int i = 0; i < r; i++) cq[i] = (u64)((u128)q * c[i] % f->n[i]);
                    count_jac(f, E, cq, &pl, &mi);
                    cc += mi;
                }
                nanch++; W += wt;
                if (cc < cmin) cmin = cc;
                if (cc > cmax) cmax = cc;
                S2 += (u128)wt * cc; S3 += (u128)wt * cc * cc; S4 += (u128)wt * cc * cc * cc;
            }
            int i = 0;
            while (i < r && ++idx[i] == nR[i]) { idx[i] = 0; i++; }
            if (i == r) done = 1;
        }
        if (nanch == 0) { cmin = 0; }
        int q = st->nk++;
        st->k[q] = k; st->nanch[q] = nanch; st->W[q] = W; st->cmin[q] = cmin; st->cmax[q] = cmax;
        st->S2[q] = S2; st->S3[q] = S3; st->S4[q] = S4;
    }
}

static int is_square(u64 x) {
    u64 r = (u64)sqrtl((long double)x);
    while (r * r > x) r--;
    while ((r + 1) * (r + 1) <= x) r++;
    return r * r == x;
}

/* ---- summary bookkeeping ---- */
typedef struct { u64 elig; u128 num, den; u64 Nfirst, nbest; } top_t;
static top_t top[3][4][3];
static const u64 TDIV[4] = {1, 3, 97, 997};
static u64 chk_total, chk_fail_monier, chk_fail_index, chk_fail_A, chk_fail_C, chk_fail_const,
           chk_fail_Fp, chk_fail_nanch, chk_fail_W, chk_fail_M, n_skipped, n_comp, n_square, n_carm,
           chk_levels;

static void top_update(top_t *t, u128 num, u128 den, u64 N) {
    t->elig++;
    /* compare num/den with t->num/t->den (den > 0) */
    if (t->den == 0) { t->num = num; t->den = den; t->Nfirst = N; t->nbest = 1; return; }
    u128 a = num * t->den, b = t->num * den;
    if (a > b) { t->num = num; t->den = den; t->Nfirst = N; t->nbest = 1; }
    else if (a == b) t->nbest++;
}

static void summarise(const fact_t *f, const stat_t *st) {
    u64 N = st->N;
    int r = f->r, s = st->s;
    u64 d = (N - 1) >> s;
    n_comp++;
    int sq = is_square(N), tri = is_square(8 * N + 1), q16 = is_square(16 * N + 9);
    int carm = 1, sqfree = 1;
    u64 spf = f->p[0];
    for (int i = 0; i < r; i++) {
        if (f->p[i] < spf) spf = f->p[i];
        if (f->e[i] > 1) sqfree = 0;
        if ((N - 1) % (f->p[i] - 1)) carm = 0;
    }
    carm = carm && sqfree;
    if (carm) n_carm++;
    if (sq) n_square++;
    n_skipped += (u64)st->skipped;

    /* closed formulas, for comparison only */
    int t[MAXF], tmin = 64, all_ge_s = 1;
    u64 u[MAXF], g[MAXF], prodg = 1;
    for (int i = 0; i < r; i++) {
        t[i] = __builtin_ctzll(f->p[i] - 1);
        u[i] = (f->p[i] - 1) >> t[i];
        g[i] = gcd64(d, u[i]);
        prodg *= g[i];
        if (t[i] < tmin) tmin = t[i];
        if (t[i] < s) all_ge_s = 0;
    }
    chk_total++;
    /* Monier: L = (1 + (2^(r t) - 1)/(2^r - 1)) prod gcd(d, u_i) */
    u64 monier = (1 + ((((u64)1) << (r * tmin)) - 1) / ((((u64)1) << r) - 1)) * prodg;
    if (monier != st->L) chk_fail_monier++;
    /* index of H = {a : a^(2^(t-1) d) = +-1} */
    u128 idx = (u128)1 << (r - 1);
    for (int i = 0; i < r; i++) {
        idx *= (u128)1 << (t[i] - tmin);
        for (int j = 1; j < f->e[i]; j++) idx *= f->p[i];
        idx *= u[i] / g[i];
    }
    if ((u128)st->L * idx > st->phi) chk_fail_index++;
    if ((N & 3) == 3 && (u128)st->L * idx != st->phi) chk_fail_index++;
    if (idx < 4 && N != 9) chk_fail_index++;
    if (st->Fp != 0) chk_fail_Fp++;
    if (sq ? st->M != 0 : 2 * st->M != st->phi) chk_fail_M++;
    u128 D = 0;
    if (all_ge_s) {
        D = 1;
        for (int i = 0; i < r; i++) {
            D *= (u128)1 << (t[i] - s);
            for (int j = 1; j < f->e[i]; j++) D *= f->p[i];
            D *= u[i] / g[i];
        }
    }
    if (!sq) {
        if (all_ge_s) { if ((u128)st->F * ((u128)1 << (r - 1)) * D != st->M) chk_fail_A++; }
        else if (st->F != 0) chk_fail_A++;
    }
    u64 c2 = 0, c3 = 0;
    for (int q = 0; q < st->nk; q++) {
        int k = st->k[q];
        chk_levels++;
        if (st->cmin[q] != st->cmax[q]) chk_fail_const++;
        if ((u128)st->cmax[q] * ((u128)1 << (k * (r - 1))) * D != st->M) chk_fail_C++;
        if (st->nanch[q] != ((u64)1 << ((k - 1) * r))) chk_fail_nanch++;
        if (st->W[q] != st->F) chk_fail_W++;
        if (k == 2) c2 = st->cmax[q];
        if (k == 3) c3 = st->cmax[q];
    }

    /* acceptance probability of the applicable procedure */
    int proc = (N & 3) == 3 ? 0 : ((N & 7) == 5 ? 1 : 2);
    u128 num = 0, den = 1;
    double P = 0;
    if (proc == 0) { num = st->L; den = st->phi; P = pow((double)st->L / (double)st->phi, 7); }
    else if (!sq && st->F > 0) {
        u64 c = proc == 1 ? c2 : c3;
        int m = proc == 1 ? 4 : 3;
        if (c == 0 || st->M % st->F || st->M % c) { chk_fail_C++; c = st->M; }
        u64 X = st->M / st->F, Y = st->M / c;      /* P = F c^(m-1) / M^m = 1 / (X Y^(m-1)) */
        num = 1; den = X;
        for (int j = 1; j < m; j++) den *= Y;
        P = 1.0 / (double)den;
    }
    if (!sq) {
        for (int ti = 0; ti < 4; ti++) {
            if (ti > 0 && spf <= TDIV[ti]) continue;
            for (int lvl = 0; lvl < 3; lvl++) {
                if (lvl >= 1 && tri) continue;
                if (lvl >= 2 && (N & 7) == 1 && q16) continue;
                top_update(&top[proc][ti][lvl], num, den, N);
            }
        }
    }
    if (P >= 1e-7 || carm) {
        printf("R %llu %d %d ", (unsigned long long)N, (int)(N & 7), r);
        for (int i = 0; i < r; i++) {
            if (i) putchar('.');
            printf("%llu", (unsigned long long)f->p[i]);
            if (f->e[i] > 1) printf("^%d", f->e[i]);
        }
        printf(" %llu %d %d %d %d %d %llu %llu %llu %llu %llu %llu %.6e\n", (unsigned long long)spf,
               sq, tri, q16, carm, s, (unsigned long long)st->phi, (unsigned long long)st->L,
               (unsigned long long)st->M, (unsigned long long)st->F, (unsigned long long)c2,
               (unsigned long long)c3, P);
    }
}

static void dump(const stat_t *st) {
    printf("%llu %d %llu %llu %llu %llu %llu", (unsigned long long)st->N, st->s,
           (unsigned long long)st->phi, (unsigned long long)st->L, (unsigned long long)st->M,
           (unsigned long long)st->F, (unsigned long long)st->Fp);
    for (int q = 0; q < st->nk; q++) {
        printf(" | %d %llu %llu %llu %llu ", st->k[q], (unsigned long long)st->nanch[q],
               (unsigned long long)st->W[q], (unsigned long long)st->cmin[q],
               (unsigned long long)st->cmax[q]);
        pr128(st->S2[q]); putchar(' '); pr128(st->S3[q]); putchar(' '); pr128(st->S4[q]);
    }
    putchar('\n');
}

static u64 rem_[SEG];
static fact_t fa[SEG];

int main(int argc, char **argv) {
    if (argc != 4) { fprintf(stderr, "usage: structsweep dump|sum LO HI\n"); return 2; }
    int mode_dump = !strcmp(argv[1], "dump");
    u64 LO = strtoull(argv[2], 0, 10), HI = strtoull(argv[3], 0, 10);
    /* odd primes up to sqrt(HI) */
    u64 lim = (u64)sqrt((double)HI) + 2;
    char *comp = calloc(lim + 1, 1);
    u64 *primes = malloc(sizeof(u64) * (lim / 2 + 10));
    size_t np = 0;
    for (u64 i = 3; i <= lim; i += 2) {
        if (comp[i]) continue;
        primes[np++] = i;
        for (u64 j = i * i; j <= lim; j += 2 * i) comp[j] = 1;
    }
    stat_t st;
    for (u64 base = LO | 1; base < HI; base += 2 * (u64)SEG) {
        u64 cnt = SEG;
        if (base + 2 * cnt > HI + 1) cnt = (HI - base + 1) / 2;
        for (u64 i = 0; i < cnt; i++) { rem_[i] = base + 2 * i; fa[i].r = 0; }
        u64 last = base + 2 * (cnt - 1);
        for (size_t pi = 0; pi < np; pi++) {
            u64 p = primes[pi];
            if (p * p > last) break;
            u64 i0 = ((p - base % p) % p) * ((p + 1) / 2) % p;   /* base + 2 i0 = 0 mod p */
            for (u64 i = i0; i < cnt; i += p) {
                int e = 0;
                while (rem_[i] % p == 0) { rem_[i] /= p; e++; }
                fact_t *f = &fa[i];
                u64 n = p - 1;
                for (int j = 1; j < e; j++) n *= p;
                f->p[f->r] = p; f->e[f->r] = e; f->n[f->r] = n; f->r++;
            }
        }
        for (u64 i = 0; i < cnt; i++) {
            u64 N = base + 2 * i;
            fact_t *f = &fa[i];
            if (rem_[i] > 1) { f->p[f->r] = rem_[i]; f->e[f->r] = 1; f->n[f->r] = rem_[i] - 1; f->r++; }
            if (N < 9 || (f->r == 1 && f->e[0] == 1)) continue;     /* odd composites only */
            analyse(f, N, mode_dump ? KCAP : KSUM, &st);
            if (mode_dump) dump(&st); else summarise(f, &st);
        }
    }
    if (!mode_dump) {
        static const char *pn[3] = {"S7", "Phi4", "Phi8"};
        for (int pr = 0; pr < 3; pr++)
            for (int ti = 0; ti < 4; ti++)
                for (int lvl = 0; lvl < 3; lvl++) {
                    top_t *t = &top[pr][ti][lvl];
                    printf("T %s %llu %d %llu ", pn[pr], (unsigned long long)TDIV[ti], lvl,
                           (unsigned long long)t->elig);
                    pr128(t->num); putchar(' '); pr128(t->den);
                    printf(" %llu %llu\n", (unsigned long long)t->Nfirst, (unsigned long long)t->nbest);
                }
        printf("C composites %llu\nC squares %llu\nC carmichael %llu\nC levels_checked %llu\n"
               "C levels_skipped %llu\nC fail_monier %llu\nC fail_index %llu\nC fail_A %llu\n"
               "C fail_C %llu\nC fail_const %llu\nC fail_Fp %llu\nC fail_nanch %llu\nC fail_W %llu\n"
               "C fail_M %llu\n",
               (unsigned long long)n_comp, (unsigned long long)n_square, (unsigned long long)n_carm,
               (unsigned long long)chk_levels, (unsigned long long)n_skipped,
               (unsigned long long)chk_fail_monier, (unsigned long long)chk_fail_index,
               (unsigned long long)chk_fail_A, (unsigned long long)chk_fail_C,
               (unsigned long long)chk_fail_const, (unsigned long long)chk_fail_Fp,
               (unsigned long long)chk_fail_nanch, (unsigned long long)chk_fail_W,
               (unsigned long long)chk_fail_M);
    }
    return 0;
}
