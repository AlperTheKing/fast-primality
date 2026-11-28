/* Search arithmetic progressions and verify the resulting large-factor certificates.
   All integer arithmetic uses the public GMP interface. */
#include <gmp.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static int root_prime(unsigned long m) {
    if (m < 3 || !(m & 1)) return 0;
    for (unsigned long d = 3; d <= m/d; d += 2) if (!(m % d)) return 0;
    mpz_t p, s;
    mpz_inits(p, s, NULL);
    mpz_setbit(p, m);
    mpz_sub_ui(p, p, 1);
    mpz_set_ui(s, 4);
    for (unsigned long i = 0; i < m-2; ++i) {
        mpz_mul(s, s, s);
        mpz_sub_ui(s, s, 2);
        mpz_mod(s, s, p);
    }
    int ok = !mpz_sgn(s);
    mpz_clears(p, s, NULL);
    return ok;
}

static int certificate(mpz_t n, const mpz_t q, const mpz_t factor, const mpz_t k, unsigned long witness) {
    mpz_t e, v, a;
    mpz_inits(e, v, a, NULL);
    mpz_mul(e, factor, k);
    mpz_add_ui(n, e, 1);
    mpz_mul(v, factor, factor);
    int ok = mpz_cmp(v, n) > 0;
    mpz_set_ui(a, witness);
    if (ok) {
        mpz_powm(v, a, e, n);
        ok = mpz_cmp_ui(v, 1) == 0;
    }
    if (ok) {
        mpz_divexact(e, e, q);
        mpz_powm(v, a, e, n);
        mpz_sub_ui(v, v, 1);
        mpz_gcd(v, v, n);
        ok = mpz_cmp_ui(v, 1) == 0;
    }
    mpz_clears(e, v, a, NULL);
    return ok;
}

static int search(const mpz_t q, const mpz_t factor, mpz_t k) {
    const unsigned long limit = 10000000, count = 131072;
    unsigned char *composite = calloc(limit+1, 1), *bad = calloc(count, 1);
    if (!composite || !bad) return 1;
    mpz_t n, step;
    mpz_inits(n, step, NULL);
    mpz_mul(n, factor, k);
    mpz_add_ui(n, n, 1);
    mpz_mul_ui(step, factor, 8);
    for (unsigned long p = 3; p <= limit; p+=2) {
        if (composite[p]) continue;
        if (p <= limit/p) {
            for (unsigned long j=p*p; j<=limit; j+=2*p) composite[j] = 1;
        }
        unsigned long s = mpz_fdiv_ui(step, p);
        if (!s) continue;
        /* Euclidean inverse of the nonzero step modulo the sieving prime. */
        long x=1, y=0, u=s, v=p;
        while (v) {
            long quot=u/v, t=u%v; u=v; v=t;
            t=x-quot*y; x=y; y=t;
        }
        unsigned long inv = x < 0 ? x+p : x;
        unsigned long first = ((p-mpz_fdiv_ui(n,p))*inv)%p;
        for (unsigned long j=first; j<count; j+=p) bad[j]=1;
    }
    int rc = 1;
    for (unsigned long j=0; j<count; ++j, mpz_add_ui(k,k,8)) {
        if (!bad[j] && certificate(n,q,factor,k,2)) {
            printf("%lu\n",j);
            rc = 0;
            break;
        }
    }
    free(composite);
    free(bad);
    mpz_clears(n,step,NULL);
    return rc;
}

int main(int argc, char **argv) {
    if (argc < 3) return 2;
    if (!strcmp(argv[1],"step") && argc == 5) {
        mpz_t n, q, k, derived;
        mpz_inits(n,q,k,derived,NULL);
        unsigned long a = strtoul(argv[4],NULL,10);
        int ok = !mpz_set_str(n,argv[2],16) && !mpz_set_str(q,argv[3],16)
            && mpz_cmp_ui(q,1)>0 && mpz_cmp(n,q)>0 && a>=2 && mpz_cmp_ui(n,a)>0;
        if (ok) {
            mpz_sub_ui(k,n,1);
            ok = mpz_divisible_p(k,q);
        }
        if (ok) {
            mpz_divexact(k,k,q);
            ok = certificate(derived,q,q,k,a) && !mpz_cmp(derived,n);
        }
        mpz_clears(n,q,k,derived,NULL);
        return ok ? 0 : 1;
    }
    unsigned long m = strtoul(argv[2],NULL,10);
    if (!strcmp(argv[1],"root") && argc == 3) return root_prime(m) ? 0 : 1;
    if (argc != 5) return 2;
    unsigned long power = strtoul(argv[3],NULL,10);
    mpz_t q, factor, k, n;
    mpz_inits(q, factor, k, n, NULL);
    if (m < 2 || !power || mpz_set_str(k,argv[4],16) || mpz_sgn(k) <= 0) return 2;
    mpz_setbit(q,m);
    mpz_sub_ui(q,q,1);
    mpz_pow_ui(factor,q,power);
    int rc;
    if (!strcmp(argv[1],"search")) rc = search(q,factor,k);
    else if (!strcmp(argv[1],"verify")) rc = certificate(n,q,factor,k,2) ? 0 : 1;
    else rc = 2;
    mpz_clears(q,factor,k,n,NULL);
    return rc;
}
