/* gen_inputs.c -- deterministic generation of the benchmark inputs for notes/library_behavior.md.
 *
 * usage: gen_inputs BITS ID [BITS ID ...]
 * prints one line per (BITS, ID):   BITS ID KIND HEX
 *
 * ID 0..5 : a probable prime with exactly BITS bits (top bit set), in a prescribed class:
 *     ID 0: n = 1 (mod 8), n = 2 or 3 (mod 5)      ID 1: n = 1 (mod 8), n = 1 or 4 (mod 5)
 *     ID 2: n = 5 (mod 8), n = 2 or 3 (mod 5)      ID 3: n = 5 (mod 8), n = 1 or 4 (mod 5)
 *     ID 4: n = 3 (mod 4), n = 2 or 3 (mod 5)      ID 5: n = 3 (mod 4), n = 1 or 4 (mod 5)
 *   The class modulo 5 is controlled because GMP's strong Lucas step takes a different code path when
 *   the Jacobi symbol (5/n) is -1 (mpn_strongfibo) than when it is +1 (mpz_lucas_mod).
 * ID 6    : a balanced semiprime p*q, p and q probable primes of BITS/2 bits with their two top bits set.
 *
 * Randomness: GMP's Mersenne Twister, seeded with  SEED_BASE + 10*BITS + ID  (one independent stream per
 * input, so every input can be regenerated alone).  Candidates are drawn afresh (uniform in the class),
 * screened by trial division by the primes below 2^16, then accepted when mpz_probab_prime_p(c, 50) > 0
 * (GMP 6.3.0: Baillie-PSW plus 26 strong tests with GMP's own fixed bases).  The outputs are probable
 * primes, not certified primes. */
#include <stdio.h>
#include <stdlib.h>
#include <gmp.h>

#define SEED_BASE 20261127000000UL
#define SIEVE_LIMIT 65536

static unsigned long chunk[4000];   /* products of consecutive odd primes, each product < 2^64 */
static int chunk_first[4001];       /* index into small[] of the first prime of each chunk */
static unsigned small[7000];
static int nsmall, nchunk;

static void build_sieve(void) {
    static char comp[SIEVE_LIMIT];
    for (unsigned i = 3; i < SIEVE_LIMIT; i += 2) {
        if (comp[i]) continue;
        small[nsmall++] = i;
        for (unsigned long j = (unsigned long)i * i; j < SIEVE_LIMIT; j += 2 * i) comp[j] = 1;
    }
    int k = 0;
    while (k < nsmall) {
        unsigned long p = 1;
        chunk_first[nchunk] = k;
        while (k < nsmall && p <= (~0UL) / small[k]) p *= small[k++];
        chunk[nchunk++] = p;
    }
    chunk_first[nchunk] = nsmall;
}

/* 1 if c has no odd prime factor below 2^16 */
static int sieve_ok(const mpz_t c) {
    for (int i = 0; i < nchunk; i++) {
        unsigned long r = mpz_fdiv_ui(c, chunk[i]);
        for (int k = chunk_first[i]; k < chunk_first[i + 1]; k++)
            if (r % small[k] == 0) return 0;
    }
    return 1;
}

static unsigned long ncand, ntests;

/* random probable prime with exactly `bits` bits.
 * mod8: 1 or 5 -> n = mod8 (mod 8); 3 -> n = 3 (mod 4); 0 -> any odd class.
 * fib: 1 -> n mod 5 in {2,3}; 0 -> n mod 5 in {1,4}; -1 -> no condition.
 * top2: also set the second highest bit. */
static void rand_prime(mpz_t c, gmp_randstate_t rs, int bits, int mod8, int fib, int top2) {
    for (;;) {
        mpz_urandomb(c, rs, bits);
        mpz_setbit(c, bits - 1);
        if (top2) mpz_setbit(c, bits - 2);
        if (mod8 == 1 || mod8 == 5) {
            mpz_clrbit(c, 0); mpz_clrbit(c, 1); mpz_clrbit(c, 2);
            mpz_add_ui(c, c, mod8);
        } else if (mod8 == 3) {
            mpz_setbit(c, 0); mpz_setbit(c, 1);
        } else {
            mpz_setbit(c, 0);
        }
        if (fib >= 0) {
            unsigned long r5 = mpz_fdiv_ui(c, 5);
            int isfib = (r5 == 2 || r5 == 3);
            if (r5 == 0 || isfib != fib) continue;
        }
        ncand++;
        if (!sieve_ok(c)) continue;
        ntests++;
        if (mpz_probab_prime_p(c, 24) == 0) continue;
        if (mpz_probab_prime_p(c, 50) > 0) return;
    }
}

int main(int argc, char **argv) {
    if (argc < 3 || (argc - 1) % 2) { fprintf(stderr, "usage: %s BITS ID [BITS ID ...]\n", argv[0]); return 2; }
    build_sieve();
    for (int a = 1; a + 1 < argc; a += 2) {
        int bits = atoi(argv[a]), id = atoi(argv[a + 1]);
        gmp_randstate_t rs;
        gmp_randinit_mt(rs);
        gmp_randseed_ui(rs, SEED_BASE + 10UL * (unsigned long)bits + (unsigned long)id);
        mpz_t n, p, q;
        mpz_inits(n, p, q, NULL);
        ncand = ntests = 0;
        if (id >= 0 && id <= 5) {
            static const int m8[3] = {1, 5, 3};
            rand_prime(n, rs, bits, m8[id / 2], (id % 2) == 0, 0);
            gmp_printf("%d %d P %Zx\n", bits, id, n);
        } else if (id == 6) {
            rand_prime(p, rs, bits / 2, 0, -1, 1);
            do rand_prime(q, rs, bits / 2, 0, -1, 1); while (mpz_cmp(p, q) == 0);
            mpz_mul(n, p, q);
            if ((int)mpz_sizeinbase(n, 2) != bits) { fprintf(stderr, "semiprime has wrong size\n"); return 1; }
            gmp_printf("%d %d S %Zx\n", bits, id, n);
            gmp_fprintf(stderr, "# %d %d factors p=%Zx q=%Zx\n", bits, id, p, q);
        } else { fprintf(stderr, "bad id\n"); return 2; }
        fprintf(stderr, "# %d %d seed=%lu candidates=%lu base2_tests=%lu\n", bits, id,
                SEED_BASE + 10UL * (unsigned long)bits + (unsigned long)id, ncand, ntests);
        fflush(stdout);
        mpz_clears(n, p, q, NULL);
        gmp_randclear(rs);
    }
    return 0;
}
