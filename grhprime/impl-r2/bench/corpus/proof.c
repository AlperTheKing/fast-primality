/* Exact certificate arithmetic. Exit success only when the requested test holds. */
#include <gmp.h>
#include <stdbool.h>
#include <stdlib.h>
#include <string.h>

static bool root(unsigned long m) {
    if (m < 3 || !(m & 1) || m > 16384) return false;
    for (unsigned long d = 3; d <= m / d; d += 2)
        if (m % d == 0) return false;
    mpz_t q, value;
    mpz_inits(q, value, NULL);
    mpz_setbit(q, m);
    mpz_sub_ui(q, q, 1);
    mpz_set_ui(value, 4);
    for (unsigned long i = 0; i < m - 2; i++) {
        mpz_mul(value, value, value);
        mpz_sub_ui(value, value, 2);
        mpz_mod(value, value, q);
    }
    bool ok = !mpz_sgn(value);
    mpz_clears(q, value, NULL);
    return ok;
}

static bool link(char **args) {
    mpz_t n, q, a, nm1, factor, value, exponent;
    mpz_inits(n, q, a, nm1, factor, value, exponent, NULL);
    unsigned long power = strtoul(args[2], NULL, 10);
    bool ok = mpz_set_str(n, args[0], 16) == 0 && mpz_set_str(q, args[1], 16) == 0
        && mpz_set_str(a, args[3], 16) == 0 && mpz_cmp_ui(n, 2) > 0 && mpz_odd_p(n)
        && mpz_cmp_ui(q, 2) >= 0 && mpz_cmp(q, n) < 0 && power >= 1 && power <= 16384
        && mpz_cmp_ui(a, 2) >= 0 && mpz_cmp(a, n) < 0;
    if (ok) {
        mpz_pow_ui(factor, q, power);
        mpz_sub_ui(nm1, n, 1);
        mpz_mul(value, factor, factor);
        ok = mpz_cmp(value, n) > 0 && mpz_divisible_p(nm1, factor);
    }
    if (ok) {
        mpz_divexact(exponent, nm1, q);
        mpz_powm(value, a, exponent, n);
        mpz_sub_ui(factor, value, 1);
        mpz_gcd(factor, factor, n);
        mpz_powm(value, value, q, n);
        ok = !mpz_cmp_ui(value, 1) && !mpz_cmp_ui(factor, 1);
    }
    mpz_clears(n, q, a, nm1, factor, value, exponent, NULL);
    return ok;
}

static bool rejects_two(const char *hex) {
    mpz_t n, d, a, nm1;
    mpz_inits(n, d, a, nm1, NULL);
    bool ok = mpz_set_str(n, hex, 16) == 0 && mpz_fdiv_ui(n, 4) == 3;
    if (ok) {
        mpz_sub_ui(nm1, n, 1);
        mpz_fdiv_q_2exp(d, nm1, 1);
        mpz_set_ui(a, 2);
        mpz_powm(a, a, d, n);
        ok = mpz_cmp_ui(a, 1) && mpz_cmp(a, nm1);
    }
    mpz_clears(n, d, a, nm1, NULL);
    return ok;
}

int main(int argc, char **argv) {
    if (argc == 3 && !strcmp(argv[1], "root")) return !root(strtoul(argv[2], NULL, 10));
    if (argc == 6 && !strcmp(argv[1], "link")) return !link(argv + 2);
    if (argc == 3 && !strcmp(argv[1], "rejects2")) return !rejects_two(argv[2]);
    return 2;
}
