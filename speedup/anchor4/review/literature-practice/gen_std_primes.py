#!/usr/bin/env python3
"""Standard primes that deployed software actually has to validate.

Writes decimal integers, one per line, with '#' comment lines:
  std_safe_primes.txt : RFC 3526 MODP groups 5, 14, 15, 16 and RFC 7919 ffdhe2048/3072/4096,
                        each as p and q = (p-1)/2 (safe primes: p - 1 = 2q has no small odd factor)
  std_curve_primes.txt: field primes and group orders of P-256, secp256k1, Curve25519, P-384, P-521

The RFC primes are rebuilt from the formulas printed in the RFCs (pi and e computed here in
integer arithmetic); the first/last 64 bits of the 2048-bit MODP prime are compared with the
hex digits printed in RFC 3526.  Pure Python 3, no third-party packages.
"""
import sys

sys.set_int_max_str_digits(0)


def arctan_inv(x, unity):
    # arctan(1/x) * unity, integer arithmetic (alternating series)
    total = term = unity // x
    x2 = x * x
    k = 1
    sign = -1
    while term:
        term //= x2
        k += 2
        total += sign * (term // k)
        sign = -sign
    return total


def pi_times_2pow(k):
    guard = 64
    unity = 1 << (k + guard)
    v = 16 * arctan_inv(5, unity) - 4 * arctan_inv(239, unity)   # Machin
    return v >> guard


def e_times_2pow(k):
    guard = 64
    unity = 1 << (k + guard)
    total = 0
    term = unity
    n = 0
    while term:
        total += term
        n += 1
        term //= n
    return total >> guard


def modp(bits, c):          # RFC 3526: 2^b - 2^(b-64) - 1 + 2^64 * ([2^(b-130) pi] + c)
    return (1 << bits) - (1 << (bits - 64)) - 1 + (1 << 64) * (pi_times_2pow(bits - 130) + c)


def ffdhe(bits, c):         # RFC 7919: 2^b - 2^(b-64) + ([2^(b-130) e] + c) * 2^64 - 1
    return (1 << bits) - (1 << (bits - 64)) + (e_times_2pow(bits - 130) + c) * (1 << 64) - 1


def main():
    out = []
    p14 = modp(2048, 124476)
    h = '%X' % p14
    assert h[:32] == 'FFFFFFFFFFFFFFFFC90FDAA22168C234', h[:32]
    assert h[-32:] == '15728E5A8AACAA68FFFFFFFFFFFFFFFF', h[-32:]
    groups = [
        ('RFC3526 MODP-1536 (group 5)', modp(1536, 741804)),
        ('RFC3526 MODP-2048 (group 14)', p14),
        ('RFC3526 MODP-3072 (group 15)', modp(3072, 1690314)),
        ('RFC3526 MODP-4096 (group 16)', modp(4096, 240904)),
        ('RFC7919 ffdhe2048', ffdhe(2048, 560316)),
        ('RFC7919 ffdhe3072', ffdhe(3072, 2625351)),
        ('RFC7919 ffdhe4096', ffdhe(4096, 5736041)),
    ]
    with open('std_safe_primes.txt', 'w') as f:
        for name, p in groups:
            f.write('# %s p\n%d\n' % (name, p))
            f.write('# %s q=(p-1)/2\n%d\n' % (name, (p - 1) // 2))
    curves = [
        ('P-256 field p', 2**256 - 2**224 + 2**192 + 2**96 - 1),
        ('P-256 order n', 0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551),
        ('secp256k1 field p', 2**256 - 2**32 - 977),
        ('secp256k1 order n', 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141),
        ('Curve25519 field p', 2**255 - 19),
        ('Curve25519 subgroup order l', 2**252 + 27742317777372353535851937790883648493),
        ('P-384 field p', 2**384 - 2**128 - 2**96 + 2**32 - 1),
        ('P-384 order n', 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFC7634D81F4372DDF581A0DB248B0A77AECEC196ACCC52973),
        ('P-521 field p', 2**521 - 1),
        ('P-521 order n', int('1' + 'F' * 65 + 'A51868783BF2F966B7FCC0148F709A5D03BB5C9B8899C47AEBB6FB71E91386409', 16)),
    ]
    with open('std_curve_primes.txt', 'w') as f:
        for name, p in curves:
            f.write('# %s\n%d\n' % (name, p))
    print('wrote std_safe_primes.txt (%d numbers), std_curve_primes.txt (%d numbers)' % (2 * len(groups), len(curves)))


if __name__ == '__main__':
    main()
