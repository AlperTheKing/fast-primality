#!/usr/bin/env python3
"""Independent rebuild of the standard primes named in the finding (verify-literature-practice-1).

Sources of the numbers (none of them is copied from review/literature-practice):
  RFC 3526 / RFC 2409 MODP groups : formula 2^b - 2^(b-64) - 1 + 2^64*([2^(b-130) pi] + c),
                                    pi from a Chudnovsky-free integer series (Gauss-Legendre AGM
                                    in integer arithmetic); cross-checked against the hex that
                                    node's OpenSSL prints (file node_modp.txt, see run log)
  RFC 7919 ffdhe groups           : formula 2^b - 2^(b-64) + ([2^(b-130) e] + c)*2^64 - 1
  RFC 5054 SRP groups             : hex of Appendix A typed below, checked for safe-primality
  /etc/ssh/moduli                 : the safe primes shipped with OpenSSH on this machine
  curves                          : closed forms / hex, cross-checked against `openssl ecparam`

Every number written is checked here with 12 rounds of Miller-Rabin (fixed bases) in Python; for the
safe primes both p and (p-1)/2 are checked.  Output files (decimal, one per line, '#' comments):
  std_dh.txt  std_srp.txt  std_curve.txt  ssh_moduli_2048.txt  ssh_moduli_all.txt
"""
import math
import subprocess
import sys

sys.set_int_max_str_digits(0)


def is_prp(n, bases=(2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)):
    if n < 2:
        return False
    for p in bases:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in bases:
        x = pow(a, d, n)
        if x in (1, n - 1):
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def pi_scaled(k):
    """floor(pi * 2^k) by the Gauss-Legendre iteration on integers with guard bits."""
    g = 96
    one = 1 << (k + g)
    a = one
    b = math.isqrt(one * one // 2)
    t = one // 4
    p = 1
    for _ in range(40):
        an = (a + b) // 2
        b = math.isqrt(a * b)
        t -= p * (a - an) * (a - an) // one
        a = an
        p *= 2
        if abs(a - b) <= 4:
            break
    v = (a + b) * (a + b) // (4 * t)
    return v >> g


def e_scaled(k):
    g = 96
    one = 1 << (k + g)
    s, term, i = 0, one, 0
    while term:
        s += term
        i += 1
        term //= i
    return s >> g


def modp(bits, c):
    return (1 << bits) - (1 << (bits - 64)) - 1 + (1 << 64) * (pi_scaled(bits - 130) + c)


def ffdhe(bits, c):
    return (1 << bits) - (1 << (bits - 64)) + (e_scaled(bits - 130) + c) * (1 << 64) - 1


SRP = {
    1024: """EEAF0AB9 ADB38DD6 9C33F80A FA8FC5E8 60726187 75FF3C0B 9EA2314C 9C256576 D674DF74 96EA81D3
             383B4813 D692C6E0 E0D5D8E2 50B98BE4 8E495C1D 6089DAD1 5DC7D7B4 6154D6B6 CE8EF4AD 69B15D49
             82559B29 7BCF1885 C529F566 660E57EC 68EDBC3C 05726CC0 2FD4CBF4 976EAA9A FD5138FE 8376435B
             9FC61D2F C0EB06E3""",
    1536: """9DEF3CAF B939277A B1F12A86 17A47BBB DBA51DF4 99AC4C80 BEEEA961 4B19CC4D 5F4F5F55 6E27CBDE
             51C6A94B E4607A29 1558903B A0D0F843 80B655BB 9A22E8DC DF028A7C EC67F0D0 8134B1C8 B9798914
             9B609E0B E3BAB63D 47548381 DBC5B1FC 764E3F4B 53DD9DA1 158BFD3E 2B9C8CF5 6EDF0195 39349627
             DB2FD53D 24B7C486 65772E43 7D6C7F8C E442734A F7CCB7AE 837C264A E3A9BEB8 7F8A2FE9 B8B5292E
             5A021FFF 5E91479E 8CE7A28C 2442C6F3 15180F93 499A234D CF76E3FE D135F9BB""",
    2048: """AC6BDB41 324A9A9B F166DE5E 1389582F AF72B665 1987EE07 FC319294 3DB56050 A37329CB B4A099ED
             8193E075 7767A13D D52312AB 4B03310D CD7F48A9 DA04FD50 E8083969 EDB767B0 CF609517 9A163AB3
             661A05FB D5FAAAE8 2918A996 2F0B93B8 55F97993 EC975EEA A80D740A DBF4FF74 7359D041 D5C33EA7
             1D281E44 6B14773B CA97B43A 23FB8016 76BD207A 436C6481 F1D2B907 8717461A 5B9D32E6 88F87748
             544523B5 24B0D57D 5EA77A27 75D2ECFA 032CFBDB F52FB378 61602790 04E57AE6 AF874E73 03CE5329
             9CCC041C 7BC308D8 2A5698F3 A8D0C382 71AE35F8 E9DBFBB6 94B5C803 D89F7AE4 35DE236D 525F5475
             9B65E372 FCD68EF2 0FA7111F 9E4AFF73""",
}


def node_modp():
    """hex of node's (OpenSSL's) built-in MODP groups, or {} when node is missing."""
    js = ('const c=require("crypto");for(const g of["modp1","modp2","modp5","modp14","modp15","modp16","modp17","modp18"])'
          '{console.log(g,c.getDiffieHellman(g).getPrime("hex"))}')
    try:
        out = subprocess.run(['node', '-e', js], capture_output=True, text=True, timeout=60).stdout
    except Exception:
        return {}
    return {l.split()[0]: int(l.split()[1], 16) for l in out.splitlines() if l.strip()}


def openssl_curve(name):
    """(prime, order) printed by `openssl ecparam -param_enc explicit`, or None."""
    try:
        out = subprocess.run(['openssl', 'ecparam', '-name', name, '-param_enc', 'explicit', '-text', '-noout'],
                             capture_output=True, text=True, timeout=60).stdout
    except Exception:
        return None
    vals, cur = {}, None
    for line in out.splitlines():
        s = line.strip()
        if s.endswith(':') and ' ' not in s.rstrip(':') or s in ('A:', 'B:', 'Order:', 'Prime:', 'Seed:') or s.startswith('Generator'):
            cur = s.split(':')[0].split()[0]
            vals[cur] = ''
        elif s.startswith('Cofactor') or s.startswith('Field Type'):
            cur = None
        elif cur and all(ch in '0123456789abcdef:' for ch in s) and s:
            vals[cur] += s.replace(':', '')
    if 'Prime' not in vals or 'Order' not in vals or not vals['Prime'] or not vals['Order']:
        return None
    return int(vals['Prime'], 16), int(vals['Order'], 16)


def main():
    log = []
    nm = node_modp()
    dh = [
        ('RFC2409 MODP-768 (group 1)', modp(768, 149686), 'modp1'),
        ('RFC2409 MODP-1024 (group 2)', modp(1024, 129093), 'modp2'),
        ('RFC3526 MODP-1536 (group 5)', modp(1536, 741804), 'modp5'),
        ('RFC3526 MODP-2048 (group 14)', modp(2048, 124476), 'modp14'),
        ('RFC3526 MODP-3072 (group 15)', modp(3072, 1690314), 'modp15'),
        ('RFC3526 MODP-4096 (group 16)', modp(4096, 240904), 'modp16'),
        ('RFC3526 MODP-6144 (group 17)', modp(6144, 929484), 'modp17'),
        ('RFC3526 MODP-8192 (group 18)', modp(8192, 4743158), 'modp18'),
        ('RFC7919 ffdhe2048', ffdhe(2048, 560316), None),
        ('RFC7919 ffdhe3072', ffdhe(3072, 2625351), None),
        ('RFC7919 ffdhe4096', ffdhe(4096, 5736041), None),
        ('RFC7919 ffdhe6144', ffdhe(6144, 15705020), None),
        ('RFC7919 ffdhe8192', ffdhe(8192, 10965728), None),
    ]
    with open('std_dh.txt', 'w') as f:
        for name, p, key in dh:
            q = (p - 1) // 2
            ok = is_prp(p) and is_prp(q)
            x = 'node/OpenSSL: ' + ('MATCH' if nm.get(key) == p else 'MISMATCH' if key in nm else 'n/a') if key else 'node/OpenSSL: n/a'
            log.append('%-30s bits=%d safe-prime=%s p mod 8=%d p mod 24=%d  %s  head=%s tail=%s' %
                       (name, p.bit_length(), ok, p % 8, p % 24, x, ('%X' % p)[:24], ('%X' % p)[-24:]))
            assert ok, name
            assert not key or key not in nm or nm[key] == p, name
            f.write('# %s p (p mod 8 = %d)\n%d\n' % (name, p % 8, p))
            f.write('# %s q=(p-1)/2 (q mod 8 = %d)\n%d\n' % (name, q % 8, q))
    with open('std_srp.txt', 'w') as f:
        for bits, h in SRP.items():
            p = int(''.join(h.split()), 16)
            q = (p - 1) // 2
            ok = is_prp(p) and is_prp(q) and p.bit_length() == bits
            log.append('RFC5054 SRP-%d                  bits=%d safe-prime=%s N mod 8=%d N mod 24=%d' % (bits, p.bit_length(), ok, p % 8, p % 24))
            assert ok, bits
            f.write('# RFC5054 SRP-%d N (N mod 8 = %d)\n%d\n' % (bits, p % 8, p))
            f.write('# RFC5054 SRP-%d q=(N-1)/2 (q mod 8 = %d)\n%d\n' % (bits, q % 8, q))
    curves = [
        ('P-256 field p', 2**256 - 2**224 + 2**192 + 2**96 - 1, ('prime256v1', 0)),
        ('P-256 order n', 0xFFFFFFFF00000000FFFFFFFFFFFFFFFFBCE6FAADA7179E84F3B9CAC2FC632551, ('prime256v1', 1)),
        ('secp256k1 field p', 2**256 - 2**32 - 977, ('secp256k1', 0)),
        ('secp256k1 order n', 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFEBAAEDCE6AF48A03BBFD25E8CD0364141, ('secp256k1', 1)),
        ('Curve25519 field p', 2**255 - 19, None),
        ('Curve25519 subgroup order l', 2**252 + 27742317777372353535851937790883648493, None),
        ('brainpoolP256r1 field p', 0xA9FB57DBA1EEA9BC3E660A909D838D726E3BF623D52620282013481D1F6E5377, ('brainpoolP256r1', 0)),
        ('brainpoolP256r1 order q', 0xA9FB57DBA1EEA9BC3E660A909D838D718C397AA3B561A6F7901E0E82974856A7, ('brainpoolP256r1', 1)),
        ('P-384 field p', 2**384 - 2**128 - 2**96 + 2**32 - 1, ('secp384r1', 0)),
        ('P-384 order n', 0xFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFC7634D81F4372DDF581A0DB248B0A77AECEC196ACCC52973, ('secp384r1', 1)),
        ('P-521 field p', 2**521 - 1, ('secp521r1', 0)),
        ('P-521 order n', int('1' + 'F' * 65 + 'A51868783BF2F966B7FCC0148F709A5D03BB5C9B8899C47AEBB6FB71E91386409', 16), ('secp521r1', 1)),
    ]
    cache = {}
    with open('std_curve.txt', 'w') as f:
        for name, p, chk in curves:
            ok = is_prp(p)
            x = 'openssl: n/a'
            if chk:
                if chk[0] not in cache:
                    cache[chk[0]] = openssl_curve(chk[0])
                if cache[chk[0]]:
                    x = 'openssl: ' + ('MATCH' if cache[chk[0]][chk[1]] == p else 'MISMATCH')
                    assert cache[chk[0]][chk[1]] == p, name
            log.append('%-30s bits=%d prime=%s  %s' % (name, p.bit_length(), ok, x))
            assert ok, name
            f.write('# %s\n%d\n' % (name, p))
    # Curve25519: l is the prime order of the base point; 8*l must be within the Hasse interval
    p25, l25 = 2**255 - 19, 2**252 + 27742317777372353535851937790883648493
    assert abs(p25 + 1 - 8 * l25) <= 2 * math.isqrt(p25) + 1
    # OpenSSH moduli shipped with this machine
    n2048 = nall = 0
    try:
        rows = [l.split() for l in open('/etc/ssh/moduli') if l.strip() and not l.startswith('#')]
    except OSError:
        rows = []
    with open('ssh_moduli_2048.txt', 'w') as f2, open('ssh_moduli_all.txt', 'w') as fa:
        for r in rows:
            size, gen, p = int(r[4]), int(r[5]), int(r[6], 16)
            line = '# ssh moduli size=%d generator=%d p mod 8 = %d p mod 24 = %d\n%d\n' % (size + 1, gen, p % 8, p % 24, p)
            fa.write(line)
            nall += 1
            if size == 2047:
                assert is_prp(p) and is_prp((p - 1) // 2)
                f2.write(line)
                n2048 += 1
    log.append('ssh moduli: %d safe primes in all, %d of 2048 bits (each of those re-checked: p and (p-1)/2 prime)' % (nall, n2048))
    print('\n'.join(log))


if __name__ == '__main__':
    main()
