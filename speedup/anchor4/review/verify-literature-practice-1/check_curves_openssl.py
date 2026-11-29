#!/usr/bin/env python3
"""Cross-check the curve primes of std_curve.txt against `openssl ecparam -param_enc explicit`."""
import re, subprocess, sys
sys.set_int_max_str_digits(0)
want = {}
name = None
for l in open('std_curve.txt'):
    if l.startswith('#'):
        name = l[1:].strip()
    elif l.strip():
        want[name] = int(l)
def grab(curve):
    out = subprocess.run(['openssl', 'ecparam', '-name', curve, '-param_enc', 'explicit', '-text', '-noout'],
                         capture_output=True, text=True).stdout
    vals, cur = {}, None
    for line in out.splitlines():
        m = re.match(r'^([A-Za-z][A-Za-z ()]*):\s*(.*)$', line)
        if m and not line.startswith(' '):
            cur = m.group(1).strip()
            vals[cur] = ''
            continue
        s = line.strip()
        if cur and s and re.fullmatch(r'[0-9a-f:]+', s):
            vals[cur] += s.replace(':', '')
    return int(vals['Prime'], 16), int(vals['Order'], 16)
for curve, pn, on in [('prime256v1', 'P-256 field p', 'P-256 order n'), ('secp256k1', 'secp256k1 field p', 'secp256k1 order n'),
                      ('brainpoolP256r1', 'brainpoolP256r1 field p', 'brainpoolP256r1 order q'),
                      ('secp384r1', 'P-384 field p', 'P-384 order n'), ('secp521r1', 'P-521 field p', 'P-521 order n')]:
    try:
        p, o = grab(curve)
        print('%-16s prime %s  order %s' % (curve, 'MATCH' if p == want[pn] else 'MISMATCH', 'MATCH' if o == want[on] else 'MISMATCH'))
    except Exception as e:
        print(curve, 'n/a', repr(e))
