"""Exercise the last admissible short width and the first mandatory wide width."""
import hashlib
import json
import math
from pathlib import Path
import subprocess

ROOT = Path(__file__).resolve().parents[1]
PRIMES = [n for n in range(2, 998) if all(n % d for d in range(2, math.isqrt(n) + 1))]

for bits, law in [(131072, "short"), (131073, "wide")]:
    # The factor 1019 is 3 mod 4, so the first quartic-power equation is
    # impossible on that factor on every negative-sign draw.
    p = 1019
    k = (1 << (bits - 1)) // p + 1
    k += (pow(p, -1, 8) - k) % 8
    while True:
        n = p * k
        if (all(n % q for q in PRIMES) and
                all(math.isqrt(v)**2 != v for v in (n, 8*n+1, 16*n+9))):
            break
        k += 8
    assert n.bit_length() == bits and n % 8 == 1
    digits = hex(n)
    answer = subprocess.check_output([ROOT/'target/release/grhprime', '--bases', 'short', digits], text=True)
    record = json.loads(answer)
    assert [record[k] for k in ('verdict', 'branch', 'rounds_run', 'bases')] == ['composite', 'Phi8', 1, law]
    print(json.dumps(dict(bits=bits, known_factor=p, hex_sha256=hashlib.sha256(digits.encode()).hexdigest(), **record)), flush=True)
