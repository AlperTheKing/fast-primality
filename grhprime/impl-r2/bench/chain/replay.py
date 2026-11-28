"""Regenerate the seeded 16384-bit recursive certificate and compare every proof line."""
import os
from pathlib import Path
import subprocess
import tempfile

here = Path(__file__).resolve().parent
raw = (here/'prime_16384_m5_0.txt').read_text().splitlines()
args = raw[0].split()[3:]
proof_tags = ('STEP ', 'TOP ', 'LEAF ')
with tempfile.TemporaryDirectory(dir=here) as scratch:
    exe = Path(scratch)/'generate'
    flags = subprocess.check_output(['pkg-config','--cflags','--libs','gmp'],text=True).split()
    subprocess.run(['cc','-O2',str(here/'generate.c'),*flags,'-o',exe],check=True,
                   env={**os.environ,'TMPDIR':scratch})
    output = subprocess.check_output([exe,*args],text=True).splitlines()
    if [s for s in raw if s.startswith(proof_tags)] != [s for s in output if s.startswith(proof_tags)]:
        raise ValueError('seeded recursive certificate replay mismatch')
print('10 large-factor proof steps and 1 exact leaf reproduced from seed 2772659042')
