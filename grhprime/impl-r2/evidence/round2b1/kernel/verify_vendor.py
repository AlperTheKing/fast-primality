"""Verify every copied crate file, and its byte identity with the source tree."""
import csv
import hashlib
from pathlib import Path
here = Path(__file__).resolve().parent
root = here.parents[2]
original = root.parent / 'neon-kernel-r2'
copy = root / 'vendor/neon-kernel-r2'
rows = list(csv.DictReader((here / 'vendor-sha256.csv').open()))
files = {r['relative_path'] for r in rows}
assert files == {str(p.relative_to(copy)) for p in copy.rglob('*') if p.is_file()}
for row in rows:
    path = row['relative_path']
    a,b = [hashlib.sha256((folder / path).read_bytes()).hexdigest() for folder in (original,copy)]
    assert row['original_sha256'] == a == b == row['vendored_sha256'], path
print(len(rows), 'crate files byte-identical')
