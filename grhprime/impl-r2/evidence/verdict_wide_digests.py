"""Independently reconstruct the three full-power inputs from their logged seeds."""
import csv
import hashlib
from pathlib import Path
import sys


def reconstruct(branch, seed, attempt):
    mask = (1 << 64) - 1
    step = 0x9e3779b97f4a7c15
    state = seed + (attempt - 1) * 2048 * step
    values = bytearray()
    for _ in range(2048):
        state = (state + step) & mask
        z = ((state ^ (state >> 30)) * 0xbf58476d1ce4e5b9) & mask
        z = ((z ^ (z >> 27)) * 0x94d049bb133111eb) & mask
        values.extend((z ^ (z >> 31)).to_bytes(8, 'little'))
    bits, residue = {'Phi8': (3, 1), 'Phi4': (3, 5), 'S7': (2, 3)}[branch]
    values[0] = (values[0] & ~((1 << bits) - 1)) | residue
    values.append(1)
    assert int.from_bytes(values, 'little').bit_length() == 131073
    return values


if __name__ == '__main__':
    raw = Path(__file__).with_name('verdict-wide-branches.txt').read_text()
    assert 'test result: ok.' in raw
    rows = []
    for line in raw.splitlines():
        if line.startswith('result,') and line.endswith(',full_power=true'):
            _, branch, *fields = line.split(',')
            data = dict(field.split('=', 1) for field in fields)
            value = reconstruct(branch, int(data['seed'], 16), int(data['attempt']))
            rows.append([branch, data['seed'], data['attempt'], len(value), hashlib.sha256(value).hexdigest()])
    assert sorted(row[0] for row in rows) == ['Phi4', 'Phi8', 'S7']
    out = csv.writer(sys.stdout, lineterminator='\n')
    out.writerow(['class', 'input_seed', 'attempt', 'unsigned_le_bytes', 'sha256'])
    out.writerows(sorted(rows))
