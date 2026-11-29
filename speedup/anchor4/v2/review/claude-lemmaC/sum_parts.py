#!/usr/bin/env python3
"""Sum the '# name value' counter lines of several zn_lifted outputs; list X lines and the '#!' lines."""
import sys
tot = {}
order = []
xs = []
notes = []
for f in sys.argv[1:]:
    for line in open(f):
        if line.startswith('#!'):
            notes.append(f.split('/')[-1] + ': ' + line[2:].strip())
        elif line.startswith('# '):
            _, k, v = line.split()
            if k not in tot:
                order.append(k)
            tot[k] = tot.get(k, 0) + int(v)
        elif line.startswith('X '):
            xs.append(line.strip())
for k in sorted(order):
    print('%-32s %d' % (k, tot[k]))
print('X lines: %d' % len(xs))
for x in xs[:40]:
    print('  ' + x)
for s in notes:
    print(s)
