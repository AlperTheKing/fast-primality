#!/usr/bin/env python3
"""Markdown table of the timing panels: results/random_<bits>_k<K>.txt -> stdout.

With --write the table replaces the block between RESULTS-BEGIN and RESULTS-END in
README.md.
"""
import glob, os, re, statistics as st, sys

here = os.path.dirname(os.path.abspath(__file__))
root = os.path.dirname(here)


def load(path):
    rows = []
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        if len(f) != 16 or f[15] != 'probable-prime':
            continue
        rows.append(dict(a4=float(f[1]), mr1=float(f[2]), units=float(f[3]), mrk=float(f[4]), sq=float(f[5]),
                         ring=int(f[9]), scalar=int(f[10])))
    return rows


def main():
    out = ["| bits | target | primes | A4, MR rounds: mean | median | 90th percentile | max | SQFT3, MR rounds | MR / A4 | SQFT3 / A4 |",
           "|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    prefix = next((a for a in sys.argv[1:] if not a.startswith('--')), 'holdout')
    files = glob.glob(os.path.join(root, 'results', prefix + '_*_k*.txt'))
    key = lambda p: (int(re.search(r'_k(\d+)', p)[1]), int(re.search(r'_(\d+)_k', p)[1]))
    for path in sorted(files, key=key):
        k, bits = key(path)
        rows = load(path)
        if not rows:
            continue
        u = sorted(r['units'] for r in rows)
        n = len(u)
        ta, tm, tq = (sum(r[x] for r in rows) for x in ('a4', 'mrk', 'sq'))
        squ = st.mean(r['sq'] / r['mr1'] for r in rows)
        out.append(f"| {bits} | $2^{{-{k}}}$ | {n} | {st.mean(u):.2f} | {u[n // 2]:.2f} | {u[(9 * n) // 10]:.2f} | {u[-1]:.1f} | "
                   f"{squ:.1f} | {tm / ta:.1f} | {tq / ta:.1f} |")
    out.append("")
    out.append("MR / A4 compares with 64 Miller–Rabin rounds at $2^{-128}$ and 128 rounds at $2^{-256}$; SQFT3 runs 8 and 15 rounds. "
               "The most expensive inputs are those with few small prime factors in $n^2-1$: A4 either hands them to SQFT3 or finishes them with many scalar rounds.")
    text = "\n".join(out)
    if '--write' in sys.argv:
        p = os.path.join(root, 'README.md')
        s = open(p).read()
        a, b = s.index('<!-- RESULTS-BEGIN -->'), s.index('<!-- RESULTS-END -->')
        s = s[:a] + '<!-- RESULTS-BEGIN -->\n' + text + '\n' + s[b:]
        open(p, 'w').write(s)
    print(text)


if __name__ == '__main__':
    main()
