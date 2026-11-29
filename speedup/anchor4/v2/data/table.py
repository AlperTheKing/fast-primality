#!/usr/bin/env python3
"""Markdown tables from the timing lines of `a4v2 bench` (and of version 1's `a4 bench`).

  table.py primes  TAG   results/TAG_<bits>_k<K>.txt   -> cost of a decision on primes, in Miller-Rabin rounds
  table.py reject  TAG   results/TAG_<bits>_k<K>.txt   -> measured decision time, in milliseconds
"""
import glob, os, re, statistics as st, sys

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load(path, verdict):
    rows = []
    measured_mr = False
    for line in open(path):
        if line.startswith('# MR timing: separate one-round and full-target decisions, both measured'):
            measured_mr = True
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        if len(f) < 16 or f[15] != verdict:
            continue
        rows.append(dict(a4=float(f[1]), mr1=float(f[2]), units=float(f[3]), mrk=float(f[4]), sq=float(f[5]),
                         measured_mr=measured_mr))
    return rows


def files(tag):
    fs = glob.glob(os.path.join(root, 'results', tag + '_*_k*.txt'))
    key = lambda p: (int(re.search(r'_k(\d+)', p)[1]), int(re.search(r'_(\d+)_k', p)[1]))
    return [(key(p), p) for p in sorted(fs, key=key)]


def primes(tag):
    out = ["| bits | target | primes | A4, MR rounds: mean | median | 90th percentile | max | SQFT3, MR rounds | MR / A4 | SQFT3 / A4 |",
           "|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|"]
    for (k, bits), path in files(tag):
        rows = load(path, 'probable-prime')
        if not rows:
            continue
        u = sorted(r['units'] for r in rows)
        n = len(u)
        ta, tm, tq = (sum(r[x] for r in rows) for x in ('a4', 'mrk', 'sq'))
        squ = st.mean(r['sq'] / r['mr1'] for r in rows)
        out.append(f"| {bits} | $2^{{-{k}}}$ | {n} | {st.mean(u):.2f} | {u[n // 2]:.2f} | {u[(9 * n) // 10]:.2f} | {u[-1]:.1f} | "
                   f"{squ:.1f} | {tm / ta:.1f} | {tq / ta:.1f} |")
    out.append("\nThe MR target time is measured in logs with the new MR timing header and projected from a 16-round batch in earlier logs.")
    return "\n".join(out)


def reject(tag):
    out = ["| bits | target | composites | A4 ms, mean | SQFT3 ms, mean | SQFT3 / A4 | measured 1-round MR ms, mean | measured full-target MR ms, mean |",
           "|---:|---|---:|---:|---:|---:|---:|---:|"]
    for (k, bits), path in files(tag):
        rows = load(path, 'composite')
        if not rows:
            continue
        a4 = st.mean(r['a4'] for r in rows)
        sq = st.mean(r['sq'] for r in rows)
        ratio = f'{sq / a4:.3f}' if a4 > 0 else '—'
        mr1 = mrk = '—'
        if all(r['measured_mr'] for r in rows):
            mr1 = f"{st.mean(r['mr1'] for r in rows):.4f}"
            mrk = f"{st.mean(r['mrk'] for r in rows):.4f}"
        out.append(f"| {bits} | $2^{{-{k}}}$ | {len(rows)} | {a4:.4f} | {sq:.4f} | {ratio} | {mr1} | {mrk} |")
    return "\n".join(out)


if __name__ == '__main__':
    print(primes(sys.argv[2]) if sys.argv[1] == 'primes' else reject(sys.argv[2]))
