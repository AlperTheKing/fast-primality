#!/usr/bin/env python3
"""Markdown tables from the timing lines of `a4v2 bench` (and of version 1's `a4 bench`).

  table.py primes  TAG   results/TAG_<bits>_k<K>.txt   -> cost of a decision on primes, in Miller-Rabin rounds
  table.py reject  TAG   results/TAG_<bits>_k<K>.txt   -> cost of rejecting a composite, in Miller-Rabin rounds
"""
import glob, os, re, statistics as st, sys

root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def load(path, verdict):
    rows = []
    for line in open(path):
        if line.startswith('#') or not line.strip():
            continue
        f = line.split()
        if len(f) < 16 or f[15] != verdict:
            continue
        rows.append(dict(a4=float(f[1]), mr1=float(f[2]), units=float(f[3]), mrk=float(f[4]), sq=float(f[5])))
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
    return "\n".join(out)


def reject(tag):
    # On a composite the Miller-Rabin call of the driver stops at its first witness, so the
    # column mr1 (that call divided by 16) is one sixteenth of a round: the unit here is 16 * mr1.
    out = ["| bits | target | composites | A4, MR rounds: mean | max | SQFT3, MR rounds: mean |", "|---:|---|---:|---:|---:|---:|"]
    for (k, bits), path in files(tag):
        rows = load(path, 'composite')
        if not rows:
            continue
        u = [r['a4'] / (16 * r['mr1']) for r in rows]
        sq = [r['sq'] / (16 * r['mr1']) for r in rows]
        out.append(f"| {bits} | $2^{{-{k}}}$ | {len(u)} | {st.mean(u):.2f} | {max(u):.2f} | {st.mean(sq):.2f} |")
    return "\n".join(out)


if __name__ == '__main__':
    print(primes(sys.argv[2]) if sys.argv[1] == 'primes' else reject(sys.argv[2]))
