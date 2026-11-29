#!/usr/bin/env python3
"""Reviewer's independent recomputation of the statistics of `a4 bench` result files.

Usage (from speedup/anchor4):  python3 review/bench-integrity/recompute.py [BITS ...]
Reads results/random_<bits>_k<k>.txt, data/random_<bits>.txt and the plan files produced
by the reviewer's own binary (review/bench-integrity/plans_<bits>_k<k>.txt, `a4 -k K -v`).
Nothing here runs target/a4.
"""
import math, os, random, re, statistics as st, sys

sys.set_int_max_str_digits(0)
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))


def parse_results(path):
    rows = []
    header = None
    for line in open(path):
        if line.startswith('#'):
            header = line.strip()
            continue
        if not line.strip():
            continue
        f = line.split()
        rows.append(dict(bits=int(f[0]), a4=float(f[1]), mr1=float(f[2]), units=float(f[3]), mrk=float(f[4]),
                         sq=float(f[5]), sq_over=float(f[6]), mr_over=float(f[7]), exp=int(f[8]), ring=int(f[9]),
                         scalar=int(f[10]), ns=int(f[11]), nt=int(f[12]), dm=f[13], dp=f[14], verdict=' '.join(f[15:])))
    return header, rows


def parse_plans(path):
    out = []
    for line in open(path):
        d = dict(verdict=line.split()[0])
        m = re.search(r'error<=2\^-(\d+)', line)
        d['exp'] = int(m.group(1)) if m else None
        for key, val in re.findall(r'(\w+)=(\S+)', line):
            d[key] = val
        out.append(d)
    return out


def pct(sorted_vals, p):
    """linear-interpolation percentile (numpy default)"""
    n = len(sorted_vals)
    x = p / 100 * (n - 1)
    lo = int(math.floor(x))
    hi = min(lo + 1, n - 1)
    return sorted_vals[lo] + (x - lo) * (sorted_vals[hi] - sorted_vals[lo])


def boot_ci(vals, fn, reps=4000, seed=1):
    rnd = random.Random(seed)
    n = len(vals)
    out = sorted(fn([vals[rnd.randrange(n)] for _ in range(n)]) for _ in range(reps))
    return out[int(0.025 * reps)], out[int(0.975 * reps)]


def main():
    sizes = [int(a) for a in sys.argv[1:]] or [512, 1024, 2048, 4096, 8192]
    for k in (128, 256):
        for bits in sizes:
            path = os.path.join(ROOT, 'results', f'random_{bits}_k{k}.txt')
            if not os.path.exists(path):
                continue
            header, rows = parse_results(path)
            nums = [l.strip() for l in open(os.path.join(ROOT, 'data', f'random_{bits}.txt')) if l.strip()]
            plan_path = os.path.join(HERE, f'plans_{bits}_k{k}.txt')
            plans = parse_plans(plan_path) if os.path.exists(plan_path) else None
            n = len(rows)
            print(f'=== results/random_{bits}_k{k}.txt   rows={n} inputs={len(nums)}')
            print(f'    header: {header}')
            bad = [r for r in rows if r['verdict'] != 'probable-prime']
            print(f'    rows with a verdict other than probable-prime: {len(bad)}')
            half = (k + 1) // 2
            # (A) the summarizer's quantity: the printed 2-decimal ratio
            uA = sorted(r['units'] for r in rows)
            # (B) recomputed from the two printed times
            uB = sorted(r['a4'] / r['mr1'] for r in rows)
            # (C) with one MR unit per file (median of the per-input MR times)
            mr_med = st.median(r['mr1'] for r in rows)
            uC = sorted(r['a4'] / mr_med for r in rows)
            for name, u in (('printed a4/mr1', uA), ('a4_ms/mr1_ms', uB), ('a4_ms/median(mr1_ms)', uC)):
                mean = st.mean(u)
                sd = st.stdev(u)
                lo, hi = boot_ci(u, st.mean)
                print(f'    A4 in MR rounds [{name}]: mean {mean:.2f} (sd {sd:.2f}, se {sd / math.sqrt(n):.2f}, '
                      f'boot95 {lo:.2f}..{hi:.2f})  median {st.median(u):.2f}  p10 {pct(u, 10):.2f}  p90 {pct(u, 90):.2f}  '
                      f'min {u[0]:.2f}  max {u[-1]:.2f}')
            print(f'    summarizer index convention: median u[n//2]={uA[n // 2]:.2f}  p10 u[n//10]={uA[n // 10]:.2f}  '
                  f'p90 u[9n//10]={uA[(9 * n) // 10]:.2f}')
            tot_a4 = sum(r['a4'] for r in rows)
            tot_mr1 = sum(r['mr1'] for r in rows)
            tot_mrk = sum(r['mrk'] for r in rows)
            tot_sq = sum(r['sq'] for r in rows)
            print(f'    totals (ms): A4 {tot_a4:.3f}  MR x1 {tot_mr1:.3f}  MR x{half} {tot_mrk:.3f} (recomputed {tot_mr1 * half:.3f})  '
                  f'SQFT3 {tot_sq:.3f}')
            print(f'    ratio of totals: MR{half}/A4 = {tot_mrk / tot_a4:.2f}   SQFT3/A4 = {tot_sq / tot_a4:.2f}   '
                  f'A4/MR1 = {tot_a4 / tot_mr1:.2f}   SQFT3/MR1 = {tot_sq / tot_mr1:.2f}')
            sq_units = [r['sq'] / r['mr1'] for r in rows]
            print(f'    SQFT3 in MR rounds: mean {st.mean(sq_units):.2f}  median {st.median(sq_units):.2f}  '
                  f'min {min(sq_units):.2f} max {max(sq_units):.2f}')
            slower_printed = sum(1 for r in rows if r['sq_over'] < 1)
            slower_exact = sum(1 for r in rows if r['sq'] < r['a4'])
            within5 = sum(1 for r in rows if r['sq'] < 1.05 * r['a4'])
            within8 = sum(1 for r in rows if r['sq'] < 1.08 * r['a4'])
            print(f'    A4 slower than SQFT3: printed ratio < 1 on {slower_printed}; from the times on {slower_exact}; '
                  f'SQFT3 < 1.05 A4 on {within5}; < 1.08 A4 on {within8}')
            fallback = sum(1 for r in rows if r['ns'] == 0 and r['nt'] == 0)
            print(f'    two-sided (nt > 0): {sum(1 for r in rows if r["nt"])}   rows with ns = nt = 0 (handed to SQFT3): {fallback}')
            hist = {}
            for r in rows:
                hist[(r['ring'], r['scalar'])] = hist.get((r['ring'], r['scalar']), 0) + 1
            print('    plans (ring,scalar): ' + ' '.join(f'{a},{b}:{c}' for (a, b), c in sorted(hist.items())))
            mr = sorted(r['mr1'] for r in rows)
            print(f'    MR unit over the file (ms): min {mr[0]:.4f} median {st.median(mr):.4f} max {mr[-1]:.4f}  '
                  f'cv {st.stdev(mr) / st.mean(mr) * 100:.2f}%   rows more than 5% from the median: '
                  f'{sum(1 for x in mr if abs(x / mr_med - 1) > 0.05)}')
            exps = sorted(r['exp'] for r in rows)
            print(f'    certified exponent: min {exps[0]} median {exps[len(exps) // 2]} max {exps[-1]}')
            # consistency of the printed derived columns
            dev = 0
            for r in rows:
                if abs(r['a4'] / r['mr1'] - r['units']) > 0.0051 + 0.02:
                    dev += 1
                if abs(r['mr1'] * half - r['mrk']) > 0.0051 * half:
                    dev += 1
            print(f'    derived columns inconsistent with the printed times: {dev}')
            # plans of the reviewer's binary against the plan columns of the result file
            if plans and len(plans) == n:
                mism = []
                for i, (r, p) in enumerate(zip(rows, plans)):
                    same = (p['exp'] == r['exp'] and int(p['ring']) == r['ring'] and int(p['scalar']) == r['scalar']
                            and p['dm'].replace('-', '0') == r['dm'].replace('-', '0')
                            and p['dp'].replace('-', '0') == r['dp'].replace('-', '0'))
                    if not same:
                        mism.append(i)
                print(f'    plan columns equal to the plans of the binary built from the current a4.c: '
                      f'{n - len(mism)}/{n}' + (f'  mismatching rows: {mism[:10]}' if mism else ''))
            order = sorted(range(n), key=lambda i: -rows[i]['a4'] / rows[i]['mr1'])[:5]
            print('    five slowest inputs (by a4_ms/mr1_ms):')
            for i in order:
                r = rows[i]
                line = (f'      line {i + 1:3d}  n mod 8 = {int(nums[i]) % 8}  n = {nums[i][:12]}...{nums[i][-8:]}  a4 {r["a4"]:.3f} ms = '
                        f'{r["a4"] / r["mr1"]:.2f} MR  sqft3/a4 {r["sq"] / r["a4"]:.2f}  e={r["exp"]} ring={r["ring"]} scalar={r["scalar"]} '
                        f'ns={r["ns"]} nt={r["nt"]} dm={r["dm"]} dp={r["dp"]}')
                if plans and len(plans) == n:
                    p = plans[i]
                    line += (f'\n                plan (own binary): chain={p["chain"]} a={p["a"]} c={p["c"]} t={p["t"]} sa={p["sa"]} ta={p["ta"]} '
                             f'D={p["D"]} fallback={p["fallback"]} why={p["why"]} mul={p["mul"]} sqr={p["sqr"]} redc={p["redc"]} dlp={p["dlp"]}')
                print(line)
            print()


if __name__ == '__main__':
    main()
