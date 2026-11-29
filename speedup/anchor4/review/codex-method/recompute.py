#!/usr/bin/env python3
"""Tabulate the ten saved timing panels. Read-only, standard library, no binaries."""

import argparse
from collections import Counter
from dataclasses import dataclass
from pathlib import Path
from statistics import mean


ROOT = Path(__file__).resolve().parents[2]


@dataclass(frozen=True)
class Row:
    input_line: int
    a4_ms: float
    mr1_ms: float
    units: float
    mr_ms: float
    sq_ms: float
    sq_over_a4: float
    exponent: int
    ring: int
    scalar: int
    ns: int
    nt: int
    dm: int
    dp: int


def sq_rounds(k):
    t = 0
    while 331776**t < 2**(k + 4):
        t += 1
    return t


def fallback(row, k):
    """Identify the reference SQFT3 handoff from its recorded plan signature."""
    t = sq_rounds(k)
    return (row.ring, row.scalar, row.ns, row.nt, row.exponent) == (
        t, 0, 0, 0, (331776**t).bit_length() - 5
    )


def load_panel(bits, k):
    result_file = ROOT / 'results' / f'random_{bits}_k{k}.txt'
    input_file = ROOT / 'data' / f'random_{bits}.txt'
    numbers = [(i, int(s)) for i, s in enumerate(input_file.read_text().splitlines(), 1)
               if s.strip() and not s.startswith('#')]
    header, *lines = result_file.read_text().splitlines()
    names = header.removeprefix('# ').split()
    mr_field = f'mr{(k + 1) // 2}_ms'
    sq_field = f'sqft3x{sq_rounds(k)}_ms'
    rows = []
    lines = [s for s in lines if s.strip() and not s.startswith('#')]
    if len(numbers) != len(lines):
        raise ValueError(f'{result_file}: input and result counts differ')
    for (i, n), line in zip(numbers, lines):
        fields = line.split()
        if len(fields) != len(names) or fields[-1] != 'probable-prime':
            raise ValueError(f'{result_file}: unexpected verdict or columns at input {i}: {line}')
        record = dict(zip(names, fields))
        if n.bit_length() != bits or int(record['bits']) != bits or not n % 2:
            raise ValueError(f'{result_file}: input size or parity mismatch at {i}')
        row = Row(i, *(float(record[key]) for key in
                       ('a4_ms', 'mr1_ms', 'a4/mr1', mr_field, sq_field, 'sqft3/a4')),
                  *(int(record[key]) for key in
                    ('exponent', 'ring', 'scalar', 'ns', 'nt', 'dm', 'dp')))
        if (n - 1) % row.dm or (n + 1) % row.dp:
            raise ValueError(f'{result_file}: recorded orders do not fit input {i}')
        rows.append(row)
    return rows


def table(headers, records):
    print('| ' + ' | '.join(headers) + ' |')
    print('|' + '---|' * len(headers))
    for record in records:
        print('| ' + ' | '.join(map(str, record)) + ' |')


def summary(panels):
    records = []
    for (bits, k), rows in panels.items():
        units = sorted(r.units for r in rows)
        n = len(rows)
        total_a4 = sum(r.a4_ms for r in rows)
        values = (mean(units), units[n // 10], units[n // 2], units[9 * n // 10],
                  units[-1], mean(r.sq_ms / r.mr1_ms for r in rows),
                  sum(r.mr_ms for r in rows) / total_a4, sum(r.sq_ms for r in rows) / total_a4)
        records.append((bits, k, n, *(f'{v:.2f}' for v in values)))
    table(('Bits', 'k', 'N', 'A4 mean', 'p10', 'p50 (upper)', 'p90', 'Max',
           'SQFT3 mean (MR rounds)', 'Total MR / A4', 'Total SQFT3 / A4'), records)


def plans(panels):
    records = []
    for (bits, k), rows in panels.items():
        counts = Counter((r.ring, r.scalar) for r in rows)
        frequencies = ', '.join(f'({a},{b})×{count}' for (a, b), count in sorted(counts.items()))
        records.append((bits, k, sum(r.nt > 0 for r in rows), sum(fallback(r, k) for r in rows),
                        sum(r.sq_over_a4 < 1 for r in rows), sum(r.a4_ms > r.sq_ms for r in rows),
                        frequencies))
    table(('Bits', 'k', 'Two-sided', 'Fallback', 'A4 slower (ratio)', 'A4 slower (ms)',
           '(ring, scalar) × count'), records)


def slowest(panels):
    records = []
    for (bits, k), rows in panels.items():
        # Stable sorts break any tie in the printed values by input order.
        by_time = sorted(rows, key=lambda r: -r.a4_ms)
        by_units = sorted(rows, key=lambda r: -r.units)
        time_rank = {r: i for i, r in enumerate(by_time, 1)}
        units_rank = {r: i for i, r in enumerate(by_units, 1)}
        for r in by_time:
            if min(time_rank[r], units_rank[r]) > 5:
                continue
            link = f'[{r.input_line}](../../data/random_{bits}.txt#L{r.input_line})'
            plan = 'SQFT3 fallback' if fallback(r, k) else 'A4'
            records.append((bits, k, link, time_rank[r], units_rank[r], f'{r.a4_ms:.4f}',
                            f'{r.units:.2f}', plan, f'{r.ring}, {r.scalar}', f'{r.ns}, {r.nt}',
                            f'{r.dm}, {r.dp}', r.exponent))
    table(('Bits', 'k', 'Input line', 'ms rank', 'MR-unit rank', 'A4 ms', 'A4 / MR1',
           'Path', 'ring, scalar', 'ns, nt', 'dm, dp', 'Exponent'), records)


def main():
    sections = {'summary': summary, 'plans': plans, 'slowest': slowest}
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--section', choices=['all', *sections], default='all')
    section = parser.parse_args().section
    panels = {(bits, k): load_panel(bits, k)
              for k in (128, 256) for bits in (512, 1024, 2048, 4096, 8192)}
    for name, emit in sections.items():
        if section == 'all' or section == name:
            emit(panels)
            print()


if __name__ == '__main__':
    main()
