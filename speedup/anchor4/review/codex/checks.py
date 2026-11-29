"""Independent, sequential checks. Run python3 review/codex/checks.py after building a4."""
from collections import Counter
from ctypes import CDLL
from fractions import Fraction
from itertools import product
from math import ceil, floor, gcd, isqrt, log2, prod
from pathlib import Path
import re
import subprocess
import tempfile


HERE = Path(__file__).resolve().parent
BIN = HERE / "a4"
ROWS = [(2, 2, 2, 3, 1), (3, 1, 4, 3, 0), (3, 2, 2, 3, 0),
        (3, 3, 2, 5, 1), (4, 2, 10, 9, 1), (4, 3, 2, 3, 1), (4, 4, 2, 15, 1)]


def exponent(n, D, R, d, r):
    def bits(omega, total):
        return (D ** (R * (omega - 1)) * d ** (r * (total - 1))).bit_length() - 1

    bounds = [bits(5, 5)]
    for total, omega, num, den, tau in ROWS:
        delta = max(0, (n.bit_length() - 1) * num // den - tau)
        bounds.append(bits(omega, total) + R * delta)
    return min(bounds)


def output(args, numbers):
    inputs = "".join(f"{n}\n" for n in numbers)
    return subprocess.run([BIN, *args], input=inputs, capture_output=True,
                          check=True, text=True).stdout.splitlines()


def anchors(field):
    if field == "-":
        return {}
    return {int(q): int(k) for q, k in (pair.split("^") for pair in field.split("."))}


def check_plan(n, target, line):
    assert line.startswith("probable-prime"), (n, line)
    fields = dict(re.findall(r"\b([A-Za-z]+)=([^\s]+)", line))
    E = int(re.search(r"error<=2\^-(\d+)", line)[1])
    R, r = map(int, (fields["ring"], fields["scalar"]))
    if fields["fallback"] == "1":
        expected = (331776 ** R).bit_length() - 5 if R else 2 * r
        branch = "SQFT3" if R else "MR"
    else:
        sa, ta = anchors(fields["sa"]), anchors(fields["ta"])
        assert 2 in sa
        d, dp = [prod(q ** k for q, k in side.items()) for side in (sa, ta)]
        D = prod(q ** k for side in (sa, ta) for q, k in side.items() if q != 2)
        D *= 2 ** ta.get(2, sa[2])
        assert (d, dp, D) == tuple(int(fields[s]) for s in ("dm", "dp", "D"))
        expected = exponent(n, D, R, d, r)
        branch = fields["chain"]
    assert E == expected and E >= target, (n, line, expected)
    return branch


def is_small_prime(n):
    return n >= 2 and all(n % d for d in range(2, isqrt(n) + 1))


def certified_primes():
    # For these two inputs the full q-power in n-1 exceeds sqrt(n).
    large = []
    for m, q, v in [(12, 2, 64), (62, 3, 40)]:
        n = m * q ** v + 1
        assert q ** (2 * v) > n
        assert any(pow(a, n - 1, n) == 1 and gcd(pow(a, (n - 1) // q, n) - 1, n) == 1
                   for a in range(2, 16))
        large.append(n)
    for p in (89, 127, 521, 4423):
        assert is_small_prime(p)
        n, s = 2 ** p - 1, 4
        for _ in range(p - 2):
            s = (s * s - 2) % n
        assert s == 0
        large.append(n)
    return large


def primes():
    small = [n for n in range(3, 5000, 2) if is_small_prime(n)]
    branches = Counter()
    plans = 0
    for mode in ([], ["-S"], ["-J"]):
        for k in (1, 24, 128):
            args = ["--no-trial", "-B", "64", "-v", "-k", str(k), *mode]
            lines = output(args, small)
            assert len(lines) == len(small)
            for n, line in zip(small, lines):
                branches[check_plan(n, k, line)] += 1
                plans += 1
    special = [65537, 78653, 117977]
    assert all(map(is_small_prime, special))
    for n in [*special, *certified_primes()]:
        for mode in ("-S", "-J"):
            for k in (24, 128):
                line, = output(["--no-trial", "--no-sqft3", "-v", "-B", "53",
                                "-k", str(k), mode], [n])
                branches[check_plan(n, k, line)] += 1
                plans += 1
                if k == 24 and (n, mode) in [(78653, "-S"), (117977, "-J")]:
                    assert "53^2" in line
    for mode in ([], ["-S"], ["-J"], ["--no-sqft3"]):
        for n in (211, 65537):
            line, = output(["--no-trial", "-v", "-B", "2", "-k", "4096", *mode], [n])
            branches[check_plan(n, 4096, line)] += 1
            plans += 1
    print("Prime decisions and independently checked exponents:", plans, dict(branches))


def ring_mul(x, y, m, c):
    a, b = x
    u, v = y
    return ((a * u + c * b * v) % m, (a * v + b * u) % m)


def ring_pow(x, e, m, c):
    y = (1, 0)
    while e:
        if e & 1:
            y = ring_mul(y, x, m, c)
        x = ring_mul(x, x, m, c)
        e //= 2
    return y


def exact_round(n, c, factors, scalar, torus):
    """Enumerate local rings, then match global anchor exponents by CRT."""
    counts, units = [], 1
    for p, power in factors:
        m = p ** power
        labels = Counter()
        local_units = 0
        # Each callable supplies a local component of a CRT anchor.
        scalar_logs = [{pow(base(p, m), j, m): j for j in range(order)}
                       for order, base in scalar]
        torus_logs = [{ring_pow(base(p, m), j, m, c): j for j in range(order)}
                      for order, base in torus]
        for tests, maps in [(scalar, scalar_logs), (torus, torus_logs)]:
            assert all(len(logs) == order for (order, _), logs in zip(tests, maps))
        for a, b in product(range(m), repeat=2):
            norm = (a * a - c * b * b) % m
            if norm % p == 0:
                continue
            local_units += 1
            bar = (a, -b % m)
            if ring_pow((a, b), n, m, c) != bar:
                continue
            sign = (1 if pow(norm, (p - 1) // 2, p) == 1 else -1) ** power
            digits = [logs.get(pow(norm, (n - 1) // order, m))
                      for (order, _), logs in zip(scalar, scalar_logs)]
            if torus:
                quotient = ring_mul(ring_mul(bar, bar, m, c), (pow(norm, -1, m), 0), m, c)
                digits += [logs.get(ring_pow(quotient, (n + 1) // order, m, c))
                           for (order, _), logs in zip(torus, torus_logs)]
            if None in digits:
                continue
            if any(order % 2 == 0 and digit % 2 == 0
                   for (order, _), digit in zip(scalar + torus, digits)):
                continue
            labels[tuple(digits), sign] += 1
        counts.append(labels)
        units *= local_units
    accepted = 0
    for row in product(*(table.items() for table in counts)):
        if len({key[0] for key, _ in row}) == 1 and prod(key[1] for key, _ in row) == -1:
            accepted += prod(value for _, value in row)
    stopped = n * n - 1 - units // 2
    print(f"Exact ring count n={n}: accepted={accepted}, stopped={stopped}, units={units}")
    return Fraction(accepted, stopped)


def sampling(trials, n, args, E, exact=None):
    accepts = 0
    for start in range(0, trials, 1000):
        size = min(1000, trials - start)
        lines = output(["--no-trial", *args], [n] * size)
        assert len(lines) == size
        for line in lines:
            assert line in ("composite", f"probable-prime error<=2^-{E}"), (n, line)
            accepts += line.startswith("probable-prime")
    print(f"OS trials n={n}: {accepts}/{trials}, E={E}, bound=2^-{E}, exact={exact}")


def round_checks():
    for n, a, c, factors, trials in [
        (703, 3, -1, [(19, 1), (37, 1)], 4000),
        (3277, 2, 2, [(29, 1), (113, 1)], 48000),
        (3281, 3, 3, [(17, 1), (193, 1)], 12000),
    ]:
        d = (n - 1) & (1 - n)
        h = pow(a, (n - 1) // d, n)
        exact = exact_round(n, c, factors, [(d, lambda p, m: h % m)], [])
        E = exponent(n, d, 1, d, 0)
        assert exact <= Fraction(1, 2 ** E)
        flags = ["-S", "-B", "2", "-k", "1"]
        line, = output(["--no-trial", "-v", *flags], [n])
        assert "ring=1 scalar=0 fallback=0" in line
        sampling(trials, n, flags, E, exact)

    # Abstract legal anchors, independent of the program's deterministic choice.
    def h3(p, m):
        return next(x for x in range(2, m) if pow(x, 3, m) == 1)

    def h5(p, m):
        return next((a, b) for a, b in product(range(m), repeat=2)
                    if (a, b) != (1, 0) and (a * a + b * b) % m == 1
                    and ring_pow((a, b), 5, m, -1) == (1, 0))

    minus_one = lambda p, m: m - 1
    X = lambda p, m: (0, 1)
    exact = exact_round(4579, -1, [(19, 1), (241, 1)], [(2, minus_one), (3, h3)],
                        [(4, X), (5, h5)])
    assert exact == Fraction(120, 10599240)
    assert exact_round(27, -1, [(3, 3)], [(2, minus_one)], [(4, X)]) == Fraction(1, 101)
    for n, exact in [(15, Fraction(1, 7)), (91, Fraction(1, 5))]:
        sampling(10000, n, ["--no-sqft3", "-k", "1"], 2, exact)
    sampling(1000, 1373653, ["-B", "2", "-k", "600"], (331776 ** 33).bit_length() - 5)


def edge_cases():
    for k in range(1, 4097):
        t = ceil((k + 4) / log2(331776) - 1e-12)
        assert 331776 ** (t - 1) < 2 ** (k + 4) <= 331776 ** t
        assert floor(t * log2(331776) - 4) == (331776 ** t).bit_length() - 5
    print("SQFT3 rounding: all 4096 targets")
    counts = Counter(output(["--no-trial", "-S", "--no-sqft3", "-k", "21"], ["021"] * 256))
    print("Padded decimal 21:", counts)
    for flags, values in [
        (["-v"], ["017", "015"]),
        (["--seeded", "--no-trial", "--no-sqft3", "-k", "1", "-v"], [15]),
        (["--no-trial", "--no-sqft3", "-S", "-k", "21", "-v"], [65537]),
        (["--no-trial", "--no-sqft3", "-S", "-k", "21", "-v"], [17]),
    ]:
        print(*output(flags, values), sep="\n")
    M = 8 * prod(p for p in range(3, 4096, 2) if is_small_prime(p))
    line, = output(["-B", "2", "-k", "1", "-v"], [M * M + 1])
    print("No small nonresidue:", line)
    # This prime keeps enough scalar factors to overflow both printed order fields.
    # Pocklington applies using the odd part of F, with one witness per q.
    ps = [p for p in range(2, 230) if is_small_prime(p)][:48]
    F = 1
    for p in ps:
        Q = p
        while Q * p <= (2 ** 16 if p == 2 else 2 ** 20):
            Q *= p
        F *= Q
    n = 35 * F + 1
    assert (F // 2 ** 16) ** 2 > n
    assert all(any(pow(a, n - 1, n) == 1 and gcd(pow(a, (n - 1) // p, n) - 1, n) == 1
                   for a in range(2, 32)) for p in ps[1:])
    line, = output(["--no-trial", "-S", "-B", "230", "-k", "2048", "-v"], [n])
    fields = dict(re.findall(r"\b([A-Za-z]+)=([^\s]+)", line))
    d = prod(p ** v for p, v in anchors(fields["sa"]).items())
    assert fields["dp"] == "1" and fields["ta"] == "-"
    exact_E = exponent(n, d, int(fields["ring"]), d, int(fields["scalar"]))
    shown_E = exponent(n, int(fields["D"]), int(fields["ring"]),
                       int(fields["dm"]), int(fields["scalar"]))
    assert f"error<=2^-{exact_E} " in line
    print("Long scalar plan: actual, displayed dm, displayed D (digits); actual and apparent E:",
          len(str(d)), len(fields["dm"]), len(fields["D"]), exact_E, shown_E)
    with tempfile.TemporaryDirectory() as temp:
        lib = Path(temp) / "wide.dylib"
        subprocess.run(["cc", "-isystem", "/opt/homebrew/opt/gmp/include", "-O2",
                        "-std=c11", "-dynamiclib", str(HERE / "wide_input.c"),
                        "-L/opt/homebrew/opt/gmp/lib", "-lgmp", "-lm", "-o", lib], check=True)
        assert CDLL(str(lib)).review_wide_input() == 1


if __name__ == "__main__":
    primes()
    round_checks()
    edge_cases()
