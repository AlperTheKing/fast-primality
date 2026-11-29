"""Short reproductions for the distinctions in REPORT.md."""

from math import ceil, floor, gcd, log2, prod
from pathlib import Path
import subprocess

from audit import exponent, parse, sqft3_plan
from corpus import small_primes


def run(n, *flags):
    binary = Path(__file__).resolve().with_name("a4")
    line = subprocess.check_output([binary, "-v", *flags, str(n)], text=True).strip()
    print(line)
    return parse(line)


def main():
    n = 11494561904941313503
    verdict, f, e, _ = run(n, "-k", "64")
    assert verdict == "probable-prime" and e == 68
    assert (f["D"], f["dm"], f["ring"], f["scalar"]) == ("32", "2", "3", "2")
    assert exponent(n, 32, 3, 2, 1) == 64

    # Small input routing and immediate rejection during the search for t.
    assert run(101, "-k", "13")[0] == "prime"
    assert run(101, "-k", "13", "--no-trial", "-S")[2] == 16
    assert run(101, "-k", "13", "-B", "2")[2] == 14
    assert run(15, "-k", "32", "--no-trial")[3] == "factor from the fixed ring element"
    assert run(15, "-k", "32", "--no-trial", "-S")[3] == "fixed base fails Fermat"

    # Fifty distinct primes divide n-1 up to B. Check the two candidates
    # beyond position 48 directly, before any optional step-4 pruning.
    primes = small_primes(229)
    n = 4 * 31 * prod(primes[1:]) + 1
    assert len(primes) == 50 and all((n - 1) % p == 0 for p in primes)
    assert run(n, "-B", "229", "-S", "-k", "64")[0] == "probable-prime"
    for q in primes[48:]:
        x = pow(2, (n - 1) // q, n)
        assert x != 1 and pow(x, q, n) == 1 and gcd(x - 1, n) == 1

    # n is coprime to the screening primes, lies between consecutive
    # squares and has Jacobi symbol +1 at every prime below 4096.
    m = 8 * prod(small_primes(4095)[1:])
    n = m * m + 1
    assert n.bit_length() == 11625
    _, f, _, why = run(n, "-B", "4096", "-k", "1")
    assert why == "miller-rabin (no small non-residue)"
    assert (f["fallback"], f["ring"], f["scalar"]) == ("0", "0", "0")

    assert run("011")[0] == "composite" and run("11")[0] == "prime"
    for k in range(1, 4097):
        t = ceil((k + 4) / log2(331776) - 1e-12)
        assert (t, floor(t * log2(331776) - 4)) == sqft3_plan(k)
    print("All focused checks passed.")


if __name__ == "__main__":
    main()
