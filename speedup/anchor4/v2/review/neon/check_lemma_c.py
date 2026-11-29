#!/usr/bin/env python3
"""Brute-force check of Lemma C (PROOF-v2.md, Section 5) on small abelian q-groups.

For S = prod_{i=1}^omega Z / q^{b_i} Z, enumerates cyclic subgroups Gamma <= S of
order q^j with injective projection to every S_i, and verifies:
  1. Exact count of y in S satisfying the lifted condition equals
     A = q^j + phi(q^j) * sum_{l=1}^{b-j} q^{omega * l}
  2. A / |S| <= q^{j * (1 - omega)}
"""
import itertools
from fractions import Fraction


def phi_prime_power(q: int, j: int) -> int:
    return (q - 1) * (q ** (j - 1))


def formula_A(q: int, j: int, b: int, omega: int) -> int:
    return q**j + phi_prime_power(q, j) * sum(q ** (omega * l) for l in range(1, b - j + 1))


def check_group(q: int, exps: tuple[int, ...], j: int) -> tuple[int, int]:
    """Check all cyclic subgroups Gamma of order q^j with injective projections."""
    omega = len(exps)
    mods = [q**bi for bi in exps]
    b = min(exps)
    assert 1 <= j <= b

    # In S_i = Z/q^{b_i}Z, elements of exact order q^j are c * q^{b_i - j} with q !| c.
    # Fix generator's first coordinate to q^{b_0 - j} (unique canonical generator of Gamma
    # up to (Z/q^j Z)* scaling) so each cyclic subgroup Gamma is tested once.
    unit_choices = [c for c in range(1, q**j) if c % q != 0]
    gen_coords = [[q ** (exps[0] - j)]] + [
        [(c * (q ** (exps[i] - j))) % mods[i] for c in unit_choices]
        for i in range(1, omega)
    ]

    S_elements = list(itertools.product(*(range(m) for m in mods)))
    S_size = len(S_elements)
    expected_A = formula_A(q, j, b, omega)
    rhs = Fraction(1, q ** (j * (omega - 1))) if omega >= 1 else Fraction(1)

    subgroups_checked = 0
    for gen in itertools.product(*gen_coords):
        # Build Gamma and its set of generators
        Gamma = set()
        Gamma_gens = set()
        for k in range(q**j):
            pt = tuple((k * gen[i]) % mods[i] for i in range(omega))
            Gamma.add(pt)
            if k % q != 0:
                Gamma_gens.add(pt)
        assert len(Gamma) == q**j
        assert len(Gamma_gens) == phi_prime_power(q, j)

        # Count y in S satisfying the lifted condition (written additively in Z/q^{b_i}Z):
        # least l >= 0 with q^{j+l} * y == 0; accept iff q^l * y in Gamma and (l==0 or q^l*y generates Gamma).
        count = 0
        for y in S_elements:
            l = 0
            while True:
                mult = q ** (j + l)
                if all((mult * y[i]) % mods[i] == 0 for i in range(omega)):
                    break
                l += 1
            ql = q**l
            yl = tuple((ql * y[i]) % mods[i] for i in range(omega))
            if l == 0:
                if yl in Gamma:
                    count += 1
            else:
                if yl in Gamma_gens:
                    count += 1

        if count != expected_A:
            raise AssertionError(
                f"COUNT MISMATCH: q={q}, exps={exps}, j={j}, gen={gen}: "
                f"got {count}, expected {expected_A}"
            )
        ratio = Fraction(count, S_size)
        if ratio > rhs:
            raise AssertionError(
                f"BOUND VIOLATION: q={q}, exps={exps}, j={j}, gen={gen}: "
                f"A/|S|={ratio} > {rhs}"
            )
        subgroups_checked += 1

    return subgroups_checked, expected_A


def main():
    cases = [
        # (q, exps)
        (2, (1,)),
        (2, (2,)),
        (2, (3,)),
        (2, (1, 1)),
        (2, (1, 2)),
        (2, (1, 3)),
        (2, (2, 2)),
        (2, (2, 3)),
        (2, (2, 4)),
        (2, (3, 3)),
        (2, (1, 1, 1)),
        (2, (1, 1, 2)),
        (2, (1, 2, 2)),
        (2, (1, 2, 3)),
        (2, (2, 2, 2)),
        (2, (2, 2, 3)),
        (2, (1, 1, 1, 1)),
        (2, (1, 1, 1, 2)),
        (2, (1, 1, 2, 2)),
        (3, (1,)),
        (3, (2,)),
        (3, (3,)),
        (3, (1, 1)),
        (3, (1, 2)),
        (3, (1, 3)),
        (3, (2, 2)),
        (3, (2, 3)),
        (3, (3, 3)),
        (3, (1, 1, 1)),
        (3, (1, 1, 2)),
        (3, (1, 2, 2)),
        (3, (1, 2, 3)),
        (3, (2, 2, 2)),
        (3, (2, 2, 3)),
        (3, (1, 1, 1, 1)),
        (3, (1, 1, 1, 2)),
        (5, (1, 1)),
        (5, (1, 2)),
        (5, (1, 3)),
        (5, (2, 2)),
        (5, (2, 3)),
        (5, (1, 1, 1)),
        (5, (1, 1, 2)),
        (5, (1, 2, 2)),
        (7, (1, 1)),
        (7, (1, 2)),
        (7, (2, 2)),
    ]

    total_groups = 0
    total_subgroups = 0
    for q, exps in cases:
        b = min(exps)
        for j in range(1, b + 1):
            n_sub, A = check_group(q, exps, j)
            total_groups += 1
            total_subgroups += n_sub
            S_size = 1
            for bi in exps:
                S_size *= q**bi
            # Print a few representative lines
            if len(exps) >= 2 and (b > j or len(set(exps)) > 1):
                pass
    print(
        f"Lemma C brute-force check PASSED: {total_groups} (q, exps, j) configurations, "
        f"{total_subgroups} cyclic subgroups Gamma checked, 0 mismatches, 0 bound violations."
    )


if __name__ == "__main__":
    main()
