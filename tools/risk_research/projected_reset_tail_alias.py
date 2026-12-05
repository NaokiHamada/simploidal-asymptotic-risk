"""Exact difference-law coefficients for the rare-tail width obstruction."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Sequence
from fractions import Fraction
from itertools import product
from math import prod
from typing import Any

import sympy as sp


def _difference_law(
    rows: Sequence[Sequence[Any]], grid: range = range(-1, 2)
) -> dict[tuple[int, ...], Any]:
    law: dict[tuple[int, ...], Any] = defaultdict(lambda: sp.S(0))
    for values in product(grid, repeat=len(rows)):
        difference = tuple(value - values[0] for value in values[1:])
        weight = prod(row[value - grid.start] for row, value in zip(rows, values, strict=True))
        law[difference] += weight
    return dict(law)


def chi_squared_leading_coefficient(modes: str) -> int:
    """Return the coefficient of p cubed for the specified target/reference slots."""
    if len(modes) not in (2, 3) or set(modes) - {"T", "R"}:
        raise ValueError("Use two or three slots, each T (target) or R (reference).")
    p = sp.Symbol("p", positive=True)
    null = (p, 1 - 2 * p, p)
    positive = (p, 1 - 3 * p, 2 * p)
    negative = (p, 1 - p, sp.S(0))

    base = _difference_law([null] * len(modes))
    plus = _difference_law([positive if mode == "T" else null for mode in modes])
    minus = _difference_law([negative if mode == "T" else null for mode in modes])
    chi_squared = sp.cancel(
        sum(
            ((plus[difference] + minus[difference]) / 2 - weight) ** 2 / weight
            for difference, weight in base.items()
        )
    )
    leading = sp.limit(chi_squared / p**3, p, 0, dir="+")
    if leading.is_Integer is not True:
        raise ArithmeticError("The difference law did not have the expected cubic order.")
    return int(leading)


def absolute_persistent_coefficient(moment: int) -> Fraction:
    """Return the absolute two-slot coefficient with a persistent moment cap."""
    if moment not in (2, 3, 4):
        raise ValueError("Use an integer persistent moment order from two through four.")
    h = sp.Symbol("h", positive=True)
    p = h**2
    offset_mass = h**moment
    base = (p, 1 - 2 * p, p)
    change = (sp.S(0), -p, p)
    persistent = (offset_mass, 1 - 2 * offset_mass, offset_mass)
    null: dict[tuple[int, int], Any] = defaultdict(lambda: sp.S(0))
    perturbation: dict[tuple[int, int], Any] = defaultdict(lambda: sp.S(0))
    for offset, first, second in product((-1, 0, 1), repeat=3):
        atom = (offset + first, offset + second)
        probability = persistent[offset + 1]
        null[atom] += probability * base[first + 1] * base[second + 1]
        perturbation[atom] += probability * change[first + 1] * change[second + 1]
    divergence = sp.cancel(sum(perturbation[atom] ** 2 / mass for atom, mass in null.items()))
    leading = sp.limit(divergence / h ** (8 - moment), h, 0, dir="+")
    if leading.is_Rational is not True:
        raise ArithmeticError("The absolute-response divergence had an unexpected order.")
    return Fraction(str(leading))


def matched_mode_leading_coefficient(modes: str) -> Fraction:
    """Verify the cubic divergence with matched centered moments by mode."""
    if modes not in ("RR", "TR", "RT", "TT"):
        raise ValueError("Use two slots, each T (target) or R (reference).")
    p = sp.Symbol("p", positive=True)
    grid = range(-4, 5)
    base = tuple(1 - 8 * p if value == 0 else p for value in grid)
    reference = tuple(
        probability + (p**2 if value == 0 else -p**2 / 2 if abs(value) == 1 else 0)
        for probability, value in zip(base, grid, strict=True)
    )
    second_tail = 15 * p**2 - p**3 / 6 - p / 12
    first_tail = p / 2 - 2 * second_tail
    signed = {-2: -second_tail, -1: -first_tail, 1: first_tail, 2: second_tail}
    positive = tuple(probability + signed.get(value, 0) for probability, value in zip(base, grid, strict=True))
    negative = tuple(probability - signed.get(value, 0) for probability, value in zip(base, grid, strict=True))

    null = _difference_law([reference, reference], grid)
    plus = _difference_law([positive if mode == "T" else reference for mode in modes], grid)
    minus = _difference_law([negative if mode == "T" else reference for mode in modes], grid)
    chi_squared = sp.cancel(
        sum(
            ((plus[difference] + minus[difference]) / 2 - weight) ** 2 / weight
            for difference, weight in null.items()
        )
    )
    leading = sp.limit(chi_squared / p**3, p, 0, dir="+")
    if leading.is_Rational is not True:
        raise ArithmeticError("The matched-moment difference law had an unexpected order.")
    return Fraction(str(leading))


def main() -> None:
    print("modes cubic_chi_squared_coefficient")
    for modes in ("TR", "TT", "TRR", "TTR", "TRT", "RTT", "TTT"):
        print(modes, chi_squared_leading_coefficient(modes))

    print("persistent_moment absolute_chi_squared_coefficient")
    for moment in (2, 3, 4):
        print(moment, absolute_persistent_coefficient(moment))

    print("modes matched_moment_chi_squared_coefficient")
    for modes in ("RR", "TR", "RT", "TT"):
        print(modes, matched_mode_leading_coefficient(modes))


if __name__ == "__main__":
    main()
