"""Exact difference-law coefficients for the rare-tail width obstruction."""

from __future__ import annotations

from collections import defaultdict
from collections.abc import Sequence
from itertools import product
from math import prod
from typing import Any

import sympy as sp


def _difference_law(rows: Sequence[Sequence[Any]]) -> dict[tuple[int, ...], Any]:
    law: dict[tuple[int, ...], Any] = defaultdict(lambda: sp.S(0))
    for values in product((-1, 0, 1), repeat=len(rows)):
        difference = tuple(value - values[0] for value in values[1:])
        weight = prod(row[value + 1] for row, value in zip(rows, values, strict=True))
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


def main() -> None:
    print("modes cubic_chi_squared_coefficient")
    for modes in ("TR", "TT", "TRR", "TTR", "TRT", "RTT", "TTT"):
        print(modes, chi_squared_leading_coefficient(modes))


if __name__ == "__main__":
    main()
