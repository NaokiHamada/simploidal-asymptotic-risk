"""Replay exact finite-depth aliases for heterogeneous proxy reliability."""

from __future__ import annotations

from fractions import Fraction
from importlib import import_module
from math import acosh, cosh, prod
from typing import Any


def _exact_alias(gap: Fraction) -> tuple[Fraction, tuple[Fraction, ...]]:
    # The four Chebyshev extremal coordinates at degree three are rational.
    coordinates = (Fraction(1), Fraction(1, 2), Fraction(-1, 2), Fraction(-1))
    nodes = tuple((1 + gap + (1 - gap) * value) / 2 for value in coordinates)
    coefficients = tuple(
        prod(((-gap - other) / (node - other) for other in nodes if other != node), start=Fraction(1))
        for node in nodes
    )
    total = sum((c for c in coefficients if c > 0), start=Fraction(0))
    rho = 1 / total
    c = (1 + 3 * gap) / (1 - gap)
    assert rho == 2 / (1 + 4 * c**3 - 3 * c)

    def label_probability(site: Fraction, positives: int) -> Fraction:
        return ((1 + site) / 2) ** positives * ((1 - site) / 2) ** (3 - positives)

    probabilities = []
    for positives in range(4):
        retained = sum(
            (rho * mass * label_probability(node, positives) for node, mass in zip(nodes, coefficients, strict=True) if mass > 0),
            start=Fraction(0),
        )
        contaminated = rho * label_probability(-gap, positives) + sum(
            (-rho * mass * label_probability(node, positives) for node, mass in zip(nodes, coefficients, strict=True) if mass < 0),
            start=Fraction(0),
        )
        assert retained == contaminated
        probabilities.append(retained)
    assert sum(weight * probability for weight, probability in zip((1, 3, 3, 1), probabilities, strict=True)) == 1
    return rho, tuple(probabilities)


def _grid_error(np: Any, optimize: Any, gap: float, depth: int) -> float:
    # Odd symmetrization makes it enough to approximate 1 on the positive interval.
    grid = np.linspace(gap, 1, 4_001)
    odd_degrees = np.arange(1, depth + 1, 2)
    basis = np.polynomial.chebyshev.chebvander(grid, depth)[:, odd_degrees]
    array = np.column_stack([np.r_[basis, -basis], -np.ones(2 * len(grid))])
    solution = optimize.linprog(
        np.r_[np.zeros(len(odd_degrees)), 1],
        A_ub=array,
        b_ub=np.r_[np.ones(len(grid)), -np.ones(len(grid))],
        bounds=[(None, None)] * len(odd_degrees) + [(0, None)],
        method="highs",
    )
    if not solution.success:
        raise RuntimeError(solution.message)
    return float(solution.fun)


def main() -> None:
    np = import_module("numpy")
    optimize = import_module("scipy.optimize")
    rho, probabilities = _exact_alias(Fraction(1, 5))
    print(f"depth=3 gap=1/5 alias={rho} ordered_label_probabilities={','.join(map(str, probabilities))}")
    print("gap depth exact_null_alias discretized_general_diameter")
    for gap in (0.05, 0.2):
        for depth in (1, 3, 7, 12):
            null_alias = 2 / (1 + cosh(depth * acosh((1 + 3 * gap) / (1 - gap))))
            general = _grid_error(np, optimize, gap, depth)
            assert general + 1e-7 >= null_alias
            print(f"{gap:g} {depth:d} {null_alias:.6g} {general:.6g}")


if __name__ == "__main__":
    main()
