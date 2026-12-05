"""Certify clipping envelopes over bounded scale distributions from low moments."""

from __future__ import annotations

from functools import cache
from math import comb, factorial
from typing import Any

import numpy as np  # type: ignore[import-not-found,unused-ignore]
import scipy.optimize  # type: ignore[import-not-found,import-untyped,unused-ignore]
import sympy as sp

from tools.risk_research.projected_clipped_experiment import reference
from tools.risk_research.projected_moment_benchmark import CHARTS, R, X, integrate
from tools.risk_research.projected_paired_variance_envelopes import (
    BROAD_VARIANCE,
    MIXTURE,
    ORDER,
)


def bernstein_map(degree: int) -> Any:
    """Map polynomial monomial coefficients on [0, 1] to Bernstein coefficients."""
    return sp.Matrix(
        degree + 1,
        degree + 1,
        lambda i, k: R(comb(i, k), comb(degree, k)) if k <= i else R(0),
    )


def fourth_coefficients() -> Any:
    """Return a Bernstein tensor for the conditional fourth moment averaged over the reference null."""
    mean, difference, _, _ = reference(MIXTURE)
    p = sum(coefficient * X**k for k, coefficient in enumerate(mean))
    q = sum(coefficient * X**k for k, coefficient in enumerate(difference))
    latent = [
        sum(integrate(X**k, lo, hi, mass) for lo, hi, mass, _ in CHARTS)
        for k in range(4 * ORDER + 1)
    ]
    degree = 2 * ORDER
    gaussian = [
        R(factorial(2 * r), 2**r * factorial(r)) * BROAD_VARIANCE**r
        for r in range(degree + 1)
    ]

    @cache
    def conditional(a: int, b: int) -> tuple[tuple[int, int, Any], ...]:
        if (a + b) % 2:
            return ()
        values = [R(0)] * ((a + b) // 2 + 1)
        for i in range(a + 1):
            for j in range(b + 1):
                if (i + j) % 2 == 0:
                    r, s = (i + j) // 2, (a + b - i - j) // 2
                    values[r] += (
                        R(comb(a, i) * comb(b, j) * (-1) ** (b - j), 2 ** (a + b))
                        * gaussian[r]
                        * gaussian[s]
                    )
        return tuple(
            (r, len(values) - 1 - r, value) for r, value in enumerate(values) if value
        )

    monomials = sp.zeros(degree + 1)
    for j in range(5):
        sign = (-1) ** (4 - j) * comb(4, j)
        for (power,), p_coefficient in sp.Poly(p**j, X).terms():
            for (d,), q_coefficient in sp.Poly(q ** (4 - j), X).terms():
                coefficient = sign * p_coefficient * q_coefficient
                for k in range(power + 1):
                    moment_weight = coefficient * comb(power, k) * latent[k]
                    for a, b, value in conditional(power - k, d):
                        monomials[a, b] += moment_weight * value
    transform = bernstein_map(degree)
    return transform * monomials * transform.T


Majorant = tuple[Any, list[tuple[tuple[int, int], Any]]]


def optimize_majorant(matrix: Any, intervals: tuple[tuple[Any, Any], ...]) -> Majorant:
    """Find a dual polynomial majorant and check its intercept exactly."""
    degree = matrix.rows - 1
    transform = bernstein_map(degree)
    indices = [
        (r, s) for r in range(len(intervals)) for s in range(len(intervals)) if r + s
    ]
    rows = [(i, j) for i in range(degree + 1) for j in range(degree + 1)]
    features = sp.Matrix(
        [[transform[i, r] * transform[j, s] for r, s in indices] for i, j in rows]
    )
    low = [intervals[r][0] * intervals[s][0] for r, s in indices]
    high = [intervals[r][1] * intervals[s][1] for r, s in indices]
    float_features = np.array(features, dtype=float)
    values = sp.Matrix([matrix[i, j] for i, j in rows])
    solution = scipy.optimize.linprog(
        np.array([1, *high, *(-value for value in low)], dtype=float),
        A_ub=np.column_stack((-np.ones(len(rows)), -float_features, float_features)),
        b_ub=-np.array(values, dtype=float).ravel(),
        bounds=[(None, None)] + [(0, None)] * (2 * len(indices)),
        method="highs",
    )
    if not solution.success:
        return max(values), []
    alpha = sp.Matrix(
        [
            R(str(round(float(a - b), 10)))
            for a, b in zip(
                solution.x[1 : 1 + len(indices)], solution.x[1 + len(indices) :]
            )
        ]
    )
    intercept = max(values - features * alpha)
    return intercept, list(zip(indices, alpha))


def evaluate_majorant(
    majorant: Majorant, intervals: tuple[tuple[Any, Any], ...]
) -> Any:
    """Evaluate a checked majorant at new moment intervals."""
    intercept, terms = majorant
    return intercept + sum(
        max(
            coefficient * intervals[i][0] * intervals[j][0],
            coefficient * intervals[i][1] * intervals[j][1],
        )
        for (i, j), coefficient in terms
    )


def upper_bound(matrix: Any, intervals: tuple[tuple[Any, Any], ...]) -> Any:
    """Optimize and evaluate the rational scale moment certificate."""
    return evaluate_majorant(optimize_majorant(matrix, intervals), intervals)


def main() -> None:
    matrix = fourth_coefficients()
    print("degrees observed tolerance fourth_moment_envelope")
    print(0, 0, f"{float(max(matrix)):.9f}")
    for degree, tolerance in (
        (1, R(0)),
        (2, R(0)),
        (3, R(0)),
        (5, R(0)),
        (3, R(1, 1000)),
    ):
        moments = [
            sum(
                weight * (variance / BROAD_VARIANCE) ** k
                for weight, variance in MIXTURE
            )
            for k in range(1, degree + 1)
        ]
        intervals = ((R(1), R(1)),) + tuple(
            (max(R(0), moment - tolerance), min(R(1), moment + tolerance))
            for moment in moments
        )
        print(degree, float(tolerance), f"{float(upper_bound(matrix, intervals)):.9f}")


if __name__ == "__main__":
    main()
