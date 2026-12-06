"""Check lower and upper bounds for a fractional batch design."""

from typing import Any

import sympy as sp

from tools.risk_research.matrix_replicate_batches_demo import (
    _fit,
    _minimax_bounds,
    _risk,
)


def _action_means(
    counts: tuple[Any, ...],
    designs: tuple[Any, ...],
    vertices: tuple[tuple[Any, ...], ...],
) -> tuple[tuple[Any, ...], tuple[Any, ...], tuple[Any, ...]]:
    active = tuple(index for index, count in enumerate(counts) if count > 0)
    left, right = (
        tuple(vertex[index] / counts[index] for index in active) for vertex in vertices
    )
    return left, right, tuple(designs[index] for index in active)


def _certificate(
    counts: tuple[Any, ...],
    designs: tuple[Any, ...],
    vertices: tuple[tuple[Any, ...], ...],
    gram: Any,
    budget: int,
) -> tuple[Any, Any, tuple[Any, ...]]:
    left, right, observed = _action_means(counts, designs, vertices)
    mixed = tuple((a + b) / 2 for a, b in zip(left, right, strict=True))
    covariance, weights = _fit(mixed, observed)
    value = sp.trace(gram * covariance)
    metric = covariance * gram * covariance
    max_sensitivity = budget * max(
        sp.trace(metric * design.T * ((a + b) / 2).inv() * design)
        for a, b, design in zip(*vertices, designs, strict=True)
    )
    assert max_sensitivity >= value
    upper = max(_risk(left, weights, gram), _risk(right, weights, gram))
    return value**2 / max_sensitivity, upper, weights


def main() -> None:
    half = sp.S.Half
    designs = tuple(sp.Matrix([row]) for row in ((1, 0), (0, 1), (half, half)))
    vertices = tuple(
        tuple(sp.diag(value) for value in entry) for entry in ((1, 3, 2), (3, 1, 2))
    )
    gram = sp.Matrix(
        [[sp.Rational(1, 3), sp.Rational(1, 6)], [sp.Rational(1, 6), sp.Rational(1, 3)]]
    )
    budget = 11
    uncertain_counts = (
        sp.Rational(3 * budget, 5),
        sp.Rational(2 * budget, 5),
        sp.S.Zero,
    )
    lower, upper, _ = _certificate(uncertain_counts, designs, vertices, gram, budget)

    optimum_counts = (budget * half, budget * half, sp.S.Zero)
    exact_lower, exact_upper, weights = _certificate(
        optimum_counts, designs, vertices, gram, budget
    )
    assert lower < exact_lower == exact_upper == sp.Rational(8, 3 * budget) < upper
    print(f"trial_lower={lower} trial_upper={upper} exact_fractional={exact_upper}")

    alpha = 1 - sp.Rational(2, budget)
    rounded = tuple(sp.ceiling(alpha * count) for count in optimum_counts)
    assert sum(rounded) <= budget
    left, right, _ = _action_means(rounded, designs, vertices)
    direct_upper = max(_risk(left, weights, gram), _risk(right, weights, gram))
    assert direct_upper <= exact_upper / alpha

    integer_bounds = []
    for first in range(budget + 1):
        for second in range(budget - first + 1):
            counts = (first, second, budget - first - second)
            if sum(count > 0 for count in counts) < 2:
                continue
            left, right, observed = _action_means(counts, designs, vertices)
            lower, upper, _ = _minimax_bounds(left, right, observed, gram)
            integer_bounds.append((lower, upper))
    integer_lower = min(lower for lower, _ in integer_bounds)
    integer_upper = min(upper for _, upper in integer_bounds)
    assert exact_lower <= integer_lower <= integer_upper <= direct_upper
    print(
        f"budget={budget} rounded_counts={rounded} rounded_upper={direct_upper} "
        f"integer_lower={float(integer_lower):.9g} integer_upper={float(integer_upper):.9g}"
    )


if __name__ == "__main__":
    main()
