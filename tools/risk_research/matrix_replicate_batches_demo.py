"""Replay exact minimax bounds for nonproportional batch covariances."""

from typing import Any

import sympy as sp

from tools.risk_research.replicate_batch_budget_demo import _feasible_depths


def _fit(covariances: tuple[Any, ...]) -> tuple[Any, tuple[Any, ...]]:
    inverses = tuple(covariance.inv() for covariance in covariances)
    covariance = sum(inverses, sp.zeros(2)).inv()
    return covariance, tuple(covariance * precision for precision in inverses)


def _batch_covariances(
    counts: tuple[int, ...], pair: tuple[Any, Any]
) -> tuple[Any, ...]:
    shared, independent = pair
    return tuple(shared + independent / depth for depth in counts)


def _risk(covariances: tuple[Any, ...], weights: tuple[Any, ...], gram: Any) -> Any:
    covariance = sum(
        (
            weight * cov * weight.T
            for cov, weight in zip(covariances, weights, strict=True)
        ),
        sp.zeros(2),
    )
    return sp.trace(gram * covariance)


def _oracle(options: list[tuple[int, ...]], pair: tuple[Any, Any], gram: Any) -> Any:
    return min(
        sp.trace(gram * _fit(_batch_covariances(counts, pair))[0]) for counts in options
    )


def _ratio_bounds(
    counts: tuple[int, ...],
    pairs: tuple[tuple[Any, Any], tuple[Any, Any]],
    oracle: tuple[Any, Any],
    gram: Any,
) -> tuple[Any, Any, tuple[Any, ...]]:
    left, right = (
        tuple(cov / benchmark for cov in _batch_covariances(counts, pair))
        for pair, benchmark in zip(pairs, oracle, strict=True)
    )

    def solve(mixing: Any) -> tuple[Any, Any, tuple[Any, ...]]:
        mixed = tuple(
            mixing * a + (1 - mixing) * b for a, b in zip(left, right, strict=True)
        )
        _, weights = _fit(mixed)
        assert sum(weights, sp.zeros(2)) == sp.eye(2)
        return _risk(left, weights, gram), _risk(right, weights, gram), weights

    risk_left, risk_right, weights = solve(sp.S.Zero)
    if risk_left <= risk_right:
        return risk_right, risk_right, weights
    risk_left, risk_right, weights = solve(sp.S.One)
    if risk_left >= risk_right:
        return risk_left, risk_left, weights

    lo, hi = sp.S.Zero, sp.S.One
    for _ in range(28):
        mixing = (lo + hi) / 2
        risk_left, risk_right, weights = solve(mixing)
        if risk_left > risk_right:
            lo = mixing
        else:
            hi = mixing
    return (
        mixing * risk_left + (1 - mixing) * risk_right,
        max(risk_left, risk_right),
        weights,
    )


def main() -> None:
    gram = sp.Matrix([[3, 1], [1, 2]])
    left = (sp.diag(0, 2), sp.Matrix([[3, 1], [1, 1]]))
    right = (sp.Matrix([[2, -1], [-1, 1]]), sp.diag(1, 4))
    pairs = (left, right)
    opening, price = 3, 2
    print("budget feasible_allocations optimal_depths upper_ratio certificate_gap")
    for budget in (12, 17, 23):
        feasible = list(_feasible_depths(budget, opening, price))
        balanced = []
        for groups in range(1, budget // (opening + price) + 1):
            depth, larger = divmod((budget - groups * opening) // price, groups)
            balanced.append((depth,) * (groups - larger) + (depth + 1,) * larger)
        oracle = (_oracle(balanced, left, gram), _oracle(balanced, right, gram))
        assert oracle == (_oracle(feasible, left, gram), _oracle(feasible, right, gram))
        bounds = {
            counts: _ratio_bounds(counts, pairs, oracle, gram) for counts in feasible
        }
        counts = min(balanced, key=lambda depths: bounds[depths][1])
        _, upper, weights = bounds[counts]
        lower = min(lower for lower, _, _ in bounds.values())
        assert 0 <= upper - lower <= sp.Rational(1, 10**7)

        for mix in (sp.Rational(1, 4), sp.Rational(1, 2), sp.Rational(3, 4)):
            shared = mix * left[0] + (1 - mix) * right[0]
            independent = mix * left[1] + (1 - mix) * right[1]
            interior = (shared, independent)
            ratio = _risk(
                _batch_covariances(counts, interior), weights, gram
            ) / _oracle(feasible, interior, gram)
            assert ratio <= upper
        print(
            f"{budget} {len(feasible)} {counts} {float(upper):.9g} {float(upper - lower):.3g}"
        )


if __name__ == "__main__":
    main()
