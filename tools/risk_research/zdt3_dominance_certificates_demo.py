"""Compare equal-cost dominance certificates on the ZDT3 Pareto slice."""

from __future__ import annotations

from collections.abc import Callable
from dataclasses import dataclass
from importlib import import_module
from math import cos, isclose, pi, sin, sqrt
from typing import Any

BUDGETS = (33, 65, 129, 257, 513)
EFFICIENCY_TOLERANCE = 0.025


@dataclass(frozen=True)
class Interval:
    left: float
    right: float
    right_value: float
    lower: float
    prefix_upper: float
    lipschitz: float

    @property
    def dominated(self) -> bool:
        return self.lower > self.prefix_upper


def _zdt3_slice(s: float) -> float:
    coordinate = s * s
    return 1 - s - coordinate * sin(10 * pi * coordinate)


def _lipschitz(right: float) -> float:
    return 1 + 2 * right + 20 * pi * right**3


def _intervals(points: dict[float, float]) -> list[Interval]:
    ordered = sorted(points.items())
    prefix = ordered[0][1]
    cells = []
    for (left, left_value), (right, right_value) in zip(ordered[:-1], ordered[1:], strict=True):
        prefix = min(prefix, left_value)
        lipschitz = _lipschitz(right)
        lower = (left_value + right_value - lipschitz * (right - left)) / 2
        cells.append(Interval(left, right, right_value, lower, prefix, lipschitz))
    return cells


def _query(policy: str, budget: int, evaluate: Callable[[float], float]) -> dict[float, float]:
    points = {0.0: evaluate(0.0), 1.0: evaluate(1.0)}
    if policy in ("uniform_s", "uniform_t"):
        for i in range(1, budget - 1):
            fraction = i / (budget - 1)
            point = sqrt(fraction) if policy == "uniform_t" else fraction
            points[point] = evaluate(point)
    else:
        for _ in range(budget - 2):
            cell = max(
                (cell for cell in _intervals(points) if not cell.dominated),
                key=lambda cell: cell.lipschitz * (cell.right - cell.left),
            )
            center = (cell.left + cell.right) / 2
            points[center] = evaluate(center)
    return points


def _reference(np: Any, scipy: Any) -> list[tuple[float, float]]:
    # Derivatives and critical points are used only to score the query policies.
    def derivative(t: float) -> float:
        return -1 / (2 * sqrt(t)) - sin(10 * pi * t) - 10 * pi * t * cos(10 * pi * t)

    grid = np.linspace(1e-12, 1, 8_193)
    critical = [0.0]
    for left, right in zip(grid[:-1], grid[1:], strict=True):
        if derivative(left) * derivative(right) < 0:
            critical.append(float(scipy.brentq(derivative, left, right)))
    critical.append(1.0)
    reference = []
    best = _zdt3_slice(0.0)
    for left, right in zip(critical[:-1], critical[1:], strict=True):
        first, last = _zdt3_slice(sqrt(left)), _zdt3_slice(sqrt(right))
        if last < best:
            start = float(scipy.brentq(lambda t: _zdt3_slice(sqrt(t)) - best, left, right)) if first > best else left
            reference.append((start, right))
            best = last
    assert len(reference) == 5
    return reference


def _overlap(first: tuple[float, float], second: tuple[float, float]) -> float:
    return max(0.0, min(first[1], second[1]) - max(first[0], second[0]))


def _score(points: dict[float, float], reference: list[tuple[float, float]]) -> tuple[float, int, int]:
    cells = _intervals(points)
    certificates = [(cell.left**2, cell.right**2) for cell in cells if cell.dominated]
    for certificate in certificates:
        assert all(_overlap(certificate, chart) <= 1e-9 for chart in reference)
    true_gap_length = 1 - sum(right - left for left, right in reference)
    certified_length = sum(right - left for left, right in certificates)
    internal_gaps = [(left[1], right[0]) for left, right in zip(reference[:-1], reference[1:], strict=True)]
    detected = sum(any(_overlap(gap, interval) > 0 for interval in certificates) for gap in internal_gaps)
    prefix_lower = points[0.0]
    represented = {0}
    for cell in cells:
        if not cell.dominated:
            prefix_lower = min(prefix_lower, cell.lower)
        if cell.right_value - prefix_lower <= EFFICIENCY_TOLERANCE:
            for index, (left, right) in enumerate(reference):
                if left < cell.right**2 <= right:
                    represented.add(index)
    return certified_length / true_gap_length, detected, len(represented)


def _level_schedule(reference: list[tuple[float, float]]) -> None:
    points = {0.0: _zdt3_slice(0.0), 1.0: _zdt3_slice(1.0)}
    print("dyadic_depth uniform_calls pruned_calls certified_dominated_share")
    for depth in range(1, 10):
        for cell in _intervals(points):
            if not cell.dominated:
                point = (cell.left + cell.right) / 2
                points[point] = _zdt3_slice(point)
        if depth >= 5:
            certified, _, _ = _score(points, reference)
            full = _query("uniform_s", 2**depth + 1, _zdt3_slice)
            full_certified, _, _ = _score(full, reference)
            assert isclose(certified, full_certified, abs_tol=1e-10)
            print(depth, len(full), len(points), f"{certified:.5f}")


def main() -> None:
    np = import_module("numpy")
    scipy = import_module("scipy.optimize")
    front = _reference(np, scipy)
    assert front[1][0] < 0.2 < front[1][1]
    assert 0.2 * _zdt3_slice(0) + 0.8 * _zdt3_slice(0.5) < _zdt3_slice(sqrt(0.2))
    print("Pareto input intervals", ", ".join(f"[{left:.6f},{right:.6f}]" for left, right in front))
    print("budget design certified_dominated_share gaps_with_certificates components_with_verified_queries")
    for budget in BUDGETS:
        for policy in ("uniform_t", "uniform_s", "adaptive"):
            evaluations = 0

            def oracle(s: float) -> float:
                nonlocal evaluations
                evaluations += 1
                return _zdt3_slice(s)

            points = _query(policy, budget, oracle)
            assert len(points) == evaluations == budget
            certified, gaps, represented = _score(points, front)
            print(budget, policy, f"{certified:.5f}", gaps, represented)
    _level_schedule(front)


if __name__ == "__main__":
    main()
