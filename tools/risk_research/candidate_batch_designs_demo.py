"""Replay joint allocation with complementary rectangular designs."""

from functools import cache
from itertools import product
from typing import Any

import sympy as sp

from tools.risk_research.matrix_replicate_batches_demo import (
    _fit,
    _minimax_bounds,
    _risk,
)
from tools.risk_research.replicate_batch_budget_demo import _feasible_depths


def _balanced_depths(budget: int, opening: int, price: int) -> list[tuple[int, ...]]:
    depths: list[tuple[int, ...]] = [()]
    for groups in range(1, budget // (opening + price) + 1):
        for count in range(groups, (budget - groups * opening) // price + 1):
            depth, larger = divmod(count, groups)
            depths.append((depth,) * (groups - larger) + (depth + 1,) * larger)
    return depths


def main() -> None:
    types = (sp.Matrix([[1, 0]]), sp.Matrix([[0, 1]]), sp.Matrix([[1, 1], [1, -1]]))
    costs = ((1, 1), (2, 1), (4, 2))
    gram = sp.Matrix([[3, 1], [1, 2]])
    scenarios = (
        (
            (sp.diag(1), sp.diag(2)),
            (sp.diag(0), sp.diag(1)),
            (sp.diag(3, 2), sp.Matrix([[6, 1], [1, 8]])),
        ),
        (
            (sp.diag(0), sp.diag(1)),
            (sp.diag(2), sp.diag(3)),
            (sp.Matrix([[3, 1], [1, 3]]), sp.diag(9, 6)),
        ),
    )

    @cache
    def full_rank(active: tuple[int, ...]) -> bool:
        return (
            bool(active)
            and sp.Matrix.vstack(*(types[index] for index in active)).rank() == 2
        )

    def within_budget(allocation: tuple[tuple[int, ...], ...], budget: int) -> bool:
        return (
            sum(
                opening * len(counts) + price * sum(counts)
                for (opening, price), counts in zip(costs, allocation, strict=True)
            )
            <= budget
        )

    def batches(allocation: tuple[tuple[int, ...], ...]) -> tuple[tuple[int, int], ...]:
        return tuple(
            (kind, depth) for kind, depths in enumerate(allocation) for depth in depths
        )

    def covariances(
        plan: tuple[tuple[int, int], ...], scenario: tuple[Any, ...]
    ) -> tuple[Any, ...]:
        return tuple(
            scenario[kind][0] + scenario[kind][1] / depth for kind, depth in plan
        )

    def oracle(
        plans: list[tuple[tuple[int, int], ...]], scenario: tuple[Any, ...]
    ) -> Any:
        return min(
            sp.trace(
                gram
                * _fit(
                    covariances(plan, scenario), tuple(types[kind] for kind, _ in plan)
                )[0]
            )
            for plan in plans
        )

    print(
        "budget feasible_designs balanced_designs optimal_type_depths upper_ratio certificate_gap"
    )
    for budget in (10, 13, 16):
        exhaustive_options = [((), *_feasible_depths(budget, h, c)) for h, c in costs]
        balanced_options = [_balanced_depths(budget, h, c) for h, c in costs]
        feasible, balanced = (
            [
                batches(allocation)
                for allocation in product(*options)
                if within_budget(allocation, budget)
                and full_rank(tuple(i for i, counts in enumerate(allocation) if counts))
            ]
            for options in (exhaustive_options, balanced_options)
        )
        benchmarks = tuple(oracle(balanced, scenario) for scenario in scenarios)
        assert benchmarks == tuple(oracle(feasible, scenario) for scenario in scenarios)

        bounds = {}
        for plan in feasible:
            responses = tuple(types[kind] for kind, _ in plan)
            left, right = (
                tuple(cov / value for cov in covariances(plan, scenario))
                for value, scenario in zip(benchmarks, scenarios, strict=True)
            )
            bounds[plan] = _minimax_bounds(left, right, responses, gram)
        best = min(balanced, key=lambda plan: bounds[plan][1])
        _, upper, weights = bounds[best]
        lower = min(lower for lower, _, _ in bounds.values())
        assert 0 <= upper - lower <= sp.Rational(1, 10**7)
        assert {kind for kind, _ in best} >= {0, 1}
        same_geometry = min(
            lower
            for plan, (lower, _, _) in bounds.items()
            if len({kind for kind, _ in plan}) == 1
        )
        assert upper < same_geometry

        for share in (sp.Rational(1, 4), sp.Rational(1, 2), sp.Rational(3, 4)):
            interior = tuple(
                (share * s + (1 - share) * t, share * v + (1 - share) * w)
                for (s, v), (t, w) in zip(*scenarios, strict=True)
            )
            assert _risk(covariances(best, interior), weights, gram) <= upper * oracle(
                feasible, interior
            )
        print(
            f"{budget} {len(feasible)} {len(balanced)} {best} {float(upper):.9g} {float(upper - lower):.3g}"
        )


if __name__ == "__main__":
    main()
