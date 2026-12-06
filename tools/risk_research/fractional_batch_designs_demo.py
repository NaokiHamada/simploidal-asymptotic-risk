"""Check support reduction and budget rounding using exact arithmetic."""

from itertools import pairwise
from typing import Any

import sympy as sp

from tools.risk_research.matrix_replicate_batches_demo import _minimax_bounds


def _compress(columns: Any, original: tuple[Any, ...]) -> tuple[Any, ...]:
    weights = list(original)
    active = [index for index, weight in enumerate(weights) if weight > 0]
    while len(active) > columns.rows:
        direction = columns[:, active].nullspace()[0]
        step = min(
            weights[index] / value
            for index, value in zip(active, direction, strict=True)
            if value > 0
        )
        for index, value in zip(active, direction, strict=True):
            weights[index] -= step * value
        active = [index for index in active if weights[index] > 0]
    assert columns * sp.Matrix(weights) == columns * sp.Matrix(original)
    return tuple(weights)


def _check_spatial_grid() -> None:
    sites = (sp.Rational(1, 9), sp.Rational(4, 9), sp.Rational(8, 9))
    left = tuple(sp.diag(value) for value in (1, 2, 3))
    right = tuple(sp.diag(value) for value in (3, 2, 1))
    gram = sp.eye(2)
    designs = tuple(sp.Matrix([[1 - site, site]]) for site in sites)
    _, original, _ = _minimax_bounds(left, right, designs, gram)

    for resolution in (256, 1024):
        grid = tuple(
            sp.Rational(sp.floor(resolution * site + sp.S.Half), resolution)
            for site in sites
        )
        grid_designs = tuple(sp.Matrix([[1 - site, site]]) for site in grid)
        _, rounded, _ = _minimax_bounds(left, right, grid_designs, gram)
        # Costs 2, 3 and 4 give B=9 and d_min=2. Use M_F=1 and L_F<=2.
        delta = sp.Rational(1, 2 * resolution)
        eta = 18 * delta
        bound = original / (1 - eta * original)
        assert rounded <= bound

        for step in range(9):
            mixing = sp.Rational(step, 8)
            variances = tuple(
                mixing * a + (1 - mixing) * b for a, b in zip(left, right, strict=True)
            )
            change = sum(
                (
                    new.T * cov.inv() * new - old.T * cov.inv() * old
                    for cov, old, new in zip(
                        variances, designs, grid_designs, strict=True
                    )
                ),
                sp.zeros(2),
            )
            assert (eta * sp.eye(2) + change).is_positive_semidefinite
            assert (eta * sp.eye(2) - change).is_positive_semidefinite
        print(
            f"grid_resolution={resolution} ratio={float(rounded):.9g} "
            f"grid_bound={float(bound):.9g}"
        )


def main() -> None:
    sites = ((1, 0), (0, 1), (1, 1), (1, -1), (1, 2), (1, -2), (2, 1), (2, -1))
    costs = (3, 5, 4, 4, 5, 5, 7, 7)
    left = (2, 3, 2, 4, 3, 5, 4, 6)
    right = (2, 3, 4, 2, 5, 3, 6, 4)
    gram = sp.eye(2)
    budget = 120
    actions = tuple(sp.Matrix([site]).T * sp.Matrix([site]) for site in sites)
    original = (sp.Rational(1, len(sites)),) * len(sites)

    def per_cost(mix: Any) -> tuple[Any, ...]:
        return tuple(
            matrix / (cost * (mix * a + (1 - mix) * b))
            for matrix, cost, a, b in zip(actions, costs, left, right, strict=True)
        )

    def info(shares: tuple[Any, ...], mix: Any) -> Any:
        return budget * sum(
            (
                share * matrix
                for share, matrix in zip(shares, per_cost(mix), strict=True)
            ),
            sp.zeros(2),
        )

    midpoint = sp.Rational(1, 2)
    reference = info(original, midpoint)
    inverse = reference.inv()
    metric = inverse * gram * inverse
    derivatives = tuple(
        -matrix * sp.Rational(a - b, cost) / (midpoint * a + (1 - midpoint) * b) ** 2
        for matrix, cost, a, b in zip(actions, costs, left, right, strict=True)
    )
    columns = sp.Matrix.hstack(
        *(
            sp.Matrix(
                [
                    1,
                    matrix[0, 0],
                    matrix[0, 1],
                    matrix[1, 1],
                    sp.trace(metric * derivative),
                ]
            )
            for matrix, derivative in zip(per_cost(midpoint), derivatives, strict=True)
        )
    )
    assert (
        sum(
            share * sp.trace(metric * derivative)
            for share, derivative in zip(original, derivatives, strict=True)
        )
        == 0
    )
    compressed = _compress(columns, original)
    assert info(compressed, midpoint) == reference
    support_cost = sum(
        cost for cost, share in zip(costs, compressed, strict=True) if share > 0
    )
    factor = 1 - sp.Rational(support_cost, budget)
    counts = tuple(
        sp.ceiling(factor * budget * share / cost)
        for cost, share in zip(costs, compressed, strict=True)
    )
    rounded_cost = sum(cost * count for cost, count in zip(costs, counts, strict=True))
    assert rounded_cost <= budget
    rounded = tuple(
        sp.Rational(cost * count, budget)
        for cost, count in zip(costs, counts, strict=True)
    )

    fractional_worst = sp.trace(gram * inverse)
    for step in range(9):
        mix = sp.Rational(step, 8)
        compressed_info = info(compressed, mix)
        rounded_info = info(rounded, mix)
        assert (rounded_info - factor * compressed_info).is_positive_semidefinite
        assert sp.trace(gram * compressed_info.inv()) <= fractional_worst
        assert sp.trace(gram * rounded_info.inv()) <= fractional_worst / factor
    active = sum(1 for share in compressed if share > 0)
    print(f"actions={len(sites)} compressed_actions={active}")
    print(f"budget={budget} support_cost={support_cost} rounded_cost={rounded_cost}")
    print(
        f"fractional_worst={fractional_worst} rounded_upper={fractional_worst / factor}"
    )

    # All scalar eigenvalues at the vertices are at least one half.
    for eigenvalue in (sp.Rational(1, 2), 1, 2, 4):
        densities = [
            1 / ((3 + 2 * depth) * (eigenvalue + sp.Rational(1, depth)))
            for depth in range(2, 13)
        ]
        assert all(a >= b for a, b in pairwise(densities))
    _check_spatial_grid()


if __name__ == "__main__":
    main()
