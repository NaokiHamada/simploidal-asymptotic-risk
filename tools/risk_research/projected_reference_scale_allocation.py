"""Numerical allocation and hard-budget rounding for reference scale estimation."""

from __future__ import annotations

from collections import Counter
from collections.abc import Sequence
from dataclasses import dataclass
from fractions import Fraction
from importlib import import_module


@dataclass(frozen=True)
class SiteDesign:
    resets: int
    readings: int
    cost: Fraction
    variance: Fraction


def round_allocation(
    allocation: Sequence[tuple[SiteDesign, Fraction]],
    budget: Fraction,
    *,
    group_size: int = 8,
) -> dict[SiteDesign, int]:
    """Return counts of fixed-size site groups at an exact hard budget."""
    if group_size < 1:
        raise ValueError("The group size must be positive.")
    if budget < 0 or any(weight < 0 for _, weight in allocation):
        raise ValueError("Stay within a nonnegative budget with nonnegative counts.")
    if any(design.cost <= 0 or design.variance <= 0 for design, _ in allocation):
        raise ValueError("Every site design needs positive cost and variance.")
    nominal_cost = sum((design.cost * weight for design, weight in allocation), Fraction(0))
    if nominal_cost == 0:
        return {}
    scale = min(Fraction(1), budget / nominal_cost)
    result: Counter[SiteDesign] = Counter()
    remaining = Fraction(group_size)
    cheapest: SiteDesign | None = None

    for design, count in sorted(allocation, key=lambda pair: pair[0].variance):
        count *= scale
        while count > 0:
            if remaining == group_size and count >= group_size:
                whole = count // group_size
                result[design] += whole
                count -= group_size * whole
                continue
            used = min(count, remaining)
            if cheapest is None or design.cost < cheapest.cost:
                cheapest = design
            remaining -= used
            count -= used
            if remaining == 0:
                result[cheapest] += 1
                remaining = Fraction(group_size)
                cheapest = None

    return dict(result)


def _catalogue(persistent: Fraction) -> list[SiteDesign]:
    designs = [
        SiteDesign(
            resets,
            readings,
            Fraction(resets * (1 + readings)),
            persistent + (Fraction(1, 4) + Fraction(3, readings)) / resets,
        )
        for resets in range(2, 257)
        for readings in range(1, 9)
    ]
    designs.sort(key=lambda design: (design.variance, design.cost))
    frontier: list[SiteDesign] = []
    for design in designs:
        if not frontier or design.cost < frontier[-1].cost:
            frontier.append(design)
    return frontier


def _solve(
    catalogue: Sequence[SiteDesign], budget: Fraction
) -> tuple[float, float, float, int]:
    np = import_module("numpy")
    optimize = import_module("scipy.optimize")
    cost = np.asarray([float(design.cost) for design in catalogue])
    variance = np.asarray([float(design.variance) for design in catalogue])
    size = float(budget)
    scale_grid = [1.0]
    minimum_scale = 1 / (1 + size / float(min(cost)))
    while scale_grid[-1] > minimum_scale:
        scale_grid.append(scale_grid[-1] / 1.12)
    t = np.asarray(scale_grid)

    weights = np.minimum(1, (t[:, None] / variance[None, :]) ** 2)
    matrix = np.column_stack((-weights * size / cost, t))
    budget_row = np.append(np.ones(len(catalogue)), 0.0)
    objective = np.append(np.zeros(len(catalogue)), -1.0)
    result = optimize.linprog(
        objective,
        A_ub=np.vstack((matrix, budget_row)),
        b_ub=np.ones(t.size + 1),
        bounds=(0, None),
        method="highs",
    )
    if not result.success:
        raise RuntimeError(result.message)

    allocation = [
        (design, Fraction(str(max(0.0, share) * size / price)))
        for design, share, price in zip(catalogue, result.x[:-1], cost, strict=True)
    ]
    rounded = round_allocation(allocation, budget)
    rounded_counts = np.asarray([rounded.get(design, 0) for design in catalogue])
    adaptive = np.max(t / (1 + np.max(weights * size / cost, axis=1)))
    fractional = 1 / float(result.x[-1])
    after_rounding = np.max(t / (1 + weights @ rounded_counts))
    return float(adaptive), fractional, float(after_rounding), sum(rounded.values())


def main() -> None:
    print("persistent_var budget adaptive_proxy fractional_proxy rounded_proxy groups")
    for persistent in (Fraction(0), Fraction(1, 64), Fraction(1, 4)):
        catalogue = _catalogue(persistent)
        for budget in (4_096, 65_536, 1_048_576):
            adaptive, fractional, rounded, groups = _solve(catalogue, Fraction(budget))
            print(
                persistent, budget, f"{adaptive:.6g}", f"{fractional:.6g}",
                f"{rounded:.6g}", groups,
            )


if __name__ == "__main__":
    main()
