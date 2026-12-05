"""Replay continuous site-count allocation with support-validation floors."""

from __future__ import annotations

from math import sqrt


def _allocate(
    budget: float,
    costs: tuple[float, ...],
    risks: tuple[float, ...],
    floors: tuple[float, ...],
) -> tuple[float, ...]:
    floor_cost = sum(cost * floor for cost, floor in zip(costs, floors, strict=True))
    if budget < floor_cost:
        raise ValueError("The validation floors exceed the available budget.")
    if budget == floor_cost:
        return floors

    def counts(multiplier: float) -> tuple[float, ...]:
        return tuple(
            max(floor, sqrt(risk / (multiplier * cost)))
            for cost, risk, floor in zip(costs, risks, floors, strict=True)
        )

    left, right = 0.0, 1.0
    while sum(cost * count for cost, count in zip(costs, counts(right), strict=True)) > budget:
        right *= 2
    for _ in range(100):
        middle = (left + right) / 2
        used = sum(cost * count for cost, count in zip(costs, counts(middle), strict=True))
        if used > budget:
            left = middle
        else:
            right = middle
    return counts(right)


def main() -> None:
    costs = (1.0, 2.0, 5.0)
    risks = (9.0, 1.0, 4.0)
    chart_weights = (0.5, 0.3, 0.2)
    tolerance = 0.02
    required_exposure = 8.0
    floors = tuple(required_exposure * weight / tolerance for weight in chart_weights)
    print(f"costs={costs} risk_coefficients={risks} validation_floors={floors}")
    print("budget design counts objective exposure")
    for budget in (840.0, 900.0, 1_200.0, 2_400.0):
        for design, limits in (("geometry", (0.0, 0.0, 0.0)), ("joint", floors)):
            n = _allocate(budget, costs, risks, limits)
            exposure = tolerance * min(count / weight for count, weight in zip(n, chart_weights, strict=True))
            risk = sum(coefficient / count for coefficient, count in zip(risks, n, strict=True))
            count_text = ",".join(f"{count:.2f}" for count in n)
            print(f"{budget:.0f} {design} {count_text} {risk:.6f} {exposure:.4f}")


if __name__ == "__main__":
    main()
