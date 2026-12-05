"""Exact information and calibration allocation for a local projected-tilt test."""

from __future__ import annotations

from typing import Any

import sympy as sp

from tools.risk_research.projected_chart_pipeline_benchmark import covariance
from tools.risk_research.projected_density_diagnostic import (
    BASE_ORDERS,
    marginal_jacobian,
    tilt_derivative,
)
from tools.risk_research.projected_moment_benchmark import CHARTS, R, X, integrate

PROJECTED_SD = R(3, 25)


def variance_tangent(orders: tuple[int, ...]) -> Any:
    """Differentiate the marginal moments in the true noise variance."""
    return sp.Matrix(
        [
            sum(
                k * (k - 1) * integrate(X ** (k - 2), lo, hi, mass) / 2
                for lo, hi, mass, _ in CHARTS
            )
            if k >= 2
            else 0
            for k in orders
        ]
    )


def residual_model(last_order: int) -> tuple[tuple[int, ...], Any, Any, Any]:
    """Return the moment orders, residual map, tilt and noise directions."""
    orders = tuple(range(1, last_order + 1))
    jacobian = marginal_jacobian(orders)
    residual = (-jacobian[BASE_ORDERS:, :] * jacobian[:BASE_ORDERS, :].inv()).row_join(
        sp.eye(last_order - BASE_ORDERS)
    )
    tilt = residual * tilt_derivative(orders)[:last_order, :]
    noise = residual * variance_tangent(orders)
    return orders, residual, tilt, noise


def components(
    last_order: int, group_size: int, projected_sd: Any = PROJECTED_SD
) -> tuple[Any, Any, Any]:
    """Return information off and along the noise tangent, and the relative cost."""
    orders, residual, tilt, noise = residual_model(last_order)
    precision = (residual * covariance(projected_sd, orders, ()) * residual.T).inv()
    known = (tilt.T * precision * tilt)[0]
    tangent_size = (noise.T * precision * noise)[0]
    along = (tilt.T * precision * noise)[0] ** 2 / tangent_size if tangent_size else 0
    relative_cost = 2 * projected_sd**4 * R(group_size, group_size - 1) * tangent_size
    return known - along, along, relative_cost


def best_calibration_fraction(
    perpendicular: float, parallel: float, cost: float
) -> float:
    """Solve the strictly concave interior budget problem when it is active."""
    if cost == 0 or parallel <= cost * perpendicular:
        return 0.0

    def derivative(fraction: float) -> float:
        denominator = cost + (1 - cost) * fraction
        numerator = cost - 2 * cost * fraction - (1 - cost) * fraction**2
        return -perpendicular + parallel * numerator / denominator**2

    low, high = 0.0, 1.0
    for _ in range(54):
        mid = (low + high) / 2
        if derivative(mid) > 0:
            low = mid
        else:
            high = mid
    return (low + high) / 2


def optimal_repeats(
    last_order: int, projected_sd: Any = PROJECTED_SD
) -> tuple[int, Any]:
    """Find and certify the best common repeat size, including one."""
    orders, residual, tilt, noise = residual_model(last_order)

    def residual_covariance(sd: Any) -> Any:
        return residual * covariance(sd, orders, ()) * residual.T

    def information(group_size: int) -> Any:
        sd = projected_sd / sp.sqrt(group_size)
        effective = (
            group_size * residual_covariance(sd)
            + 2 * projected_sd**4 / (group_size * (group_size - 1)) * noise * noise.T
        )
        return (tilt.T * effective.inv() * tilt)[0]

    no_repeats = components(last_order, 2, projected_sd)[0]
    best_size, best_info = max(
        ((1, no_repeats), (2, information(2))), key=lambda candidate: candidate[1]
    )
    noiseless = (tilt.T * residual_covariance(0).inv() * tilt)[0]
    for group_size in range(3, int(noiseless / best_info) + 1):
        candidate = information(group_size)
        if candidate > best_info:
            best_size, best_info = group_size, candidate
    return best_size, best_info


def main() -> None:
    print(
        "maximum_order known_variance unknown_variance optimal_pair_fraction calibrated_information"
    )
    for order in (6, 7, 9, 10):
        perpendicular, parallel, cost = (float(value) for value in components(order, 2))
        fraction = best_calibration_fraction(perpendicular, parallel, cost)
        calibrated = (
            (1 - fraction)
            * (perpendicular + parallel * fraction / (fraction + cost * (1 - fraction)))
            if fraction
            else perpendicular
        )
        print(
            order,
            f"{perpendicular + parallel:.8f}",
            f"{perpendicular:.8f}",
            f"{fraction:.6f}",
            f"{calibrated:.8f}",
        )
    print("maximum_order optimal_repeat_size repeat_information")
    for order in (6, 7, 9, 10):
        group_size, information = optimal_repeats(order)
        print(order, group_size, f"{float(information):.8f}")


if __name__ == "__main__":
    main()
