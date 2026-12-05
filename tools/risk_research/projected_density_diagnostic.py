"""Exact local tilt diagnostics and bias correction for two uniform charts."""

from __future__ import annotations

from statistics import NormalDist
from typing import Any

import sympy as sp

from tools.risk_research.projected_chart_pipeline_benchmark import (
    MARGINAL_ORDERS,
    MIXED_ORDERS,
    covariance,
    influence_matrices,
    uniform_moment,
)
from tools.risk_research.projected_moment_benchmark import CHARTS, R, X, integrate

BASE_ORDERS = len(MARGINAL_ORDERS)


def marginal_jacobian(orders: tuple[int, ...]) -> Any:
    """Differentiate the normalized uniform support model."""
    a, b, c, d, mass = parameters = sp.symbols("a b c d mass")
    expected = sp.Matrix(
        [
            mass * uniform_moment(a, b, k) + (1 - mass) * uniform_moment(c, d, k)
            for k in orders
        ]
    )
    values = dict(zip(parameters, (*CHARTS[0][:2], *CHARTS[1][:2], CHARTS[0][2])))
    return expected.jacobian(parameters).subs(values)


def tilt_derivative(orders: tuple[int, ...]) -> Any:
    """Differentiate the per-chart common affine tilt at zero."""
    derivative = sp.zeros(len(orders) + len(MIXED_ORDERS), 1)
    for lo, hi, mass, coeffs in CHARTS:
        tilt = 2 * (X - lo) / (hi - lo) - 1
        chart = sum(value * X**j for j, value in enumerate(coeffs))
        for i, k in enumerate(orders):
            derivative[i] += integrate(X**k * tilt, lo, hi, mass)
        for i, k in enumerate(MIXED_ORDERS, len(orders)):
            derivative[i] += integrate(X**k * tilt * chart, lo, hi, mass)
    return derivative


def compare(projected_sd: Any, last_order: int) -> tuple[Any, Any, Any, Any]:
    """Return detection information, squared bias slope and both correction risks."""
    orders = tuple(range(1, last_order + 1))
    extra = len(orders) - BASE_ORDERS
    jacobian = marginal_jacobian(orders)
    residual = (
        (-jacobian[BASE_ORDERS:, :] * jacobian[:BASE_ORDERS, :].inv())
        .row_join(sp.eye(extra))
        .row_join(sp.zeros(extra, len(MIXED_ORDERS)))
    )
    marginal, mixed, gram = influence_matrices()
    shape = marginal.row_join(sp.zeros(marginal.rows, extra)).row_join(mixed)
    sigma = covariance(projected_sd, orders)
    derivative = tilt_derivative(orders)
    signal = residual * derivative
    bias = shape * derivative
    residual_covariance = residual * sigma * residual.T
    residual_precision = residual_covariance.inv()
    information = (signal.T * residual_precision * signal)[0]
    power_weight = residual_precision * signal / information
    bias_norm_sq = (bias.T * gram * bias)[0]
    cross = residual * sigma * shape.T * gram * bias / bias_norm_sq
    geometry_weight = residual_precision * cross + power_weight * (
        1 - (signal.T * residual_precision * cross)[0]
    )

    def geometry_risk(weight: Any) -> Any:
        assert (weight.T * signal)[0] == 1
        influence = shape - bias * weight.T * residual
        return sp.trace(gram * influence * sigma * influence.T)

    return (
        information,
        bias_norm_sq,
        geometry_risk(power_weight),
        geometry_risk(geometry_weight),
    )


def main() -> None:
    z = NormalDist().inv_cdf(0.975) + NormalDist().inv_cdf(0.8)
    print(
        "projected_sd order information nominal_rows bias_slope_sq test_weight_risk geometry_weight_risk"
    )
    for projected_sd in (R(0), R(3, 25)):
        for max_order in (6, 7, 9, 10):
            information, bias, test_risk, shape_risk = compare(projected_sd, max_order)
            nominal_rows = z**2 / (0.15**2 * float(information))
            print(
                f"{float(projected_sd):.2f}",
                max_order,
                f"{float(information):.8f}",
                round(nominal_rows),
                *(f"{float(value):.6f}" for value in (bias, test_risk, shape_risk)),
            )


if __name__ == "__main__":
    main()
