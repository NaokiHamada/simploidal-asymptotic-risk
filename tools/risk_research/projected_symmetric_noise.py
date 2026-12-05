"""Price unknown symmetric noise cumulants and calibration from pairs."""

from __future__ import annotations

from math import comb, factorial
from typing import Any

import sympy as sp

from tools.risk_research.projected_chart_pipeline_benchmark import covariance
from tools.risk_research.projected_moment_benchmark import CHARTS, X, integrate
from tools.risk_research.projected_noise_calibration import PROJECTED_SD, residual_model


def cumulant_tangents(orders: tuple[int, ...], levels: tuple[int, ...]) -> Any:
    """Return derivatives in each even cumulant at Gaussian reference."""
    moments = {
        k: sum(integrate(X**k, lo, hi, mass) for lo, hi, mass, _ in CHARTS)
        for k in range(max(orders) + 1)
    }
    return sp.Matrix(
        [
            [
                comb(k, level) * moments[k - level] if k >= level else 0
                for level in levels
            ]
            for k in orders
        ]
    )


def invariant_information(tilt: Any, tangent: Any, sigma: Any) -> Any:
    """Project the tilt off the nuisance column space in the covariance norm."""
    precision = sigma.inv()
    known = (tilt.T * precision * tilt)[0]
    _, pivots = tangent.rref()
    if not pivots:
        return known
    independent = tangent[:, list(pivots)]
    cross = independent.T * precision * tilt
    removed = (cross.T * (independent.T * precision * independent).inv() * cross)[0]
    return known - removed


def comparison(last_order: int) -> tuple[Any, Any, Any, Any]:
    """Compare unknown cumulants with and without calibration using pair halves."""
    orders, residual, tilt, _ = residual_model(last_order)
    levels = tuple(range(2, last_order + 1, 2))
    tangent = residual * cumulant_tangents(orders, levels)
    singleton = residual * covariance(PROJECTED_SD, orders, ()) * residual.T
    variances = [
        invariant_information(tilt, tangent[:, :count], singleton)
        for count in (1, 2, len(levels))
    ]
    projected_pair_sd = PROJECTED_SD / sp.sqrt(2)
    paired = residual * covariance(projected_pair_sd, orders, ()) * residual.T
    calibrator = sp.diag(*(factorial(k) * projected_pair_sd ** (2 * k) for k in levels))
    combined = paired + tangent * calibrator * tangent.T
    calibrated = (tilt.T * combined.inv() * tilt)[0] / 2
    return *variances, calibrated


def main() -> None:
    print("max_order variance_unknown plus_fourth all_even_unknown calibrated_pairs")
    for order in (6, 7, 8, 9, 10):
        print(order, *(f"{float(value):.8f}" for value in comparison(order)))


if __name__ == "__main__":
    main()
