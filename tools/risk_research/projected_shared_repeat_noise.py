"""Raw-row information with both shared and independent repeat errors."""

from __future__ import annotations

from typing import Any

import sympy as sp

from tools.risk_research.projected_chart_pipeline_benchmark import covariance
from tools.risk_research.projected_moment_benchmark import R
from tools.risk_research.projected_noise_calibration import PROJECTED_SD, residual_model


def best_design(last_order: int, shared_fraction: Any) -> tuple[Any, int, Any]:
    """Return singleton and optimal common-size information, with the optimal size."""
    orders, residual, tilt, noise = residual_model(last_order)
    raw_variance = PROJECTED_SD**2
    shared = shared_fraction * raw_variance
    independent = raw_variance - shared

    def tilt_information(variance: Any) -> Any:
        sigma = residual * covariance(sp.sqrt(variance), orders, ()) * residual.T
        precision = sigma.inv()
        nuisance = (noise.T * precision * noise)[0]
        overlap = (tilt.T * precision * noise)[0]
        return (tilt.T * precision * tilt)[0] - overlap**2 / nuisance

    ceiling = tilt_information(shared)
    singleton = tilt_information(raw_variance)
    if ceiling == 0:
        return singleton, 1, singleton
    best_size, best_info = 1, singleton
    for k in range(2, int(ceiling / singleton) + 1):
        value = tilt_information(shared + independent / k) / k
        if value > best_info:
            best_size, best_info = k, value
    return singleton, best_size, best_info


def main() -> None:
    print(
        "max_order shared_fraction singleton_information best_common_size best_information"
    )
    for order in (6, 7, 9):
        for shared in (R(1, 10), R(1, 4), R(1, 2), R(3, 4)):
            single, group_size, best = best_design(order, shared)
            print(
                order,
                float(shared),
                f"{float(single):.8f}",
                group_size,
                f"{float(best):.8f}",
            )


if __name__ == "__main__":
    main()
