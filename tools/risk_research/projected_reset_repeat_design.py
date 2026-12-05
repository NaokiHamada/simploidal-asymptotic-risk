"""Choose an exact two-level repeat design under a fixed reset cost."""

from __future__ import annotations

from typing import Any

import sympy as sp

from tools.risk_research.projected_chart_pipeline_benchmark import covariance
from tools.risk_research.projected_moment_benchmark import R
from tools.risk_research.projected_noise_calibration import PROJECTED_SD, residual_model


def optimum(
    order: int, shared_fraction: Any, reset_cost: Any
) -> tuple[int, int, Any, Any]:
    """Return reset clusters, rows per cluster, optimum and singleton information."""
    orders, residual, tilt, noise = residual_model(order)
    total = PROJECTED_SD**2
    shared = total * shared_fraction
    independent = total - shared

    def residual_covariance(variance: Any) -> Any:
        return residual * covariance(sp.sqrt(variance), orders, ()) * residual.T

    def information(clusters: int, repeats: int) -> Any:
        cost = clusters * (repeats + reset_cost)
        variance = (shared + independent / repeats) / clusters
        sigma = residual_covariance(variance)
        if clusters > 1:
            sigma += 2 * variance**2 / (clusters - 1) * noise * noise.T
            return (tilt.T * sigma.inv() * tilt)[0] / cost
        precision = sigma.inv()
        ratio = (tilt.T * precision * noise)[0] ** 2 / (noise.T * precision * noise)[0]
        return ((tilt.T * precision * tilt)[0] - ratio) / cost

    single = information(1, 1)
    best_clusters, best_repeats, best = 1, 1, single
    two_clusters = information(2, 1)
    if two_clusters > best:
        (
            best_clusters,
            best,
        ) = 2, two_clusters
    noiseless = (tilt.T * residual_covariance(R(0)).inv() * tilt)[0]
    maximum_cost = noiseless / best
    for clusters in range(1, int(maximum_cost / (1 + reset_cost)) + 1):
        for repeats in range(1, int(maximum_cost / clusters - reset_cost) + 1):
            if (clusters, repeats) in {(1, 1), (2, 1)}:
                continue
            candidate = information(clusters, repeats)
            if candidate > best:
                best_clusters, best_repeats, best = clusters, repeats, candidate
    return best_clusters, best_repeats, best, single


def main() -> None:
    print(
        "order shared reset_cost clusters rows_per_cluster best_information singleton_information"
    )
    for order in (6, 7, 9):
        for shared in (R(1, 10), R(1, 2)):
            for cost in (R(0), R(1), R(4)):
                clusters, repeats, best, single = optimum(order, shared, cost)
                print(
                    order,
                    float(shared),
                    float(cost),
                    clusters,
                    repeats,
                    f"{float(best):.8f}",
                    f"{float(single):.8f}",
                )


if __name__ == "__main__":
    main()
