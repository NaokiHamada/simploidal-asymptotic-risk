"""Check finite rejection rates for the local projected-tilt diagnostic."""

from __future__ import annotations

import argparse
from math import sqrt
from statistics import NormalDist

import numpy as np  # type: ignore[import-not-found,unused-ignore]

from tools.risk_research.projected_chart_inverse_experiment import (
    marginal_equations,
    solve_support,
)
from tools.risk_research.projected_chart_pipeline_benchmark import covariance
from tools.risk_research.projected_density_diagnostic import (
    BASE_ORDERS,
    marginal_jacobian,
    tilt_derivative,
)
from tools.risk_research.projected_moment_benchmark import R
from tools.risk_research.projected_moment_pilots import Array, draw_statistics

TOP_ORDERS = (6, 7, 9)


def reference_weights() -> list[Array]:
    """Calculate oracle null standardization for each diagnostic."""
    orders = tuple(range(1, max(TOP_ORDERS) + 1))
    jacobian = np.array(marginal_jacobian(orders), dtype=float)
    derivative = np.array(tilt_derivative(orders), dtype=float)[: len(orders), 0]
    sigma = np.array(covariance(R(3, 25), orders, ()), dtype=float)
    low_inverse = np.linalg.inv(jacobian[:BASE_ORDERS])
    weights = []
    for last in TOP_ORDERS:
        remainder = np.column_stack(
            (-jacobian[BASE_ORDERS:last] @ low_inverse, np.eye(last - BASE_ORDERS))
        )
        signal = remainder @ derivative[:last]
        omega = remainder @ sigma[:last, :last] @ remainder.T
        contrast = np.linalg.solve(omega, signal)
        weights.append(contrast / sqrt(float(signal @ contrast)))
    return weights


def extra_means(theta: Array) -> Array:
    """Predict extra marginal orders for the fitted two-interval model."""
    a, b, c, d, mass = theta
    powers = np.arange(BASE_ORDERS + 2, max(TOP_ORDERS) + 2)
    first = mass * (b**powers - a**powers) / ((b - a) * powers)
    second = (1 - mass) * (d**powers - c**powers) / ((d - c) * powers)
    return np.asarray(first + second, dtype=np.float64)


def compare(
    rows: int, tilt: float, seed: int, replicates: int, weights: list[Array]
) -> tuple[float, Array]:
    """Return the numerical failure fraction and rejection rates on all clouds."""
    rng = np.random.default_rng(seed)
    means, jacobian = marginal_equations()
    rejections = np.zeros(len(weights))
    failures = 0
    critical = NormalDist().inv_cdf(0.975)
    for start in range(0, replicates, 24):
        powers, _ = draw_statistics(
            rng, rows, min(24, replicates - start), tilt, max(TOP_ORDERS) + 1
        )
        for averages in powers[:, :, 1:].mean(axis=1):
            theta, accepted = solve_support(averages[:BASE_ORDERS], means, jacobian)
            if not accepted:
                failures += 1
                continue
            residual = averages[BASE_ORDERS:] - extra_means(theta)
            scores = [sqrt(rows) * float(w @ residual[: len(w)]) for w in weights]
            rejections += np.abs(scores) > critical
    return failures / replicates, rejections / replicates


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=161803)
    parser.add_argument("--replicates", type=int, default=512)
    args = parser.parse_args()
    if args.replicates < 1:
        parser.error("--replicates must be positive")
    weights = reference_weights()
    print("rows tilt solve_failures reject_up_to_6 reject_up_to_7 reject_up_to_9")
    for rows in (2048, 8192, 32768):
        for tilt in (0.0, 0.15):
            failures, rejections = compare(
                rows, tilt, args.seed, args.replicates, weights
            )
            print(rows, tilt, f"{failures:.6f}", *(f"{v:.6f}" for v in rejections))


if __name__ == "__main__":
    main()
