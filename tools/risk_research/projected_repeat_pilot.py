"""Compare pilot-based choices of reset and repeat counts."""

from __future__ import annotations

import argparse
from collections.abc import Callable

import numpy as np  # type: ignore[import-not-found,unused-ignore]
import scipy.stats  # type: ignore[import-not-found,import-untyped,unused-ignore]
import sympy as sp

from tools.risk_research.projected_chart_pipeline_benchmark import covariance
from tools.risk_research.projected_moment_pilots import Array
from tools.risk_research.projected_noise_calibration import residual_model

DESIGNS = ((1, 1), (1, 2), (1, 3), (2, 1), (2, 2), (3, 1))
RESET_COST = 1
TOTAL_VARIANCE = 0.12**2
PILOT_COST_PER_COORDINATE = 2 * (2 + RESET_COST)


def model() -> Callable[[Array, Array], Array]:
    """Compile information for the order-seven residual and each candidate design."""
    orders, residual, tilt, noise = residual_model(7)
    variance = sp.Symbol("variance", nonnegative=True)
    polynomial = residual * covariance(sp.sqrt(variance), orders, ()) * residual.T
    coefficient_matrices = np.array(
        [
            np.array(
                polynomial.applyfunc(
                    lambda a, degree=k: sp.Poly(a, variance).nth(degree)
                ),
                dtype=float,
            )
            for k in range(max(orders) + 1)
        ]
    )
    g, j = np.array(tilt, dtype=float)[:, 0], np.array(noise, dtype=float)[:, 0]
    jj = np.outer(j, j)

    def information(shared: Array, independent: Array) -> Array:
        values = []
        for resets, repeats in DESIGNS:
            w = (shared + independent / repeats) / resets
            sigma = np.moveaxis(
                np.polynomial.polynomial.polyval(w, coefficient_matrices), -1, 0
            )
            if resets > 1:
                sigma += 2 * w[:, None, None] ** 2 * jj / (resets - 1)
            solved_g = np.linalg.solve(
                sigma, np.broadcast_to(g, sigma.shape[:2])[..., None]
            )[..., 0]
            info = solved_g @ g
            if resets == 1:
                solved_j = np.linalg.solve(
                    sigma, np.broadcast_to(j, sigma.shape[:2])[..., None]
                )[..., 0]
                info -= (solved_g @ j) ** 2 / (solved_j @ j)
            values.append(info / (resets * (repeats + RESET_COST)))
        return np.column_stack(values)

    return information


def pilot(
    rng: np.random.Generator,
    coordinates: int,
    replicates: int,
    shared: float,
    independent: float,
) -> tuple[Array, Array, Array, Array, Array, Array]:
    """Draw pilot variance estimates and a simultaneous confidence rectangle."""
    variance = (
        independent * rng.chisquare(2 * coordinates, replicates) / (2 * coordinates)
    )
    mean_variance = (
        (shared + independent / 2)
        * rng.chisquare(coordinates, replicates)
        / coordinates
    )
    degrees = np.array([2 * coordinates, coordinates])
    quantiles = scipy.stats.chi2.ppf(np.array([0.0125, 0.9875])[:, None], degrees)
    lower = np.column_stack((variance, mean_variance)) * degrees / quantiles[1]
    upper = np.column_stack((variance, mean_variance)) * degrees / quantiles[0]
    return (
        np.maximum(0, mean_variance - variance / 2),
        variance,
        np.maximum(0, lower[:, 1] - upper[:, 0] / 2),
        lower[:, 0],
        np.maximum(0, upper[:, 1] - lower[:, 0] / 2),
        upper[:, 0],
    )


def comparison(
    information: Callable[[Array, Array], Array],
    budget: int,
    coordinates: int,
    shared_fraction: float,
    seed: int,
    replicates: int,
) -> tuple[float, float, float, float]:
    """Return relative oracle efficiencies and empirical coverage."""
    shared = TOTAL_VARIANCE * shared_fraction
    independent = TOTAL_VARIANCE - shared
    actual = information(np.array([shared]), np.array([independent]))[0]
    estimates, within, low_s, low_i, high_s, high_i = pilot(
        np.random.default_rng(seed), coordinates, replicates, shared, independent
    )
    point = np.argmax(information(estimates, within), axis=1)
    conservative = np.argmax(information(high_s, high_i), axis=1)
    budget_factor = (budget - coordinates * PILOT_COST_PER_COORDINATE) / budget
    best = float(actual.max())
    covers = (
        (low_s <= shared)
        & (high_s >= shared)
        & (low_i <= independent)
        & (high_i >= independent)
    )
    return (
        float(actual[DESIGNS.index((2, 1))] / best),
        float(budget_factor * actual[point].mean() / best),
        float(budget_factor * actual[conservative].mean() / best),
        float(covers.mean()),
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=170141)
    parser.add_argument("--replicates", type=int, default=4096)
    args = parser.parse_args()
    if args.replicates < 1:
        parser.error("--replicates must be positive")
    information = model()
    print("budget shared pilot fixed_pair point lower_confidence coverage")
    for budget in (2048, 32768):
        for shared in (0.10, 0.50):
            for coordinates in (8, 32, 128):
                values = comparison(
                    information, budget, coordinates, shared, args.seed, args.replicates
                )
                print(
                    budget, shared, coordinates, *(f"{value:.6f}" for value in values)
                )


if __name__ == "__main__":
    main()
