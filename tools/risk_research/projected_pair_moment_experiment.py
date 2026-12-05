"""Compare variance-only and symmetric-error pair calibration."""

from __future__ import annotations

import argparse
from math import comb, factorial
from typing import Any

import numpy as np  # type: ignore[import-not-found,unused-ignore]
import scipy.stats  # type: ignore[import-not-found,import-untyped,unused-ignore]
import sympy as sp

from tools.risk_research.projected_chart_inverse_experiment import (
    marginal_equations,
    solve_support,
)
from tools.risk_research.projected_chart_pipeline_benchmark import uniform_moment
from tools.risk_research.projected_moment_pilots import CHART_PARAMETERS, Array

ORDER = 7
FIT_ORDERS = 5
BINOMIAL = np.array(
    [[comb(k, j) if j <= k else 0 for j in range(ORDER + 1)] for k in range(ORDER + 1)]
)
DIFFERENCE = np.maximum(np.arange(ORDER + 1)[:, None] - np.arange(ORDER + 1), 0)
EVEN = np.diag((np.arange(ORDER + 1) % 2 == 0).astype(float))


def all_equations() -> tuple[Any, Any]:
    """Compile the means and derivatives of all selected uniform moments."""
    a, b, c, d, mass = parameters = sp.symbols("a b c d mass")
    means = sp.Matrix(
        [
            mass * uniform_moment(a, b, k) + (1 - mass) * uniform_moment(c, d, k)
            for k in range(1, ORDER + 1)
        ]
    )
    return (
        sp.lambdify(parameters, means, "numpy", cse=True),
        sp.lambdify(parameters, means.jacobian(parameters), "numpy", cse=True),
    )


def error_moments(difference_powers: Array, gaussian: bool) -> tuple[Array, Array]:
    """Return estimated error moments and their derivative in the raw moments."""
    noise = difference_powers.mean(axis=0)
    if not gaussian:
        noise[1::2] = 0
        return noise, EVEN
    variance = noise[2]
    derivative = np.zeros_like(EVEN)
    for level in range(4, ORDER + 1, 2):
        degree = level // 2
        noise[level] = (
            factorial(level) / factorial(degree) / 2**degree * variance**degree
        )
        derivative[level, 2] = noise[level] * degree / variance
    derivative[2, 2] = 1
    noise[1::2] = 0
    return noise, derivative


def reject(
    mean_powers: Array,
    difference_powers: Array,
    low_equations: tuple[Any, Any],
    all_moments: tuple[Any, Any],
    cutoff: float,
    gaussian: bool,
) -> tuple[bool, bool]:
    """Return whether the support solve succeeded and whether the null was rejected."""
    noise, noise_derivative = error_moments(difference_powers, gaussian)
    deconvolution = BINOMIAL * noise[DIFFERENCE]
    latent = np.linalg.solve(deconvolution, mean_powers.mean(axis=0))
    theta, accepted = solve_support(latent[1 : FIT_ORDERS + 1], *low_equations)
    if not accepted:
        return False, False

    model, jacobian = all_moments
    derivative = jacobian(*theta)
    remainder = latent[FIT_ORDERS + 1 :] - model(*theta)[FIT_ORDERS:, 0]
    extras = ORDER - FIT_ORDERS
    removal = np.column_stack(
        (
            np.zeros(extras),
            -derivative[FIT_ORDERS:] @ np.linalg.inv(derivative[:FIT_ORDERS]),
            np.eye(extras),
        )
    )
    transform = np.linalg.solve(deconvolution.T, removal.T).T
    noise_map = BINOMIAL * latent[DIFFERENCE]
    rows = (
        mean_powers @ transform.T
        - difference_powers @ (transform @ noise_map @ noise_derivative).T
    )
    joint = np.cov(rows, rowvar=False)
    try:
        standardized = np.linalg.solve(np.linalg.cholesky(joint), remainder)
    except np.linalg.LinAlgError:
        return False, False
    statistic = len(rows) * (standardized @ standardized)
    return True, bool(statistic > cutoff)


def draw_pair_values(
    rng: np.random.Generator,
    pairs: int,
    tilt: float,
    mixture: bool,
    mixture_weight: float = 0.15,
) -> tuple[Array, Array]:
    """Draw pair means and differences for Gaussian or variance-matched mixture error."""
    chart = CHART_PARAMETERS[(rng.random(pairs) > CHART_PARAMETERS[0, 2]).astype(int)]
    u = rng.random(pairs)
    position = 2 * u / (1 - tilt + np.sqrt((1 - tilt) ** 2 + 4 * tilt * u))
    x = chart[:, 0] + position * (chart[:, 1] - chart[:, 0])
    if mixture:
        broad = np.sqrt((0.12**2 - 0.85 * 0.08**2) / 0.15)
        sd = np.where(rng.random((2, pairs)) < mixture_weight, broad, 0.08)
        first, second = sd * rng.standard_normal((2, pairs))
    else:
        first, second = 0.12 * rng.standard_normal((2, pairs))
    mean = x + (first + second) / 2
    difference = (first - second) / 2
    return mean, difference


def draw_pairs(
    rng: np.random.Generator, pairs: int, tilt: float, mixture: bool
) -> tuple[Array, Array]:
    """Return the power vectors of a draw of mean and difference rows."""
    mean, difference = draw_pair_values(rng, pairs, tilt, mixture)
    orders = np.arange(ORDER + 1)
    return mean[:, None] ** orders, difference[:, None] ** orders


def experiment(
    pairs: int, tilt: float, mixture: bool, seed: int, replicates: int
) -> Array:
    """Return acceptance and rejection rates for the two calibration methods."""
    rng = np.random.default_rng(seed)
    low = marginal_equations()
    high = all_equations()
    cutoff = float(scipy.stats.chi2.ppf(0.95, ORDER - FIT_ORDERS))
    counts = np.zeros((2, 2))
    for _ in range(replicates):
        mean, difference = draw_pairs(rng, pairs, tilt, mixture)
        counts += [
            reject(mean, difference, low, high, cutoff, gaussian)
            for gaussian in (True, False)
        ]
    return counts / replicates


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=702019)
    parser.add_argument("--replicates", type=int, default=256)
    args = parser.parse_args()
    if args.replicates < 1:
        parser.error("--replicates must be positive")
    print("pairs error tilt accept_variance reject_variance accept_even reject_even")
    for pairs in (2048, 8192, 32768):
        for mixture in (False, True):
            for tilt in (0.0, 0.15):
                rates = experiment(
                    pairs, tilt, mixture, args.seed, args.replicates
                ).ravel()
                print(
                    pairs,
                    "mixture" if mixture else "Gaussian",
                    tilt,
                    *(f"{v:.6f}" for v in rates),
                )


if __name__ == "__main__":
    main()
