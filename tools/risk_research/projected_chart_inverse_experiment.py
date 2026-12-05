"""Compare common and split rows for a local chart inverse (NumPy and SciPy)."""

from __future__ import annotations

import argparse
from typing import Any

import numpy as np  # type: ignore[import-not-found,unused-ignore]
import scipy.optimize  # type: ignore[import-not-found,import-untyped,unused-ignore]
import sympy as sp

from tools.risk_research.projected_chart_pipeline_benchmark import uniform_moment
from tools.risk_research.projected_moment_pilots import (
    CHART_PARAMETERS,
    Array,
    draw_statistics,
    uniform_design,
)

INITIAL = np.array([-0.96, -0.32, 0.17, 0.89, 0.51])
EVALUATION_GRAM = uniform_design()[1]
TRUTH = CHART_PARAMETERS[:, 3:].ravel()
ENDPOINTS = CHART_PARAMETERS[:, :2].ravel()


def marginal_equations() -> tuple[Any, Any]:
    """Compile the five moment equations and their Jacobian."""
    a, b, c, d, mass = parameters = sp.symbols("a b c d mass")
    means = sp.Matrix(
        [
            mass * uniform_moment(a, b, k) + (1 - mass) * uniform_moment(c, d, k)
            for k in range(1, 6)
        ]
    )
    return (
        sp.lambdify(parameters, means, "numpy", cse=True),
        sp.lambdify(parameters, means.jacobian(parameters), "numpy", cse=True),
    )


def design(theta: Array) -> Array:
    """Return the square mixed-moment matrix for two uniform intervals."""
    a, b, c, d, mass = theta
    powers = np.arange(6)[:, None] + np.arange(3) + 1
    first = mass * (b**powers - a**powers) / ((b - a) * powers)
    second = (1 - mass) * (d**powers - c**powers) / ((d - c) * powers)
    return np.column_stack((first, second))


def solve_support(marginal: Array, means: Any, jacobian: Any) -> tuple[Array, bool]:
    """Solve the marginal equations and report whether the root is accepted."""
    result = scipy.optimize.root(
        lambda theta: means(*theta)[:, 0] - marginal,
        INITIAL,
        jac=lambda theta: jacobian(*theta),
    )
    theta = result.x
    accepted = bool(
        result.success
        and np.max(abs(result.fun)) < 1e-8
        and np.all(np.diff(theta[:4]) >= 0.08)
        and np.max(abs(theta[:4])) <= 1.15
        and 0.1 <= theta[4] <= 0.9
        and np.max(abs(theta - INITIAL)) < 0.3
    )
    return np.asarray(theta, dtype=np.float64), accepted


def fit(
    marginal: Array, mixed: Array, means: Any, jacobian: Any
) -> tuple[bool, float, float]:
    """Solve from the nominated neighborhood and use the coarse design on failure."""
    theta, accepted = solve_support(marginal, means, jacobian)
    prediction = np.linalg.solve(design(theta if accepted else INITIAL), mixed)
    error = prediction - TRUTH
    endpoint_error = (
        float(np.max(abs(theta[:4] - ENDPOINTS))) if accepted else float("nan")
    )
    return accepted, float(error @ EVALUATION_GRAM @ error), endpoint_error


def compare(
    rows: int, tilt: float, seed: int, replicates: int
) -> tuple[Array, Array, Array]:
    """Return acceptance, scaled risk, and conditional median endpoint error."""
    rng = np.random.default_rng(seed)
    means, jacobian = marginal_equations()
    split = round(rows * 0.34)
    results = []
    for start in range(0, replicates, 32):
        powers, response = draw_statistics(rng, rows, min(32, replicates - start), tilt)
        marginal = powers[:, :, 1:6]
        mixed = powers[:, :, :6] * response[:, :, None]
        common = [
            fit(u, v, means, jacobian)
            for u, v in zip(marginal.mean(axis=1), mixed.mean(axis=1))
        ]
        independent = [
            fit(u, v, means, jacobian)
            for u, v in zip(
                marginal[:, :split].mean(axis=1), mixed[:, split:].mean(axis=1)
            )
        ]
        results.append(np.stack((common, independent), axis=1))
    all_results = np.concatenate(results)
    return (
        all_results[:, :, 0].mean(axis=0),
        all_results[:, :, 1].mean(axis=0) * rows,
        np.nanmedian(all_results[:, :, 2], axis=0),
    )


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--seed", type=int, default=164023)
    parser.add_argument("--replicates", type=int, default=512)
    args = parser.parse_args()
    if args.replicates < 1:
        parser.error("--replicates must be positive")
    print(
        "rows tilt accepted_common accepted_split risk_common risk_split endpoint_common endpoint_split"
    )
    for rows in (512, 2048, 8192, 32768):
        for tilt in (0.0, 0.15):
            summary = compare(rows, tilt, args.seed, args.replicates)
            print(rows, tilt, *(f"{value:.6f}" for group in summary for value in group))


if __name__ == "__main__":
    main()
