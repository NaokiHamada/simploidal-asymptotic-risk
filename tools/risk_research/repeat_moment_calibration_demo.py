"""Replay Gaussian covariance correction and distribution-free repeat moment allocation."""

from __future__ import annotations

from functools import cache
from importlib import import_module
from itertools import combinations
from math import comb, prod
from typing import Any


def _gaussian_mixed_fourth(np: Any, rng: Any) -> None:
    trials = 262_144
    depths = (1, 2, 3)
    degrees = sum(depth - 1 for depth in depths)
    covariance = np.array([[1.0, 0.45], [0.45, 1.8]])
    latent = np.array([0.6, -0.4])
    means = []
    scatter = np.zeros((trials, 2, 2))
    for depth in depths:
        readings = latent + rng.multivariate_normal(np.zeros(2), covariance, (trials, depth))
        mean = readings.mean(axis=1)
        residual = readings - mean[:, None, :]
        scatter += residual.transpose(0, 2, 1) @ residual
        means.append(mean)

    estimated = scatter / degrees
    covariance_square = estimated[:, 0, 0] * estimated[:, 1, 1] + 2 * estimated[:, 0, 1] ** 2
    plugin = np.zeros(trials)
    unbiased = np.zeros(trials)
    for mean, depth in zip(means, depths, strict=True):
        x, y = mean.T
        leading = (x * y) ** 2
        correction = (
            estimated[:, 0, 0] * y**2
            + estimated[:, 1, 1] * x**2
            + 4 * estimated[:, 0, 1] * x * y
        ) / depth
        quadratic = covariance_square / depth**2
        plugin += leading - correction + quadratic
        unbiased += leading - correction + quadratic * degrees / (degrees + 2)

    truth = float(np.prod(latent) ** 2)
    theoretical_plugin_bias = (
        2 * (covariance[0, 0] * covariance[1, 1] + 2 * covariance[0, 1] ** 2)
        * np.mean([depth**-2 for depth in depths])
        / degrees
    )
    print(f"Gaussian trials={trials} depths={depths} truth={truth:.7f}")
    for label, estimate in (("unbiased", unbiased), ("plugin", plugin)):
        values = estimate / len(depths)
        error = values.std(ddof=1) / trials**0.5
        print(f"{label}_estimate={values.mean():.7f} Monte_Carlo_SE={error:.7f}")
    print(f"theoretical_plugin_estimate={truth + theoretical_plugin_bias:.7f}")


def _variance(depth: int, degree: int, occupancy: float) -> float:
    baseline = occupancy * (1 - occupancy)
    return baseline + sum(
        comb(degree, k) ** 2 * (occupancy if k < degree else 1) / comb(depth, k)
        for k in range(1, degree + 1)
    )


def _non_gaussian_repeat_cost(np: Any, rng: Any) -> None:
    degree = 4
    budget = 4_096
    trials = 512
    occupancy = 0.25

    def exact_risk(depth: int) -> float:
        return _variance(depth, degree, occupancy) / (budget // depth)

    best_depth = min(range(4, 65), key=exact_risk)
    print(f"non-Gaussian trials={trials} raw_budget={budget} optimal_common_depth={best_depth}")
    print("depth sites exact_risk empirical_risk")
    for depth in dict.fromkeys((4, 8, best_depth, 32)):
        sites = budget // depth
        latent = rng.choice([-1, 0, 1], size=(trials, sites), p=[0.125, 0.75, 0.125])
        elementary = np.zeros((degree + 1, trials, sites))
        elementary[0] = 1
        for _ in range(depth):
            reading = latent + rng.choice([-1, 1], size=latent.shape)
            for k in range(degree, 0, -1):
                elementary[k] += reading * elementary[k - 1]
        estimate = elementary[degree].mean(axis=1) / comb(depth, degree)
        empirical_risk = ((estimate - occupancy) ** 2).mean()
        print(depth, sites, f"{exact_risk(depth):.7g}", f"{empirical_risk:.7g}")


def _conditional_dependence_counterexample() -> None:
    def moment(arguments: tuple[int, ...]) -> int:
        if len(arguments) % 2:
            return 0
        return prod(3 for _ in range(len(arguments) - len(set(arguments))))

    @cache
    def cumulant(arguments: tuple[int, ...]) -> int:
        answer = moment(arguments)
        for size in range(len(arguments) - 1):
            for indices in combinations(range(1, len(arguments)), size):
                block = (arguments[0], *(arguments[i] for i in indices))
                rest = tuple(arguments[j] for j in range(1, len(arguments)) if j not in indices)
                answer -= cumulant(block) * moment(rest)
        return answer

    second = cumulant((0, 1))
    fourth = cumulant((0, 0, 1, 1))
    sixth = cumulant((0, 0, 0, 1, 1, 1))
    reconstructed = sixth + 15 * fourth * second + 15 * second**3
    assert (second, fourth, sixth, reconstructed) == (1, -2, 12, -3)
    print(f"conditionally_independent_reconstructed_sixth={reconstructed} latent_sixth=1")


def main() -> None:
    np = import_module("numpy")
    seed = 4_780_291
    gaussian_seed, non_gaussian_seed = np.random.SeedSequence(seed).spawn(2)
    print(f"seed={seed} numpy={np.__version__}")
    _gaussian_mixed_fourth(np, np.random.default_rng(gaussian_seed))
    _non_gaussian_repeat_cost(np, np.random.default_rng(non_gaussian_seed))
    _conditional_dependence_counterexample()


if __name__ == "__main__":
    main()
