"""Replay the Gaussian minimax pilot for affine versus quadratic interval fits."""

from fractions import Fraction
from importlib import import_module
from math import sqrt
from typing import Any

SEED = 3_760_927
TRIALS = 32_768


def _inside(normal: Any, threshold: float, signal: float, deviation: float) -> float:
    upper = normal.cdf((threshold - signal) / deviation)
    lower = normal.cdf((-threshold - signal) / deviation)
    return float(upper - lower)


def _decision(normal: Any, optimize: Any, low: float, high: float, count: int) -> tuple[float, float]:
    deviation = 4 / sqrt(count)

    def equalizer(cutoff: float) -> float:
        return 1 - _inside(normal, cutoff, low, deviation) - _inside(normal, cutoff, high, deviation)

    cutoff = float(optimize.brentq(equalizer, 0, high + 10 * deviation))
    error = _inside(normal, cutoff, high, deviation)
    assert abs(equalizer(cutoff)) < 1e-10
    return cutoff, error


def _sample(rng: Any, signal: float, count: int) -> Any:
    # Arbitrary affine means at the endpoints cancel in the pilot.
    left, right = -0.7 + signal, 1.6 - 2 * signal
    midpoint = (left + right + signal) / 2
    a = rng.normal(left, 1, size=(TRIALS, count // 4)).mean(axis=1)
    b = rng.normal(right, 1, size=(TRIALS, count // 4)).mean(axis=1)
    m = rng.normal(midpoint, 1, size=(TRIALS, count // 2)).mean(axis=1)
    return 2 * m - a - b


def _check_star(np: Any) -> None:
    grid = np.linspace(0, 1, 257)
    print("star_edges optimum_site optimal_variance_coefficient midpoint_coefficient")
    for edges in (1, 2, 4, 16):
        root = sqrt(edges)
        a, b = 1 + root, 2 * root
        site = sqrt(a) / (sqrt(a) + sqrt(b))
        h_site = 2 * site * (1 - site)
        interior = 2 * grid * (1 - grid) / h_site
        outside = grid - site * interior
        center = 1 - grid - (1 - site) * interior
        sensitivity = (interior - outside - center / root) ** 2 + (edges - 1) * center**2 / edges
        leading = (2 / h_site * (1 + site + (1 - site) / root)) ** 2
        leading += (edges - 1) / edges * (2 * (1 - site) / h_site) ** 2
        np.testing.assert_allclose(
            1 - sensitivity, leading * grid * (1 - grid) * (grid - site) ** 2, atol=1e-13
        )
        print(edges, f"{site:.8f}", f"{(sqrt(a) + sqrt(b)) ** 4 / 4:.8f}", f"{(a + b) ** 2:.8f}")


def _check_cycle(np: Any, optimize: Any) -> None:
    left, right = np.arange(3), np.array([1, 2, 0])
    weights = np.array([0.1, 0.3, 0.6])

    def scales(sites: Any) -> tuple[Any, Any]:
        vertex = weights / (4 * sites**2)
        vertex[right] += weights / (4 * (1 - sites) ** 2)
        edge = weights / (4 * sites**2 * (1 - sites) ** 2)
        return np.sqrt(vertex), np.sqrt(edge)

    def criterion(sites: Any) -> tuple[Any, Any]:
        vertex, edge = scales(sites)
        derivative = (
            -weights / (4 * sites**3 * vertex[left])
            + weights / (4 * (1 - sites) ** 3 * vertex[right])
            + np.sqrt(weights) * ((1 - sites) ** -2 - sites**-2) / 2
        )
        return vertex.sum() + edge.sum(), derivative

    result = optimize.minimize(criterion, np.full(3, 0.5), jac=True, bounds=[(0.05, 0.95)] * 3,
                               method="L-BFGS-B", options={"gtol": 1e-12, "ftol": 1e-15})
    assert result.success and np.linalg.norm(result.jac) < 1e-7

    def rows(edge_index: int, sites: Any) -> Any:
        parameters = np.asarray(sites)
        result_rows = np.zeros((len(parameters), 6))
        result_rows[:, left[edge_index]] = 1 - parameters
        result_rows[:, right[edge_index]] = parameters
        result_rows[:, 3 + edge_index] = 2 * parameters * (1 - parameters)
        return result_rows

    square_roots = np.concatenate(scales(result.x))
    masses = square_roots / square_roots.sum()
    evaluated = np.vstack((np.eye(6)[:3], *(rows(i, [site]) for i, site in enumerate(result.x))))
    information = evaluated.T @ (masses[:, None] * evaluated)
    inverse = np.linalg.inv(information)
    loss = np.diag([0, 0, 0, *weights])
    variance = float(np.trace(loss @ inverse))
    cap = inverse @ loss @ inverse
    np.testing.assert_allclose(variance, result.fun**2)
    np.testing.assert_allclose(np.einsum("si,ij,sj->s", evaluated, cap, evaluated), variance)
    grid = np.linspace(0, 1, 257)
    for i, site in enumerate(result.x):
        evaluation = rows(i, grid)
        expected = 4 * cap[3 + i, 3 + i] * grid * (1 - grid) * (grid - site) ** 2
        actual = variance - np.einsum("si,ij,sj->s", evaluation, cap, evaluation)
        np.testing.assert_allclose(actual, expected, atol=1e-7)
    print("weighted_cycle_sites", *(f"{site:.8f}" for site in result.x))
    print(f"weighted_cycle_variance={variance:.8f} midpoint={criterion(np.full(3, 0.5))[0] ** 2:.8f}")


def main() -> None:
    np = import_module("numpy")
    stats = import_module("scipy.stats")
    optimize = import_module("scipy.optimize")
    rng = np.random.default_rng(SEED)
    for index in range(9):
        t = Fraction(index, 8)
        basis = 2 * t * (1 - t)
        simulation_weight = 4 * basis - 1
        assert -1 <= simulation_weight <= 1 and simulation_weight / 4 == basis - Fraction(1, 4)

    low, high = 0.25, 1.0
    print("pilot_calls minimax_cutoff minimax_error")
    for count in (32, 64, 128, 256):
        cutoff, error = _decision(stats.norm, optimize, low, high, count)
        print(count, f"{cutoff:.8f}", f"{error:.8f}")
        if count == 128:
            null_errors = float((np.abs(_sample(rng, low, count)) > cutoff).mean())
            alternative_errors = float((np.abs(_sample(rng, -high, count)) <= cutoff).mean())
            assert max(abs(null_errors - error), abs(alternative_errors - error)) < 0.015
            print(f"seed={SEED} trials_per_case={TRIALS} empirical_errors={null_errors:.6f},{alternative_errors:.6f}")

    fitting = 256
    print("pilot_calls fitting_calls signed_minimax_lower_bound")
    for pilot in (64, 256, 1024):
        # Positive alternatives 2/sqrt(B) and 3/sqrt(B) straddle sqrt(6/B).
        error = float(stats.norm.cdf(-sqrt(pilot / fitting) / 8))
        print(pilot, fitting, f"{error:.8f}")
    _check_star(np)
    _check_cycle(np, optimize)


if __name__ == "__main__":
    main()
