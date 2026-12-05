"""Replay the occupied-support witness on a fixed finite latent distribution."""

from __future__ import annotations

from importlib import import_module
from math import ceil, factorial, log, pi, prod, sqrt
from typing import Any


def _bernstein_band(
    np: Any, stats: Any, values: Any, radius: float, margin: float, degree: int
) -> Any:
    counts = np.arange(degree + 1)
    grid = -1 + 2 * counts / degree
    allowed = counts[np.abs(grid) <= radius + margin / 2]
    probabilities = (values + 1) / 2
    return stats.binom.pmf(allowed[None, :], degree, probabilities[:, None]).sum(axis=1)


def _jackson_band(
    np: Any, values: Any, radius: float, margin: float, eta: float
) -> tuple[Any, int]:
    width = ceil((pi**3 / (2 * eta)) ** (1 / 3) / (margin / 2))
    triangular = width - np.abs(np.arange(1 - width, width))
    nonnegative = np.convolve(triangular, triangular)[2 * width - 2 :]
    multiplier = nonnegative / nonnegative[0]

    left = np.arccos(radius + margin / 2)
    right = pi - left
    harmonics = np.arange(1, len(multiplier))
    coefficients = (np.sin(harmonics * right) - np.sin(harmonics * left)) / (pi * harmonics)
    angles = np.arccos(values)
    result = (right - left) / pi + 2 * (
        np.cos(angles[:, None] * harmonics) @ (coefficients * multiplier[1:])
    )
    return result, len(multiplier) - 1


def _chebyshev_fixture() -> None:
    sp = import_module("sympy")
    left_radius, omitted_point = sp.Rational(1, 4), sp.Rational(1, 2)
    degree = 4
    nodes = [left_radius * sp.cos(j * sp.pi / degree) for j in range(degree + 1)]
    weights = [
        sp.simplify(prod((omitted_point - other) / (node - other) for other in nodes if other != node))
        for node in nodes
    ]
    omitted = 2 / (1 + sp.chebyshevt(degree, omitted_point / left_radius))
    assert omitted == sp.Rational(1, 49)
    for j, value in enumerate(weights):
        assert sp.sign(value) == (-1) ** j
    for order in range(degree + 1):
        difference = sum(weight * node**order for weight, node in zip(weights, nodes, strict=True))
        assert sp.simplify(difference - omitted_point**order) == 0
    bound = 1 / sp.chebyshevt(degree // 2, omitted_point / left_radius) ** 2
    assert bound == omitted
    print(f"exact_degree={degree} omitted_mass={omitted} sharp_bound={bound}")


def _witness_design(np: Any) -> None:
    polynomial = np.polynomial
    radius, outside = 0.4, 0.65
    blocks = 33
    print("raw_budget noise_std degree depth candidate_expectation error_radius design_objective")
    for budget in (4_096, 65_536, 1_048_576):
        for std in (0.05, 0.25, 1.2):
            candidates = []
            for k in range(9):
                chebyshev = polynomial.Chebyshev.basis(k, domain=[-radius, radius])
                witness = (chebyshev.convert(kind=polynomial.Polynomial) / chebyshev(outside)) ** 2
                integral = witness.integ()
                expectation = float((integral(radius) - integral(-radius)) / (2 * radius))
                derivative_bounds = [
                    float(np.abs(witness.deriv(ell).coef).sum()) for ell in range(2 * k + 1)
                ]
                for depth in range(1, 17):
                    block_size = budget // depth // blocks
                    variance_bound = sum(
                        bound**2 * (std**2 / depth) ** ell / factorial(ell)
                        for ell, bound in enumerate(derivative_bounds)
                    )
                    radius_bound = 2 * sqrt(variance_bound / block_size) if k else 0.0
                    candidates.append((expectation + radius_bound, 2 * k, depth, expectation, radius_bound))
            objective, degree, depth, mean, error = min(candidates)
            print(budget, std, degree, depth, f"{mean:.7g}", f"{error:.7g}", f"{objective:.7g}")


def main() -> None:
    np = import_module("numpy")
    stats = import_module("scipy.stats")
    radius = 0.25
    points = np.array([[-0.15, 0], [0.2, 0], [0.9, 0], [0.0, 0.75]])
    distributions = (
        ("on_arc", np.array([0.5, 0.5, 0, 0])),
        ("past_endpoint", np.array([0.45, 0.45, 0.1, 0])),
        ("away_from_line", np.array([0.45, 0.45, 0, 0.1])),
    )
    delta, epsilon, eta = 0.2, 0.25, 0.02
    vertical_degree = ceil(8 * log(2 / eta) / delta**2)
    parameter_degree = ceil(8 * log(2 / eta) / epsilon**2)
    vertical = _bernstein_band(np, stats, points[:, 1], 0.0, delta, vertical_degree)
    along = _bernstein_band(np, stats, points[:, 0], radius, epsilon, parameter_degree)
    witness = 1 - vertical * along
    vertical_jackson, vertical_order = _jackson_band(np, points[:, 1], 0.0, delta, eta)
    along_jackson, parameter_order = _jackson_band(np, points[:, 0], radius, epsilon, eta)
    jackson_witness = 1 - vertical_jackson * along_jackson
    distance = np.hypot(np.maximum(np.abs(points[:, 0]) - radius, 0), points[:, 1])
    actual = distance > delta + epsilon
    print(f"tube_radius={delta + epsilon} maximum_moment_degree={vertical_degree + parameter_degree}")
    print(f"Jackson_degree={vertical_order + parameter_order}")
    print("distribution full_curve_moment omitted_mass bernstein_bound jackson_bound")
    for name, weights in distributions:
        curve = weights @ (points[:, 1] ** 2)
        omitted = weights @ actual
        bound = weights @ witness / (1 - eta)
        jackson_bound = weights @ jackson_witness / (1 - eta)
        assert min(bound, jackson_bound) + 1e-12 >= omitted
        print(name, f"{curve:.8g}", f"{omitted:.8g}", f"{bound:.8g}", f"{jackson_bound:.8g}")
    _chebyshev_fixture()
    _witness_design(np)


if __name__ == "__main__":
    main()
