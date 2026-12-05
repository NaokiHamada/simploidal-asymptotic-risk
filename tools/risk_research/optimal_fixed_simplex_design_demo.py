"""Replay optimal interior sites and rounded replicate counts on simplexes."""

from importlib import import_module
from math import isclose
from typing import Any

from tools.risk_research.concentrated_simplex_design_risk_demo import _gram_entries


def _sites(np: Any, optimize: Any, coordinates: int) -> tuple[float, Any]:
    def polynomial(radius: float) -> float:
        return (
            coordinates * (3 * coordinates + 1) * radius**4
            + (coordinates**2 - 1) * radius**2
            - (coordinates - 2) * radius
            - 1
        )

    radius = float(optimize.brentq(polynomial, 0, 1))
    points = np.full((coordinates, coordinates), (1 - radius) / coordinates)
    points += radius * np.eye(coordinates)
    return radius, points


def _basis(points: Any) -> Any:
    return points.prod(axis=-1, keepdims=True) * points


def main() -> None:
    np = import_module("numpy")
    optimize = import_module("scipy.optimize")
    rng = np.random.default_rng(287_009)
    print("simplex_dim radius large_coordinate small_coordinate optimal_coefficient rounded_excess")
    for coordinates in (2, 3, 4, 5, 6):
        radius, points = _sites(np, optimize, coordinates)
        diagonal, off_diagonal = _gram_entries(coordinates)
        tangent = float(diagonal - off_diagonal)
        gram = tangent * np.eye(coordinates) + float(off_diagonal)
        design = _basis(points)
        inverse = np.linalg.inv(design.T @ design / coordinates)
        criterion = float(np.trace(gram @ inverse))
        formula = coordinates * tangent * (3 * coordinates + 1 + (coordinates - 1) / radius**2)
        formula /= float(points[0].prod()) ** 2
        assert isclose(criterion, formula, rel_tol=1e-11)
        assert criterion < coordinates

        lattice = np.linspace(0, 1, 4097)
        path = np.repeat(((1 - lattice) / coordinates)[:, None], coordinates, axis=1)
        path[:, 0] += lattice
        random = rng.dirichlet(np.ones(coordinates), size=4096)
        probes = _basis(np.concatenate((path, points, random), axis=0))
        sensitivity = np.sum((probes @ inverse @ gram @ inverse) * probes, axis=1)
        assert isclose(float(sensitivity.max()), criterion, rel_tol=1e-11)

        base_count, extra = 2, min(2, coordinates - 1)
        counts = np.full(coordinates, base_count)
        counts[:extra] += 1
        rounded_risk = float(np.trace(gram @ np.linalg.inv((design.T * counts) @ design)))
        denominator = coordinates**2 * base_count * (base_count + 1)
        inflation = extra * (coordinates - extra) / denominator
        assert isclose(rounded_risk * int(counts.sum()) / criterion, 1 + inflation, rel_tol=1e-11)
        print(coordinates - 1, f"{radius:.8f}", f"{points[0, 0]:.8f}", f"{points[0, 1]:.8f}", f"{criterion:.8f}", f"{inflation:.8f}")


if __name__ == "__main__":
    main()
