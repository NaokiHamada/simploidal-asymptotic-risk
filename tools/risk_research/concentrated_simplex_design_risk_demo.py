"""Compare fixed-sample simplex risks with the concentrated Gaussian limit."""

from fractions import Fraction
from importlib import import_module
from math import factorial, isclose, prod
from typing import Any

SEED = 7_602_112
TRIALS = 16_384


def _gram_entries(coordinates: int) -> tuple[Fraction, Fraction]:
    factor = Fraction(factorial(coordinates - 1), factorial(3 * coordinates + 1))
    diagonal = factor * factorial(4) * 2 ** (coordinates - 1)
    off_diagonal = factor * factorial(3) ** 2 * 2 ** (coordinates - 2)
    return diagonal, off_diagonal


def _design_risk(np: Any, points: Any, gram: Any) -> Any:
    design = points.prod(axis=-1, keepdims=True) * points
    _, singular, right = np.linalg.svd(design, full_matrices=False)
    projected = np.sum((right @ gram) * right, axis=-1)
    return np.sum(projected / singular**2, axis=-1)


def _best_population_shapes() -> None:
    optimize = import_module("scipy.optimize")
    print("simplex_dim best_large_sample_shape optimal_coefficient uniform_coefficient")
    for coordinates in (2, 3, 4, 10, 30):
        offsets = [index / coordinates for index in range(1, coordinates)]
        shift = 2 + 1 / coordinates
        root_shift = shift + (3 * coordinates + 1) / (coordinates * (coordinates - 1))
        diagonal, off_diagonal = _gram_entries(coordinates)
        constant = float((diagonal - off_diagonal) * coordinates ** (2 * coordinates + 2))

        def score(shape: float) -> float:
            return sum(
                offset * (shape + root_shift) / ((shape + step) * (shape + step + offset))
                for step in (0, 1)
                for offset in offsets
            )

        def objective(shape: float) -> float:
            linear = (coordinates - 1) * (shape + shift) + (3 * coordinates + 1) / coordinates
            scale = prod(1 + offset / (shape + step) for step in (0, 1) for offset in offsets)
            return constant * linear * scale

        optimum = float(optimize.brentq(lambda shape: score(shape) - 1, 1, 4 * coordinates))
        assert optimum > 1 and objective(optimum) < objective(1)
        assert isclose(objective(1), coordinates, rel_tol=1e-12)
        print(coordinates - 1, f"{optimum:.7f}", f"{objective(optimum):.7f}", f"{objective(1):.7f}")


def main() -> None:
    np = import_module("numpy")
    rng = np.random.default_rng(SEED)
    print(f"seed={SEED} trials={TRIALS}")
    print("simplex_dim rows shape median_risk q95_risk median_scaled q95_scaled mean_scaled")
    for dimension in (2, 3):
        coordinates, rows = dimension + 1, dimension + 5
        diagonal, off_diagonal = _gram_entries(coordinates)
        constant = (diagonal - off_diagonal) * coordinates ** (2 * coordinates + 2)
        if dimension == 2:
            assert constant == Fraction(243, 2800)
        gram = float(diagonal - off_diagonal) * np.eye(coordinates) + float(off_diagonal)
        for shape in (1, 1.25, 1.5, 2, 3, 5, 10, 40, 160, 640):
            points = rng.dirichlet(np.full(coordinates, shape), size=(TRIALS, rows))
            risks = _design_risk(np, points, gram)
            values = np.quantile(risks, (0.5, 0.95))
            print(
                dimension, rows, shape, *(f"{value:.7f}" for value in values),
                *(f"{value / shape:.7f}" for value in values), f"{risks.mean() / shape:.7f}",
            )
        gaussian = rng.normal(size=(TRIALS, rows - 1, dimension))
        singular = np.linalg.svd(gaussian, compute_uv=False)
        limit = float(constant) * np.sum(1 / singular**2, axis=-1)
        quantiles = np.quantile(limit, (0.5, 0.95))
        mean_limit = constant * Fraction(dimension, rows - dimension - 2)
        print(dimension, rows, "limit", "-", "-", *(f"{value:.7f}" for value in quantiles), f"{float(mean_limit):.7f}")
    _best_population_shapes()


if __name__ == "__main__":
    main()
