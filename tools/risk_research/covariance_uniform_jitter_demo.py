"""Replay a covariance-uniform risk guarantee for randomized cubic interpolation."""

from importlib import import_module
from math import comb, factorial
from typing import Any


def _basis(np: Any, x: Any) -> Any:
    powers = np.arange(4)
    return np.array([1, 3, 3, 1]) * x[..., None] ** powers * (1 - x[..., None]) ** (3 - powers)


def _changing_loop_variance() -> None:
    sympy = import_module("sympy")
    u, slope = sympy.symbols("u slope")
    fraction = sympy.Rational
    cardinal_gram = sympy.Matrix([[fraction(1, 5), fraction(2, 15)], [fraction(2, 15), fraction(8, 15)]])
    displaced_rows = sympy.Matrix([[1, 0], [4 * u**2, 1 - 4 * u**2]])
    inverse = displaced_rows.inv()
    covariance = sympy.diag(1, 1 + slope * u)
    ratio = sympy.trace(inverse.T * cardinal_gram * inverse * covariance) / fraction(11, 15)
    linear = sympy.diff(ratio, u).subs(u, 0)
    quadratic = sympy.diff(ratio, u, 2).subs(u, 0) / 2
    assert linear == fraction(8, 11) * slope
    assert quadratic == fraction(48, 11)
    print(f"varying_loop_variance_linear={linear} quadratic={quadratic}")


def main() -> None:
    np = import_module("numpy")
    centers = np.arange(4) / 3
    reference = _basis(np, centers)
    gram = np.array(
        [
            [comb(3, i) * comb(3, j) * factorial(i + j) * factorial(6 - i - j) / factorial(7) for j in range(4)]
            for i in range(4)
        ]
    )
    factor = np.linalg.cholesky(gram).T
    factor_inverse = np.linalg.inv(factor)
    a = factor @ np.linalg.inv(reference)
    moving = a[:, 1:3]
    norms = np.linalg.norm(moving, axis=0)
    cardinal_alignment = np.linalg.norm(moving / norms, ord=2)

    seed, trials, half_width = 20261218, 40_000, 0.1
    rng = np.random.default_rng(seed)
    offsets = rng.uniform(-half_width, half_width, size=(2, trials))
    rows = _basis(np, centers[1:3, None] + offsets)
    deviations = ((rows - reference[1:3, None]) @ factor_inverse) * norms[:, None, None]
    distances = np.linalg.norm(deviations, axis=-1)

    print(f"seed={seed} proposed={trials} cardinal_alignment={cardinal_alignment:.8g}")
    print("epsilon mean_proposals lowest_risk_factor highest_risk_factor certificate")
    for epsilon in (0.4, 0.2, 0.1):
        radius = epsilon / (np.sqrt(2) * cardinal_alignment)
        designs = np.repeat(reference[None, ...], 256, axis=0)
        proposal_count = 0.0
        for index, (values, distance) in enumerate(zip(rows, distances, strict=True), start=1):
            accepted = values[distance <= radius]
            assert len(accepted)
            designs[:, index] = accepted[rng.integers(len(accepted), size=len(designs))]
            proposal_count += trials / len(accepted)
        normalized = a @ designs @ factor_inverse
        inverse = np.linalg.inv(normalized)
        _, singular, right = np.linalg.svd(inverse)
        lower, upper = float(singular[:, -1].min() ** 2), float(singular[:, 0].max() ** 2)
        certificate = (1 - epsilon) ** -2
        assert lower >= (1 + epsilon) ** -2 and upper <= certificate

        worst = int(np.argmax(singular[:, 0]))
        noise_direction = np.linalg.solve(a, right[worst, 0])
        reference_risk = np.linalg.norm(a @ noise_direction) ** 2
        moved_risk = np.linalg.norm(factor @ np.linalg.solve(designs[worst], noise_direction)) ** 2
        assert abs(moved_risk / reference_risk - upper) < 1e-12
        print(f"{epsilon:.7g} {proposal_count:.8g} {lower:.8g} {upper:.8g} {certificate:.8g}")
    _changing_loop_variance()


if __name__ == "__main__":
    main()
