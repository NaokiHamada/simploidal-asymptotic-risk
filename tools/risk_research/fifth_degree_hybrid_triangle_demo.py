"""Check the fifth-degree hybrid geometry and replay finite design risks."""

from importlib import import_module
from itertools import product
from math import factorial, log, sqrt
from typing import Any


def _symbolic_geometry(np: Any, sympy: Any) -> tuple[Any, Any, Any]:
    x, y = sympy.symbols("x y")
    a, b, s = map(sympy.Rational, ("1/4", "1/3", "1/12"))
    anchors = tuple(product((a - s, a + s), (b - s, b + s)))
    assert all(u > 0 and v > 0 and u + v < 1 for u, v in anchors)
    h1 = (x - a) ** 2 - s**2
    h2 = (y - b) ** 2 - s**2
    features = (sympy.Integer(1), x, y, x * y, h1, h2)
    rows = sympy.Matrix([[f.subs({x: u, y: v}) for f in features] for u, v in anchors])
    assert rows[:, :4].det() != 0 and rows[:, 4:] == sympy.zeros(4, 2)

    corner_data = (
        ((0, 0), ((1, 0), (0, 1)), ("-5/96", "1/27")),
        ((1, 0), ((-1, 0), (-1, 1)), ("-5/32", "185/864")),
        ((0, 1), ((0, -1), (1, -1)), ("2/27", "-125/864")),
    )
    for (u, v), directions, expected in corner_data:
        point = {x: u, y: v}
        alpha, beta = h2.subs(point), -h1.subs(point)
        assert alpha != 0 and beta != 0 and alpha + beta != 0
        h = alpha * h1 + beta * h2
        gradient = tuple(sympy.diff(h, arg).subs(point) for arg in (x, y))
        derivatives = tuple(sum(g * d for g, d in zip(gradient, side, strict=True)) for side in directions)
        assert derivatives == tuple(map(sympy.Rational, expected))
        print("corner", u, v, "inward_derivatives", *derivatives)

    bubble = x * y * (1 - x - y)

    def expectation(polynomial: Any) -> Any:
        return sum(
            coef * sympy.Rational(2 * factorial(i) * factorial(j), factorial(i + j + 2))
            for (i, j), coef in sympy.Poly(polynomial, x, y).terms()
        )

    gram = [[expectation(bubble**2 * lhs * rhs) for rhs in features] for lhs in features]
    assert sympy.Matrix(gram).det() > 0
    circle_directions = ((1, 0), (0, 1), (-1, 0), (0, -1), (sympy.Rational(3, 5), sympy.Rational(4, 5)))
    center = sympy.Rational(1, 3)
    circle = tuple((center + s * u, center + s * v) for u, v in circle_directions)
    circle_rows = sympy.Matrix([[f.subs({x: u, y: v}) for f in features] for u, v in circle])
    assert circle_rows.rank() == 5
    assert all((u - center) ** 2 + (v - center) ** 2 == s**2 for u, v in circle)
    return np.array(anchors, dtype=float), np.array(circle, dtype=float), np.array(gram, dtype=float)


def _design(np: Any, points: Any) -> Any:
    x, y = np.moveaxis(points, -1, 0)
    h1 = (x - 1 / 4) ** 2 - (1 / 12) ** 2
    h2 = (y - 1 / 3) ** 2 - (1 / 12) ** 2
    return (x * y * (1 - x - y))[..., None] * np.stack((np.ones_like(x), x, y, x * y, h1, h2), axis=-1)


def _risk(np: Any, points: Any, gram: Any) -> Any:
    _, singular, right = np.linalg.svd(_design(np, points), full_matrices=False)
    evaluation = np.einsum("...ij,jk,...ik->...i", right, gram, right)
    return np.sum(evaluation / singular**2, axis=-1)


def main() -> None:
    np = import_module("numpy")
    anchors, circle, gram = _symbolic_geometry(np, import_module("sympy"))
    print("tube_width smallest_singular_value risk width_squared_times_risk")
    scaled = []
    for width in (1e-3, 1e-4, 1e-5, 1e-6):
        stripe = np.array([[1 / 3 + width * k, y] for k, y in zip((0, 1, -1), (0.2, 0.27, 0.4), strict=True)])
        points = np.vstack((anchors, stripe))
        smallest = np.linalg.svd(_design(np, points), compute_uv=False)[-1]
        risk = _risk(np, points, gram)
        scaled.append(width**2 * risk)
        print(f"{width:.0e}", f"{smallest:.6e}", f"{risk:.6e}", f"{scaled[-1]:.6e}")
    np.testing.assert_allclose(scaled[-2:], scaled[-1], rtol=4e-4)

    print("corner_radius risk radius_to_sixth_times_risk")
    a, b, s = 1 / 4, 1 / 3, 1 / 12
    x = a + 5 * s / 4
    y = b + sqrt(s**2 + (b**2 - s**2) / (a**2 - s**2) * ((x - a) ** 2 - s**2))
    corners = np.array([[1, 2], [2, 1], [3, 4]])
    scaled = []
    for radius in (1e-2, 1e-3, 5e-4, 2e-4):
        points = np.vstack((anchors, [x, y + radius], radius * corners))
        risk = _risk(np, points, gram)
        scaled.append(radius**6 * risk)
        print(f"{radius:.0e}", f"{risk:.6e}", f"{scaled[-1]:.6e}")
    final_log_slope = 6 + log(scaled[-1] / scaled[-2]) / log((5e-4) / (2e-4))
    assert abs(final_log_slope - 6) < 0.06

    print("circle_corner_radius risk radius_to_fourth_times_risk")
    for radius in (1e-3, 1e-4, 1e-5):
        risk = _risk(np, np.vstack((circle, radius * corners)), gram)
        print(f"{radius:.0e}", f"{risk:.6e}", f"{radius**4 * risk:.6e}")

    rng = np.random.default_rng(20261205)
    uniform = rng.dirichlet(np.ones(3), size=(4096, 8))[..., :2]
    fixed = np.broadcast_to(anchors, uniform[:, :4].shape)
    hybrid = np.concatenate((fixed, uniform[:, 4:]), axis=1)
    fixed_circle = np.broadcast_to(circle, uniform[:, :5].shape)
    hybrid_circle = np.concatenate((fixed_circle, uniform[:, 5:]), axis=1)
    print("design median_risk 90th_percentile 99th_percentile")
    for label, points in (
        ("four_fixed_four_uniform", hybrid),
        ("five_fixed_three_uniform", hybrid_circle),
        ("eight_uniform", uniform),
    ):
        quantiles = np.quantile(_risk(np, points, gram), [0.5, 0.9, 0.99])
        print(label, *(f"{value:.6g}" for value in quantiles))


if __name__ == "__main__":
    main()
