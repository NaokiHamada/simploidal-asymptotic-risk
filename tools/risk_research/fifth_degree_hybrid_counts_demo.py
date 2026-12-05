"""Replay corner configurations across hybrid sample counts and fixed-site perturbations."""

from importlib import import_module
from itertools import product
from math import log
from typing import Any

from .fifth_degree_hybrid_triangle_demo import _risk, _symbolic_geometry


def _perturbed_corner_path(np: Any, sympy: Any) -> tuple[Any, float, float]:
    x, y = sympy.symbols("x y")
    a, b, s = map(sympy.Rational, ("1/4", "1/3", "1/12"))
    shift = sympy.Rational(1, 10000)
    sites = [
        (u + dx * shift, v + dy * shift)
        for (u, v), (dx, dy) in zip(
            product((a - s, a + s), (b - s, b + s)), ((1, 1), (2, -1), (-1, 1), (-1, -2)), strict=True
        )
    ]
    features = sympy.Matrix([[1, x, y, x * y]])
    design = sympy.Matrix.vstack(*(features.subs({x: u, y: v}) for u, v in sites))
    residuals = []
    for square in ((x - a) ** 2 - s**2, (y - b) ** 2 - s**2):
        values = sympy.Matrix([square.subs({x: u, y: v}) for u, v in sites])
        residuals.append(sympy.expand(square - (features * design.inv() * values)[0]))
    jacobian = sympy.Matrix(residuals).jacobian((x, y))
    assert all(jacobian.subs({x: u, y: v}).det() != 0 for u, v in sites)
    assert all(h.subs({x: u, y: v}) == 0 for h in residuals for u, v in sites)

    h1, h2 = residuals
    corner = {x: 0, y: 0}
    normal = h2.subs(corner) * h1 - h1.subs(corner) * h2
    assert normal.subs(corner) == 0
    assert all(sympy.diff(normal, coordinate).subs(corner) != 0 for coordinate in (x, y))
    fixed_x = a + 5 * s / 4
    roots = [float(root) for root in sympy.nroots(normal.subs(x, fixed_x))]
    fixed_y = max(roots)
    assert 0 < fixed_y < 1 - fixed_x
    return np.array(sites, dtype=float), float(fixed_x), fixed_y


def main() -> None:
    np = import_module("numpy")
    sympy = import_module("sympy")
    _, _, gram = _symbolic_geometry(np, sympy)
    sites, x, y = _perturbed_corner_path(np, sympy)
    corners = np.array([[1, 2], [2, 1], [3, 4], [1, 4], [4, 2]])
    radii = (4e-4, 2e-4)
    print("uniform_rows conditional_corner_risk_slope predicted_tail_power")
    for m in range(3, 7):
        risks = [
            _risk(np, np.vstack((sites, [x, y + radius], radius * corners[: m - 1])), gram)
            for radius in radii
        ]
        slope = log(risks[1] / risks[0]) / log(radii[0] / radii[1])
        assert abs(slope - 6) < 0.08
        print(m, f"{slope:.6f}", (2 * m - 1) / 6)

    t, u = sympy.symbols("t u", positive=True)
    area = t + sympy.integrate((t / u) * (1 + sympy.log(u / t)), (u, t, 1))
    expected = t * (1 - sympy.log(t) + sympy.log(t) ** 2 / 2)
    assert sympy.simplify(area - expected) == 0
    print("two_uniform_corner_integral", str(expected))


if __name__ == "__main__":
    main()
