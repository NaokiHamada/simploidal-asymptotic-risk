"""Check side-strip scaling and replay eight-site risks with vertex neighborhoods removed."""

from fractions import Fraction
from importlib import import_module
from typing import Any

from .fifth_degree_hybrid_triangle_demo import _risk, _symbolic_geometry


def _check_scaling(sympy: Any) -> None:
    x, y, z, r, a, b, c, q0, q1, q2 = sympy.symbols("x y z r a b c q0 q1 q2")
    q = q0 + q1 * y + q2 * y**2
    polynomial = x * (a * x + b * y + c) + r * q
    product = x * y * (1 - x - y) * polynomial
    normalized = z * (r * a * z + b * y + c) + q
    assert sympy.expand(product.subs(x, r * z) - r**2 * z * y * (1 - r * z - y) * normalized) == 0
    hessian = sympy.hessian(normalized, (z, y))
    assert sympy.factor(hessian.det() - (4 * r * a * q2 - b**2)) == 0


def _sample_truncated(np: Any, rng: Any, rows: int, limit: float) -> Any:
    accepted = []
    count = 0
    while count < rows:
        batch = rng.dirichlet(np.ones(3), size=2 * (rows - count))
        retained = batch[batch.max(axis=1) <= limit]
        accepted.append(retained)
        count += len(retained)
    return np.concatenate(accepted)[:rows]


def main() -> None:
    np = import_module("numpy")
    sympy = import_module("sympy")
    _check_scaling(sympy)
    _, _, gram = _symbolic_geometry(np, sympy)
    rng = np.random.default_rng(20261207)
    trials, rows = 4096, 8
    epsilon = Fraction(1, 4)
    uniform = rng.dirichlet(np.ones(3), size=(trials, rows))
    truncated = _sample_truncated(np, rng, trials * rows, float(1 - epsilon)).reshape(trials, rows, 3)
    assert truncated.max() <= 1 - float(epsilon)
    print("seed=20261207 trials=4096 rows=8 kept_area_fraction", 1 - 3 * epsilon**2)
    print("design median_risk 90th_percentile 99th_percentile")
    for label, sites in (("uniform", uniform), ("without_vertex_neighborhoods", truncated)):
        risk = _risk(np, sites[..., :2], gram)
        print(label, *(f"{value:.6g}" for value in np.quantile(risk, [0.5, 0.9, 0.99])))


if __name__ == "__main__":
    main()
