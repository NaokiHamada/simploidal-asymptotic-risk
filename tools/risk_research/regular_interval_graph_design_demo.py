"""Replay globally optimal cubic designs on regular interval graphs."""

from importlib import import_module
from itertools import combinations
from math import sqrt
from typing import Any


def _energies(u: float) -> tuple[float, float]:
    vertex = (35 * u**2 - 28 * u + 9) / (105 * (1 - u) ** 2)
    interior = 2 * (7 * u + 1) / (105 * u * (1 - u) ** 2)
    return vertex, interior


def _radius_square(optimize: Any, valence: int) -> float:
    def derivative(u: float) -> float:
        vertex, interior = _energies(u)
        vertex_derivative = (42 * u - 10) / (105 * (1 - u) ** 3)
        interior_derivative = 2 * (14 * u**2 + 3 * u - 1) / (105 * u**2 * (1 - u) ** 3)
        return vertex_derivative / sqrt(valence * vertex) + interior_derivative / sqrt(interior)

    return float(optimize.brentq(derivative, (sqrt(65) - 3) / 28, 5 / 21))


def _check_integrals(sympy: Any) -> None:
    x, a = sympy.symbols("x a")
    cardinal = (
        (1 - x) * (x**2 - a**2) / (2 * (1 - a**2)),
        (x**2 - 1) * (x - a) / (2 * a * (1 - a**2)),
    )
    exact = (
        (35 * a**4 - 28 * a**2 + 9) / (105 * (1 - a**2) ** 2),
        2 * (7 * a**2 + 1) / (105 * a**2 * (1 - a**2) ** 2),
    )
    for polynomial, energy in zip(cardinal, exact, strict=True):
        assert sympy.simplify(sympy.integrate(polynomial**2, (x, -1, 1)) / 2 - energy) == 0


def _check_graph(
    np: Any, name: str, vertices: int, edges: tuple[tuple[int, int], ...], valence: int, u: float
) -> None:
    count = len(edges)
    nodes = np.array([-1, -sqrt(u), sqrt(u), 1])
    powers = np.arange(4)
    cardinal = np.linalg.inv(nodes[:, None] ** powers)
    degrees = powers[:, None] + powers
    monomial_gram = np.where(degrees % 2 == 0, 1 / (degrees + 1), 0)
    local_gram = cardinal.T @ monomial_gram @ cardinal
    np.testing.assert_allclose(np.diag(local_gram)[:2], _energies(u))

    indices = [(left, vertices + 2 * i, vertices + 2 * i + 1, right) for i, (left, right) in enumerate(edges)]
    gram = np.zeros((vertices + 2 * count, vertices + 2 * count))
    for ids in indices:
        gram[np.ix_(ids, ids)] += local_gram / count
    roots = np.sqrt(np.diag(gram))
    probabilities = roots / roots.sum()
    vertex, interior = _energies(u)
    expected = count * (2 * (sqrt(vertex / valence) + sqrt(interior))) ** 2
    np.testing.assert_allclose(roots.sum() ** 2, expected, atol=1e-12)

    grid = np.linspace(-1, 1, 257)
    evaluation = grid[:, None] ** powers @ cardinal
    for ids in indices:
        local = np.array(ids)
        inverse_weights = 1 / probabilities[local]
        quadratic = gram[np.ix_(local, local)] * np.outer(inverse_weights, inverse_weights)
        sensitivity = np.einsum("si,ij,sj->s", evaluation, quadratic, evaluation)
        leading = cardinal[-1] @ quadratic @ cardinal[-1]
        np.testing.assert_allclose(expected - sensitivity, leading * (1 - grid**2) * (grid**2 - u) ** 2,
                                   atol=1e-9)
    print(name, vertices, count, valence, f"{expected:.9f}")


def main() -> None:
    np = import_module("numpy")
    optimize = import_module("scipy.optimize")
    _check_integrals(import_module("sympy"))
    print("valence radius_squared per_edge_risk_coefficient")
    previous = 5 / 21
    for valence in (1, 2, 3, 4, 16, 100, 10000):
        u = _radius_square(optimize, valence)
        vertex, interior = _energies(u)
        assert u < previous
        previous = u
        print(valence, f"{u:.10f}", f"{4 * (sqrt(vertex / valence) + sqrt(interior)) ** 2:.9f}")

    print("graph vertices edges valence globally_optimal_coefficient")
    examples = (
        ("five_cycle", 5, tuple((i, (i + 1) % 5) for i in range(5)), 2),
        ("complete_four", 4, tuple(combinations(range(4), 2)), 3),
        ("complete_five", 5, tuple(combinations(range(5), 2)), 4),
    )
    for name, vertices, edges, valence in examples:
        _check_graph(np, name, vertices, edges, valence, _radius_square(optimize, valence))


if __name__ == "__main__":
    main()
