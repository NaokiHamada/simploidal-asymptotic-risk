"""Replay uniformly evaluated quadratic and cubic loop designs."""

from importlib import import_module
from math import sqrt
from typing import Any


def _local(np: Any, sites: Any, *, loop: bool) -> tuple[Any, Any]:
    nodes = np.r_[-1, sites, 1]
    powers = np.arange(len(nodes))
    cardinal = np.linalg.inv(nodes[:, None] ** powers)
    if loop:
        cardinal[:, 0] += cardinal[:, -1]
        cardinal = cardinal[:, :-1]
    degrees = powers[:, None] + powers
    moment = np.where(degrees % 2 == 0, 1 / (degrees + 1), 0)
    return cardinal, cardinal.T @ moment @ cardinal


def _check_sensitivity(
    np: Any, cardinal: Any, gram: Any, probabilities: Any, local_indices: tuple[int, ...], sites: Any
) -> float:
    grid = np.linspace(-1, 1, 257)
    basis = grid[:, None] ** np.arange(cardinal.shape[0]) @ cardinal
    local = gram[np.ix_(local_indices, local_indices)]
    scales = probabilities[list(local_indices)]
    scaled = local / np.outer(scales, scales)
    risk = np.sqrt(np.diag(gram)).sum() ** 2
    leading = cardinal[-1] @ scaled @ cardinal[-1]
    sensitivity = np.einsum("si,ij,sj->s", basis, scaled, basis)
    factor = (1 - grid**2) * np.prod((grid[:, None] - np.asarray(sites)) ** 2, axis=1)
    np.testing.assert_allclose(risk - sensitivity, leading * factor, atol=1e-7)
    return float(risk)


def _single(np: Any, optimize: Any) -> None:
    sympy = import_module("sympy")
    x = sympy.symbols("x")
    cross = sympy.integrate(x**2 * (x**2 - 1) / 4, (x, -1, 1)) / 2
    assert cross == -sympy.Rational(1, 30)
    cardinal, gram = _local(np, [0.0], loop=True)
    np.testing.assert_allclose(np.diag(gram), [1 / 5, 8 / 15])
    weights = np.sqrt(np.diag(gram))
    quadratic = _check_sensitivity(np, cardinal, gram, weights / weights.sum(), (0, 1), [0.0])
    print("quadratic_loop", f"{quadratic:.9f}")

    def derivative(u: float) -> float:
        vertex = (u**2 - 2 * u / 3 + 1 / 5) / (1 - u) ** 2
        interior = 2 * (7 * u + 1) / (105 * u * (1 - u) ** 2)
        vertex_derivative = (4 / 15) * (5 * u - 1) / (1 - u) ** 3
        interior_derivative = 2 * (14 * u**2 + 3 * u - 1) / (105 * u**2 * (1 - u) ** 3)
        return vertex_derivative / (2 * sqrt(vertex)) + interior_derivative / sqrt(interior)

    u = optimize.brentq(derivative, (sqrt(65) - 3) / 28, 1 / 5)
    sites = [-sqrt(u), sqrt(u)]
    cardinal, gram = _local(np, sites, loop=True)
    weights = np.sqrt(np.diag(gram))
    cubic = _check_sensitivity(np, cardinal, gram, weights / weights.sum(), (0, 1, 2), sites)
    print("cubic_loop", f"{u:.9f}", f"{cubic:.9f}")


def _mixed(np: Any, optimize: Any) -> None:
    loop_cardinal, loop_gram = _local(np, [0.0], loop=True)
    loop_indices, edge_indices = (0, 1), (0, 2, 3)

    def components(site: float) -> tuple[Any, Any]:
        cardinal, edge_gram = _local(np, [site], loop=False)
        gram = np.zeros((4, 4))
        gram[np.ix_(loop_indices, loop_indices)] += loop_gram / 2
        gram[np.ix_(edge_indices, edge_indices)] += edge_gram / 2
        return cardinal, gram

    def value(site: float) -> float:
        _, gram = components(site)
        return float(np.sqrt(np.diag(gram)).sum() ** 2)

    optimum = optimize.minimize_scalar(value, bounds=(-0.99, 0.99), method="bounded", options={"xatol": 1e-12})
    assert optimum.success and optimum.x > 0 and optimum.fun < value(0.0)
    edge_cardinal, gram = components(optimum.x)
    weights = np.sqrt(np.diag(gram))
    probabilities = weights / weights.sum()
    _check_sensitivity(np, loop_cardinal, gram, probabilities, loop_indices, [0.0])
    risk = _check_sensitivity(np, edge_cardinal, gram, probabilities, edge_indices, [optimum.x])
    print("loop_and_ordinary_edge", f"{(1 + optimum.x) / 2:.9f}", f"{risk:.9f}", f"{value(0.0):.9f}")


def main() -> None:
    np = import_module("numpy")
    optimize = import_module("scipy.optimize")
    _single(np, optimize)
    _mixed(np, optimize)


if __name__ == "__main__":
    main()
