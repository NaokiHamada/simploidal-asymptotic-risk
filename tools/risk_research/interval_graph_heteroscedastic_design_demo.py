"""Replay optimal polynomially weighted graph sites and the affine transition."""

from importlib import import_module
from collections.abc import Callable
from math import sqrt
from typing import Any


def _check_affine(np: Any) -> None:
    gram = np.diag([1, 1 / 3])
    grid = np.linspace(-1, 1, 257)
    grid_basis = np.stack([np.ones_like(grid), grid], axis=1)
    print("epsilon risk endpoint_risk zero_budget")
    for epsilon in (1 / 4, 1.0, 3.0, 6.0):
        slope = min(1 / (1 + sqrt(3 * epsilon)), 1 / (1 + epsilon))
        optimum = np.diag([(1 - slope) / epsilon, slope])
        inverse = np.linalg.inv(optimum)
        risk = np.trace(gram @ inverse)
        numerator = np.einsum("si,ij,sj->s", grid_basis, inverse @ gram @ inverse, grid_basis)
        assert np.max(numerator / (epsilon + grid**2) - risk) < 1e-12

        radius_squared = min(sqrt(epsilon / 3), 1)
        equivalent_pair = np.diag([1, radius_squared]) / (epsilon + radius_squared)
        np.testing.assert_allclose(equivalent_pair, optimum, atol=1e-12)
        q0 = max((sqrt(3 * epsilon) - epsilon) / (1 + sqrt(3 * epsilon)), 0)
        endpoints_center = (1 - q0) * np.eye(2) / (1 + epsilon) + np.diag([q0 / epsilon, 0])
        np.testing.assert_allclose(endpoints_center, optimum, atol=1e-12)
        endpoint_risk = 4 * (1 + epsilon) / 3
        if epsilon < 3:
            assert risk < endpoint_risk
        else:
            np.testing.assert_allclose(risk, endpoint_risk, atol=1e-12)
        print(f"{epsilon:.2f}", f"{risk:.9f}", f"{endpoint_risk:.9f}", f"{q0:.9f}")


def _saturated_design(
    np: Any, sites: Any, products_on_edges: tuple[Callable[[Any], Any], ...]
) -> tuple[Any, Any, list[Any]]:
    powers = np.arange(3)
    monomial_gram = 1 / (powers[:, None] + powers + 1)
    gram = np.zeros((5, 5))
    products = np.zeros(5)
    cardinal_bases = []
    for edge, site in enumerate(sites):
        indices = [0, 2 * edge + 1, 2 * edge + 2]
        nodes = np.array([0, site, 1])
        cardinal = np.linalg.inv(nodes[:, None] ** powers)
        cardinal_bases.append(cardinal)
        gram[np.ix_(indices, indices)] += cardinal.T @ monomial_gram @ cardinal / 2
        products[indices] = products_on_edges[edge](nodes)
    return gram, products, cardinal_bases


def _check_two_edges(
    np: Any, optimize: Any, products_on_edges: tuple[Callable[[Any], Any], ...], name: str
) -> None:
    def value(sites: Any) -> float:
        gram, products, _ = _saturated_design(np, sites, products_on_edges)
        return float(np.sqrt(products * np.diag(gram)).sum() ** 2)

    optimum = optimize.minimize(
        value,
        [0.5, 0.5],
        method="Nelder-Mead",
        bounds=[(0.001, 0.999)] * 2,
        options={"xatol": 1e-11, "maxiter": 1000},
    )
    assert optimum.success
    gram, products, cardinal_bases = _saturated_design(np, optimum.x, products_on_edges)
    roots = np.sqrt(products * np.diag(gram))
    masses = roots / roots.sum()
    inverse = products / masses
    scaled_gram = gram * np.outer(inverse, inverse)
    grid = np.linspace(0, 1, 257)
    for edge, (site, cardinal) in enumerate(zip(optimum.x, cardinal_bases, strict=True)):
        indices = [0, 2 * edge + 1, 2 * edge + 2]
        local_gram = scaled_gram[np.ix_(indices, indices)]
        leading = cardinal[-1] @ local_gram @ cardinal[-1]
        basis = grid[:, None] ** np.arange(3) @ cardinal
        numerator = np.einsum("si,ij,sj->s", basis, local_gram, basis)
        gap = optimum.fun * products_on_edges[edge](grid) - numerator
        expected = leading * grid * (1 - grid) * (grid - site) ** 2
        if name == "polynomial" or edge == 0:
            np.testing.assert_allclose(gap / optimum.fun, expected / optimum.fun, atol=1e-6)
        else:
            assert np.min((gap - expected) / optimum.fun) > -1e-6
        np.testing.assert_allclose(gap[[0, -1]], 0, atol=1e-10)
    print(name, *(f"{site:.8f}" for site in optimum.x), f"{optimum.fun:.9f}", f"{value([0.5, 0.5]):.9f}")


def main() -> None:
    np = import_module("numpy")
    _check_affine(np)
    optimize = import_module("scipy.optimize")
    print("two_glued_quadratics left_site right_site optimum midpoint")

    def left(x: Any) -> Any:
        return 2 + x + x**2

    _check_two_edges(np, optimize, (left, lambda x: 2 - x + x**3), "polynomial")
    _check_two_edges(np, optimize, (left, lambda x: 2 - np.sin(np.pi * x)), "smooth")


if __name__ == "__main__":
    main()
