"""Replay type-reduced optimal sites and sensitivity on interval graphs."""

from importlib import import_module
from itertools import product
from typing import Any

Edge = tuple[int, int, int]


def _chart(np: Any, sites: Any) -> tuple[Any, Any]:
    nodes = np.r_[0, sites, 1]
    powers = np.arange(len(nodes))
    cardinal = np.linalg.inv(nodes[:, None] ** powers)
    monomial_gram = 1 / (powers[:, None] + powers + 1)
    return cardinal, cardinal.T @ monomial_gram @ cardinal


def _structure(
    classes: tuple[int, ...], edges: tuple[Edge, ...], degrees: tuple[int, ...]
) -> tuple[list[tuple[int, ...]], dict[tuple[int, int, int], int], list[int]]:
    indices = []
    cursor = len(classes)
    incidence: list[dict[tuple[int, int], int]] = [{} for _ in classes]
    multiplicities = [0] * len(degrees)
    for left, right, kind in edges:
        following = cursor + degrees[kind] - 1
        indices.append((left, *range(cursor, following), right))
        cursor = following
        multiplicities[kind] += 1
        for side, vertex in enumerate((left, right)):
            key = (kind, side)
            incidence[vertex][key] = incidence[vertex].get(key, 0) + 1
    profiles: dict[int, dict[tuple[int, int], int]] = {}
    for category, profile in zip(classes, incidence, strict=True):
        assert profiles.setdefault(category, profile) == profile
    a = {
        (category, kind, side): count
        for category, profile in profiles.items()
        for (kind, side), count in profile.items()
    }
    return indices, a, multiplicities


def _check(
    np: Any,
    optimize: Any,
    name: str,
    classes: tuple[int, ...],
    edges: tuple[Edge, ...],
    degrees: tuple[int, ...],
    weights: tuple[float, ...],
) -> Any:
    indices, incidence, multiplicities = _structure(classes, edges, degrees)
    boundaries = np.cumsum([d - 1 for d in degrees])[:-1]

    def charts(sites: Any) -> list[tuple[Any, Any]]:
        return [_chart(np, chart_sites) for chart_sites in np.split(sites, boundaries)]

    def reduced(sites: Any) -> float:
        split = np.split(sites, boundaries)
        if any(np.any(np.diff(np.r_[0, x, 1]) <= 0) for x in split):
            return float("inf")
        energies = [w * np.diag(gram) for w, (_, gram) in zip(weights, charts(sites), strict=True)]
        vertex_energy = {category: 0.0 for category in classes}
        for (category, kind, side), count in incidence.items():
            vertex_energy[category] += count * energies[kind][0 if side == 0 else -1]
        vertices = sum(np.sqrt(vertex_energy[c]) for c in classes)
        interiors = sum(m * np.sqrt(e[1:-1]).sum() for m, e in zip(multiplicities, energies, strict=True))
        return float(vertices + interiors)

    initial = np.concatenate([np.arange(1, d) / d for d in degrees])
    optimum = optimize.minimize(
        reduced, initial, method="Nelder-Mead", options={"xatol": 1e-11, "maxiter": 2000}
    )
    assert optimum.success, optimum.message
    local = charts(optimum.x)
    size = len(classes) + sum(degrees[kind] - 1 for _, _, kind in edges)
    gram = np.zeros((size, size))
    for (_, _, kind), ids in zip(edges, indices, strict=True):
        gram[np.ix_(ids, ids)] += weights[kind] * local[kind][1]
    roots = np.sqrt(np.diag(gram))
    probabilities = roots / roots.sum()
    risk = roots.sum() ** 2
    np.testing.assert_allclose(risk, optimum.fun**2, rtol=1e-12)

    grid = np.linspace(0, 1, 257)
    split = np.split(optimum.x, boundaries)
    for (_, _, kind), ids in zip(edges, indices, strict=True):
        cardinal, _ = local[kind]
        basis = grid[:, None] ** np.arange(len(ids)) @ cardinal
        mass = probabilities[list(ids)]
        scaled_gram = gram[np.ix_(ids, ids)] / np.outer(mass, mass)
        sensitivity = np.einsum("si,ij,sj->s", basis, scaled_gram, basis)
        leading = cardinal[-1] @ scaled_gram @ cardinal[-1]
        factor = grid * (1 - grid) * np.prod((grid[:, None] - split[kind]) ** 2, axis=1)
        np.testing.assert_allclose((risk - sensitivity) / risk, leading * factor / risk, atol=1e-6)
    print(name, " ".join(f"{t:.8f}" for t in optimum.x), f"{risk:.9f}")
    return optimum.x


def main() -> None:
    np = import_module("numpy")
    optimize = import_module("scipy.optimize")
    print("graph optimal_sites risk_coefficient")
    for name, sides in (("star", (1, 5)), ("balanced", (3, 3)), ("unequal", (2, 3))):
        left, right = sides
        graph = tuple((u, v, 0) for u, v in product(range(left), range(left, left + right)))
        sites = _check(np, optimize, name, (0,) * left + (1,) * right, graph, (2,), (1 / len(graph),))
        if left == right:
            np.testing.assert_allclose(sites[0], 0.5, atol=1e-7)
        else:
            assert sites[0] > 0.5

    mixed = (
        *((i, 3 + i, 0) for i in range(3)),
        *((i, 6 + j, 1) for i, j in product(range(3), repeat=2) if i != j),
    )
    _check(np, optimize, "mixed_degree_and_weights", (0, 0, 0, 1, 1, 1, 2, 2, 2), mixed, (2, 3), (1 / 15, 2 / 15))


if __name__ == "__main__":
    main()
