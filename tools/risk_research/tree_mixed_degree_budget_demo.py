"""Replay exact degree and observation allocation on a tree of Bézier interval charts."""

from fractions import Fraction
from importlib import import_module
from itertools import product
from math import sqrt
from typing import Any, NamedTuple

from .finite_marginals import minimum_marginal_allocation


class Edge(NamedTuple):
    left: int
    right: int
    weight: Fraction
    affine_bias: Fraction


class _Result(NamedTuple):
    risk: Fraction
    upgraded: tuple[int, ...]


def _store(table: dict[int, _Result], calls: int, trial: _Result) -> None:
    previous = table.get(calls)
    if previous is None or trial < previous:
        table[calls] = trial


def _child_costs(
    edge: Edge,
    index: int,
    parent_count: int,
    child_table: dict[tuple[int, int], _Result],
    budget: int,
) -> dict[int, _Result]:
    best: dict[int, _Result] = {}
    for (count, spent), child in child_table.items():
        if spent > budget:
            continue
        boundary = edge.weight * (Fraction(1, parent_count) + Fraction(1, count))
        affine = boundary / 3 + edge.affine_bias
        _store(best, spent, _Result(child.risk + affine, child.upgraded))
        proper = child.risk + Fraction(2, 15) * boundary
        per_interior = Fraction(8, 15) * edge.weight
        upgraded = (index, *child.upgraded)
        for interior in range(1, budget - spent + 1):
            _store(best, spent + interior, _Result(proper + per_interior / interior, upgraded))
    return best


def _tree_optimum(edges: tuple[Edge, ...], budget: int) -> _Result:
    vertices = len(edges) + 1
    # The vertices are numbered in parent-first order, with root zero.
    children: list[list[tuple[int, Edge]]] = [[] for _ in range(vertices)]
    for index, edge in enumerate(edges):
        children[edge.left].append((index, edge))
    tables: dict[int, dict[tuple[int, int], _Result]] = {}
    for vertex in range(vertices - 1, -1, -1):
        table = {}
        for count in range(1, budget + 1):
            merged = {count: _Result(Fraction(), ())}
            for index, edge in children[vertex]:
                options = _child_costs(edge, index, count, tables[edge.right], budget - count)
                combined: dict[int, _Result] = {}
                for spent, old in merged.items():
                    for extra, option in options.items():
                        if spent + extra <= budget:
                            trial = _Result(old.risk + option.risk, (*old.upgraded, *option.upgraded))
                            _store(combined, spent + extra, trial)
                merged = combined
            for spent, entry in merged.items():
                table[(count, spent)] = entry
        tables[vertex] = table
    return min(entry for (_, spent), entry in tables[0].items() if spent == budget)


def _enumerate_degrees(
    edges: tuple[Edge, ...], budget: int
) -> dict[tuple[int, ...], tuple[Fraction, tuple[int, ...]]]:
    results = {}
    for flags in product((False, True), repeat=len(edges)):
        costs = [Fraction()] * (len(edges) + 1)
        affine_bias = Fraction()
        active = []
        for i, (edge, quadratic) in enumerate(zip(edges, flags, strict=True)):
            factor = Fraction(2, 15) if quadratic else Fraction(1, 3)
            costs[edge.left] += factor * edge.weight
            costs[edge.right] += factor * edge.weight
            if quadratic:
                costs.append(Fraction(8, 15) * edge.weight)
                active.append(i)
            else:
                affine_bias += edge.affine_bias
        counts = minimum_marginal_allocation(costs, [1] * len(costs), budget)
        risk = affine_bias + sum(cost / count for cost, count in zip(costs, counts, strict=True))
        results[tuple(active)] = risk, counts
    return results


def _prediction_sites(optimize: Any) -> None:
    def endpoint(transfer: float) -> float:
        return 1 / 5 - transfer / 5 + 2 * transfer**2 / 15

    def derivative(t: float) -> float:
        left, right = (1 - t) / (2 * t), t / (2 * (1 - t))
        proper = 2 * t * (1 - t)
        left_slope = -(4 * left - 3) / (60 * t**2 * sqrt(endpoint(left)))
        right_slope = sqrt(2) * (4 * right - 3) / (60 * (1 - t) ** 2 * sqrt(endpoint(right)))
        middle_slope = -2 * (2 - 4 * t) / (sqrt(15) * proper**2)
        return left_slope + right_slope + middle_slope

    def risk(t: float) -> float:
        left, right = (1 - t) / (2 * t), t / (2 * (1 - t))
        return (sqrt(endpoint(left)) + sqrt(2 * endpoint(right)) + 1 / (sqrt(15) * t * (1 - t))) ** 2

    location = float(optimize.brentq(derivative, 0.5, 0.9))
    assert derivative(0.5) < 0 and risk(location) < risk(0.5)
    print(f"two_edge_prediction_site={location:.8f} risk={risk(location):.8f} midpoint={risk(0.5):.8f}")


def _mixed_polynomial_sites(np: Any, optimize: Any) -> None:
    # Each polynomial column uses affine endpoint functions or (t-t**2)t**k.
    quadratic = np.array([[1, 0, 0, 0, 0, 0], [-1, 1, 0, 1, 0, 0], [0, 0, 0, -1, 0, 0]])
    cubic = np.array([[1, 0, 0, 0, 0, 0], [-1, 0, 1, 0, 1, 0], [0, 0, 0, 0, -1, 1], [0, 0, 0, 0, 0, -1]])
    polynomials = quadratic, cubic
    gram = np.zeros((6, 6))
    for weight, coefficients in zip((0.4, 0.6), polynomials, strict=True):
        powers = np.arange(len(coefficients))
        monomial_gram = 1 / (1 + powers[:, None] + powers)
        gram += weight * coefficients.T @ monomial_gram @ coefficients

    def rows(sites: Any, coefficients: Any) -> Any:
        return sites[:, None] ** np.arange(len(coefficients)) @ coefficients

    def system(sites: Any) -> tuple[Any, Any, Any, float]:
        evaluation = np.vstack((np.eye(6)[:3], rows(sites[:1], quadratic), rows(sites[1:], cubic)))
        cardinal = np.linalg.inv(evaluation)
        roots = np.sqrt(np.einsum("ij,ij->j", cardinal, gram @ cardinal))
        masses = roots / roots.sum()
        inverse = np.linalg.inv(evaluation.T @ (masses[:, None] * evaluation))
        return evaluation, masses, inverse @ gram @ inverse, float(roots.sum() ** 2)

    def criterion(sites: Any) -> tuple[Any, Any]:
        evaluation, masses, cap, value = system(sites)
        derivative = np.vstack((
            rows(sites[:1], np.arange(1, 3)[:, None] * quadratic[1:]),
            rows(sites[1:], np.arange(1, 4)[:, None] * cubic[1:]),
        ))
        slope = -2 * masses[3:] * np.einsum("si,ij,sj->s", derivative, cap, evaluation[3:])
        return value, slope

    starting = np.array([0.5, 1 / 3, 2 / 3])
    order = optimize.LinearConstraint([[0, -1, 1]], 0.01, np.inf)
    result = optimize.minimize(criterion, starting, jac=True, bounds=[(0.03, 0.97)] * 3,
                               constraints=order, method="SLSQP", options={"ftol": 1e-14})
    assert result.success and np.linalg.norm(result.jac) < 1e-6
    design, weights, cap, value = system(result.x)
    grid = np.linspace(0, 1, 257)
    for coefficients, sites in zip(polynomials, (result.x[:1], result.x[1:]), strict=True):
        evaluation = rows(grid, coefficients)
        leading = coefficients[-1] @ cap @ coefficients[-1]
        actual = value - np.einsum("si,ij,sj->s", evaluation, cap, evaluation)
        expected = leading * grid * (1 - grid) * np.prod((grid[:, None] - sites) ** 2, axis=1)
        np.testing.assert_allclose(actual, expected, atol=1e-6)
    print("mixed_polynomial_sites", *(f"{site:.9f}" for site in result.x))
    print("mixed_polynomial_masses", *(f"{mass:.9f}" for mass in weights))
    print(f"mixed_polynomial_risk={value:.9f} equispaced={criterion(starting)[0]:.9f}")
    budget = 40
    target = budget * weights
    counts = np.floor(target).astype(int)
    leftovers = budget - int(counts.sum())
    counts[np.argsort(counts - target)[:leftovers]] += 1
    assert counts.min() >= 1 and counts.sum() == budget
    information = design.T @ (counts[:, None] * design)
    integer_risk = np.trace(np.linalg.solve(information, gram))
    rounding_loss = value / budget**2 * ((counts - target) ** 2 / counts).sum()
    np.testing.assert_allclose(integer_risk - value / budget, rounding_loss, atol=1e-13)
    print("mixed_polynomial_integer_counts", counts.tolist(), f"rounding_loss={rounding_loss:.9f}")


def main() -> None:
    budget = 40
    edges = (
        Edge(0, 1, Fraction(1, 20), Fraction(27, 100 * budget)),
        Edge(1, 2, Fraction(1, 20), Fraction(281, 1000 * budget)),
        Edge(2, 3, Fraction(1, 200), Fraction()),
        Edge(3, 4, Fraction(179, 200), Fraction()),
    )
    assert sum(edge.weight for edge in edges) == 1
    exact = _enumerate_degrees(edges, budget)
    best = _tree_optimum(edges, budget)
    baseline = exact[()][0]
    assert best.upgraded == (0, 1) and best.risk == min(risk for risk, _ in exact.values())
    assert all(exact[(i,)][0] > baseline for i in range(len(edges)))
    assert exact[(0, 1)][0] < baseline
    print("upgraded_edges counts risk_difference_from_all_affine")
    for configuration in ((), (0,), (1,), (2,), (3,), (0, 1)):
        risk, counts = exact[configuration]
        print(configuration, counts, risk - baseline)
    optimize = import_module("scipy.optimize")
    _prediction_sites(optimize)
    _mixed_polynomial_sites(import_module("numpy"), optimize)


if __name__ == "__main__":
    main()
