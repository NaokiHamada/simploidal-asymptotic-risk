"""Replay exact degree and observation allocation on a tree of Bézier interval charts."""

from fractions import Fraction
from itertools import product
from typing import NamedTuple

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


if __name__ == "__main__":
    main()
