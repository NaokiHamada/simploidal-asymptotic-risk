"""Check bounded graph search against independent subset enumeration."""

from itertools import combinations
from random import Random

import pytest

from tools.risk_research.robust_bounded_cover import minimum_bounded_evaluation_counts


def test_bounded_robust_counts_match_exhaustive_vertex_subsets():
    rng = Random(91125)
    for _ in range(240):
        size = rng.randrange(1, 10)
        edges = tuple((u, v) for u, v in combinations(range(size), 2) if rng.randrange(4) == 0)
        result = minimum_bounded_evaluation_counts(size, edges)
        expected = next(
            k
            for k in range(size + 1)
            if any(all(u in cover or v in cover for u, v in edges) for cover in combinations(range(size), k))
        )
        assert sum(result) == size + expected
        assert all(result[u] + result[v] >= 3 for u, v in edges)


def test_bounded_robust_counts_on_odd_cycle_and_complete_graph():
    cycle = tuple((vertex, (vertex + 1) % 5) for vertex in range(5))
    assert sum(minimum_bounded_evaluation_counts(5, cycle)) == 8
    assert sum(minimum_bounded_evaluation_counts(6, combinations(range(6), 2))) == 11
    with pytest.raises(ValueError, match="distinct"):
        minimum_bounded_evaluation_counts(1, ((0, 0),))


def test_robust_cover_combines_disconnected_odd_components():
    edges = [(3 * i + u, 3 * i + v) for i in range(16) for u, v in ((0, 1), (0, 2), (1, 2))]
    counts = minimum_bounded_evaluation_counts(48, edges)
    assert sum(counts) == 80
    assert all(counts[u] + counts[v] >= 3 for u, v in edges)



def test_round_certified_half_integral_budget_only_covers_tight_fractional_edges():
    from tools.risk_research.robust_bounded_cover import minimum_rounded_cover_increments

    demands = {(0, 1): 3, (0, 2): 3, (1, 2): 3, (2, 3): 2, (3, 4): 2}
    matching = [(0, 1), (1, 2), (2, 0), (3, 4), (4, 3)]
    counts = minimum_rounded_cover_increments([3, 3, 3, 2, 2], demands, matching)
    assert sum(counts) == 7 and counts[3:] == (1, 1)
    assert all(counts[i] + counts[j] >= demand for (i, j), demand in demands.items())
    assert minimum_rounded_cover_increments([2, 2], {(0, 1): 2}, [(0, 1), (1, 0)]) == (1, 1)



def test_round_certified_half_integral_budget_uses_matching_for_bipartite_tight_edges(monkeypatch):
    from tools.risk_research import robust_bounded_cover

    def unexpected(*args):
        raise AssertionError("The tight graph is bipartite.")

    monkeypatch.setattr(robust_bounded_cover, "_minimum_cover", unexpected)
    demands = {(0, 1): 1, (1, 2): 1, (2, 3): 1, (0, 3): 1}
    matching = [(0, 1), (1, 0), (2, 3), (3, 2)]
    counts = robust_bounded_cover.minimum_rounded_cover_increments([1] * 4, demands, matching)
    assert sum(counts) == 2
    assert all(counts[i] + counts[j] >= demand for (i, j), demand in demands.items())



def test_round_certified_half_integral_budget_keeps_bipartite_components_on_matching(monkeypatch):
    from tools.risk_research import robust_bounded_cover

    original = robust_bounded_cover._minimum_cover

    def odd_component(edges):
        assert set(edges) == {(4, 5), (4, 6), (5, 6)}
        return original(edges)

    monkeypatch.setattr(robust_bounded_cover, "_minimum_cover", odd_component)
    demands = {(0, 1): 1, (1, 2): 1, (2, 3): 1, (0, 3): 1, (4, 5): 1, (4, 6): 1, (5, 6): 1}
    matching = [(0, 1), (1, 0), (2, 3), (3, 2), (4, 5), (5, 6), (6, 4)]
    counts = robust_bounded_cover.minimum_rounded_cover_increments([1] * 7, demands, matching)
    assert sum(counts) == 4
    assert all(counts[i] + counts[j] >= demand for (i, j), demand in demands.items())


def test_chart_cell_rounding_can_cost_more_than_an_allocation_outside_the_cell():
    from fractions import Fraction
    from tools.risk_research.robust_bounded_cover import minimum_chart_cell_rounding

    one, ten = Fraction(1), Fraction(10)
    charts = [{0: one, i: ten} for i in range(1, 4)]
    target = Fraction(43, 4)
    risks = [(one, one), *([(one, Fraction(1, 2))] * 3)]
    assert minimum_chart_cell_rounding([one, *([Fraction(21, 20)] * 3)], risks, charts, target) == (1, 2, 2, 2)
    assert Fraction(1, 2) + ten <= target


def test_chart_cell_rounding_combines_forced_increases_and_a_remaining_cover():
    from fractions import Fraction
    from tools.risk_research.robust_bounded_cover import minimum_chart_cell_rounding

    one, half = Fraction(1), Fraction(1, 2)
    target = Fraction(3, 2)
    charts = [
        {0: Fraction(6, 5), 1: Fraction(6, 5)},
        {0: Fraction(2)},
        {2: Fraction(3, 2), 3: half},
        {2: one, 3: one},
        *({i: one, j: one} for i, j in ((4, 5), (5, 6), (4, 6))),
    ]
    real = [Fraction(7, 4)] * 2 + [Fraction(3, 2)] * 5
    result = minimum_chart_cell_rounding(real, [(one, half)] * 7, charts, target)
    assert result[:4] == (2, 2, 2, 1)
    assert sum(result) == 12
    assert all(sum(a / result[i] for i, a in chart.items()) <= target for chart in charts)



def test_rounding_hit_sets_and_cuts_for_an_exact_chart_probability_box():
    from fractions import Fraction
    from tools.risk_research.robust_bounded_cover import maximal_infeasible_rounding_cut, rounding_single_hit_set
    from tools.risk_research.robust_box_charts import _maximizing_chart_weights

    one, third = Fraction(1), Fraction(1, 3)

    def feasible(chosen, private_gain=one):
        scores = [
            2 - (0 in chosen) - private_gain * (i in chosen)
            for i in (1, 2)
        ]
        weights = _maximizing_chart_weights(scores, [third] * 2, [third] * 2, third)
        return sum(a * b for a, b in zip(scores, weights, strict=True)) <= Fraction(4, 3)

    assert rounding_single_hit_set(3, feasible) == (None, (1, 2))
    assert rounding_single_hit_set(3, lambda chosen: feasible(chosen, Fraction(1, 4))) == ((0,), None)
    assert maximal_infeasible_rounding_cut(3, (), feasible) == (0, 2)
    assert maximal_infeasible_rounding_cut(3, (2,), feasible) == (0, 1)



@pytest.mark.parametrize("failed", [(1, True), (True, 1)])
def test_rounding_cut_rejects_invalid_indices_before_deduplication(failed):
    from tools.risk_research.robust_bounded_cover import maximal_infeasible_rounding_cut

    with pytest.raises(ValueError, match="valid infeasible subset"):
        maximal_infeasible_rounding_cut(2, failed, lambda chosen: 0 in chosen)



def test_rounding_hit_search_charges_before_copying_a_child():
    from tools.risk_research.robust_bounded_cover import _minimum_rounding_hit

    def charge(units):
        if units == 3:
            raise ArithmeticError("cannot allocate the three-item child")

    cuts = [frozenset((0,)), frozenset((1,)), frozenset(range(2, 22))]
    with pytest.raises(ArithmeticError, match="three-item child"):
        _minimum_rounding_hit(cuts, 3, charge)
