"""Check bounded graph search against independent subset enumeration."""

from itertools import combinations, permutations, product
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



def test_mixed_parity_cycle_square_rounds_by_matching(monkeypatch):
    from tools.risk_research import robust_bounded_cover

    size = 6
    demands: dict[tuple[int, int], int] = {}
    for step, demand in ((1, 3), (2, 2)):
        for i in range(size):
            j = (i + step) % size
            demands[min(i, j), max(i, j)] = demand
    # Both first-neighbor edges and a second-neighbor edge make this triangle.
    assert all(edge in demands for edge in ((0, 1), (1, 2), (0, 2)))

    def unexpected(*args):
        pytest.fail("The deficit cycle is bipartite")

    monkeypatch.setattr(robust_bounded_cover, "_minimum_cover", unexpected)
    matching = [(u, v) for i in range(0, size, 2) for u, v in ((i, i + 1), (i + 1, i))]
    counts = robust_bounded_cover.minimum_rounded_cover_increments([3] * size, demands, matching)
    assert sum(counts) == 9
    assert set(counts) == {1, 2}
    assert all(counts[u] + counts[v] >= demand for (u, v), demand in demands.items())


def test_parity_coloring_and_matching_formula_on_all_small_doubled_witnesses():
    size = 4
    edges = tuple(combinations(range(size), 2))
    for tail in product((0, 1), repeat=size - 1):
        labels = (0, *tail)
        for twice in product(range(1, 5), repeat=size):
            demands = {}
            for u, v in edges:
                largest = (twice[u] + twice[v]) // 2
                demands[u, v] = largest - ((largest - (labels[u] ^ labels[v])) % 2)
            floors = tuple(value // 2 for value in twice)
            deficits = [(u, v) for (u, v), demand in demands.items() if floors[u] + floors[v] < demand]
            colors = tuple(label ^ (floor % 2) for label, floor in zip(labels, floors, strict=True))
            assert all(colors[u] != colors[v] for u, v in deficits)

            choices = (range(lo, (value + 1) // 2 + 1) for lo, value in zip(floors, twice, strict=True))
            minimum = min(
                sum(candidate)
                for candidate in product(*choices)
                if all(candidate[u] + candidate[v] >= demand for (u, v), demand in demands.items())
            )
            matching_size = max(
                k
                for k in range(size // 2 + 1)
                if any(len({vertex for edge in group for vertex in edge}) == 2 * k for group in combinations(deficits, k))
            )
            assert minimum == sum(floors) + matching_size


def test_blockwise_parity_certificate_is_stronger_than_either_global_condition():
    demands = {(0, 1): 1, (1, 2): 2, (2, 3): 2, (0, 3): 2, (0, 4): 3, (0, 5): 3, (4, 5): 2}
    assert sum(demands[edge] for edge in ((0, 1), (1, 2), (2, 3), (0, 3))) % 2 == 1
    assert all(edge in demands for edge in ((0, 4), (0, 5), (4, 5)))

    twice = (3, 1, 3, 1, 3, 3)
    assert all(twice[u] + twice[v] >= 2 * demand for (u, v), demand in demands.items())
    lower = tuple(value // 2 for value in twice)
    deficit = {edge for edge, demand in demands.items() if sum(lower[i] for i in edge) < demand}
    assert deficit == {(1, 2), (2, 3), (0, 3), (0, 4), (0, 5)}
    assert all((u in {0, 2}) != (v in {0, 2}) for u, v in deficit)
    assert min(
        sum(y)
        for y in product(*(range(n, n + 2) for n in lower))
        if all(y[u] + y[v] >= demand for (u, v), demand in demands.items())
    ) == sum(lower) + 2


def test_block_certificate_matches_odd_cycle_parity_on_all_five_vertex_supports():
    size = 5
    vertices = tuple(range(size))
    edge_bits = {edge: 1 << i for i, edge in enumerate(combinations(vertices, 2))}
    edges = tuple((u, v, bit) for (u, v), bit in edge_bits.items())

    def edge_mask(cycle):
        return sum(
            edge_bits[min(u, v), max(u, v)]
            for u, v in zip(cycle, (*cycle[1:], cycle[0]), strict=True)
        )

    odd_cycles = {
        edge_mask(cycle)
        for length in (3, 5)
        for cycle in permutations(vertices, length)
        if cycle[0] == min(cycle) and cycle[1] < cycle[-1]
    }
    label_masks = tuple(
        sum(bit for u, v, bit in edges if (labels >> u ^ labels >> v) & 1)
        for labels in range(1 << size)
    )

    def connected(subset, support):
        reached = {subset[0]}
        for _ in subset:
            for u, v, bit in edges:
                if support & bit and u in subset and v in subset and (u in reached or v in reached):
                    reached.update((u, v))
        return len(reached) == len(subset)

    subsets = [
        (subset, sum(bit for u, v, bit in edges if u in subset and v in subset))
        for count in range(3, size + 1)
        for subset in combinations(vertices, count)
    ]
    checked = 0
    for support in range(1 << len(edges)):
        odd = [cycle for cycle in odd_cycles if cycle & support == cycle]
        # Check all induced biconnected nonbipartite subgraphs by
        # vertex deletion. Including smaller ones is redundant: every
        # such subgraph lies within a block and inherits its labels.
        blocks = []
        for subset, mask in subsets:
            block = mask & support
            if any(cycle & block == cycle for cycle in odd) and all(
                connected(tuple(v for v in subset if v != deleted), block) for deleted in subset
            ):
                blocks.append((block, {label & block for label in label_masks}))
        demands = support
        while True:
            certificate = all(demands & block in attainable for block, attainable in blocks)
            cycle_condition = all((cycle & demands).bit_count() % 2 == 0 for cycle in odd)
            assert certificate == cycle_condition
            checked += 1
            if not demands:
                break
            demands = (demands - 1) & support
    assert checked == 3 ** len(edges)


def _mixed_block_edges(kind: str, vertices: tuple[int, ...]) -> tuple[tuple[int, int], ...]:
    if kind == "cycle":
        return tuple(zip(vertices, (*vertices[1:], vertices[0]), strict=True))
    if kind == "bipartite":
        return tuple((u, v) for u in vertices[:2] for v in vertices[2:])
    return tuple(combinations(vertices, 2))


def _conditioned_block_covers(size: int, blocks: list[tuple[str, tuple[int, ...]]]) -> tuple[list[set[int]], set[int]]:
    from tools.risk_research.robust_bipartite_evaluation import minimum_bipartite_evaluation_counts

    costs = [(0, 1)] * size
    choices: dict[tuple[int, int], set[int]] = {}
    differences_seen: set[int] = set()
    for index in reversed(range(len(blocks))):
        kind, vertices = blocks[index]
        root, *children = vertices
        edges = _mixed_block_edges(kind, vertices)
        neighbors = {v if u == root else u for u, v in edges if root in (u, v)}
        difference = {v: costs[v][1] - costs[v][0] for v in children}
        differences_seen.update(difference.values())
        baseline = sum(costs[v][0] for v in children)
        block_costs = []
        for state in (0, 1):
            forced = {v for v in children if difference[v] <= 0}
            if not state:
                forced.update(neighbors)
            remaining = [v for v in children if v not in forced]
            if kind == "clique":
                cover = set(remaining[1:])
            elif kind == "cycle":
                cover = set()
                run = 0
                for v in children:
                    run = run + 1 if v not in forced else 0
                    if run and run % 2 == 0:
                        cover.add(v)
            else:
                residual = [(u, v) for u, v in edges if u in remaining and v in remaining]
                counts = minimum_bipartite_evaluation_counts(size, residual)
                cover = {v for v, count in enumerate(counts) if count > 1}
            choices[index, state] = forced | cover
            block_costs.append(baseline + sum(difference[v] for v in forced) + len(cover))
        costs[root] = costs[root][0] + block_costs[0], costs[root][1] + block_costs[1]

    covers = []
    for state in (0, 1):
        selected = {0} if state else set()
        for index, (_, vertices) in enumerate(blocks):
            selected.update(choices[index, int(vertices[0] in selected)])
        assert len(selected) == costs[0][state]
        covers.append(selected)
    return covers, differences_seen


def test_mixed_block_cover_reconstructs_both_root_states_with_attachment_penalties():
    rng = Random(138728)

    def check(size, blocks):
        covers, differences = _conditioned_block_covers(size, blocks)
        edges = [edge for kind, vertices in blocks for edge in _mixed_block_edges(kind, vertices)]
        masks = [(1 << u) | (1 << v) for u, v in edges]
        optimum = [size, size]
        for selected in range(1 << size):
            if all(selected & edge for edge in masks):
                state = selected & 1
                optimum[state] = min(optimum[state], selected.bit_count())
        for state, cover in enumerate(covers):
            assert int(0 in cover) == state
            assert len(cover) == optimum[state]
            assert all(u in cover or v in cover for u, v in edges)
        assert all(value <= 1 for value in differences)
        return differences

    # The odd cycle gives zero incremental cost at vertex 1. The
    # complete bipartite block and the two bridges give negative costs.
    assert check(
        14,
        [
            ("clique", (0, 1, 2, 3)),
            ("cycle", (1, 4, 5, 6, 7)),
            ("bipartite", (2, 8, 9, 10, 11)),
            ("clique", (3, 12)),
            ("clique", (3, 13)),
        ],
    ) >= {-1, 0, 1}

    for _ in range(16):
        kinds = ["clique", "cycle", "bipartite"]
        rng.shuffle(kinds)
        blocks = []
        size = 1
        for kind in kinds:
            order = 4 if kind == "clique" else 5
            blocks.append((kind, (rng.randrange(size), *range(size, size + order - 1))))
            size += order - 1
        check(size, blocks)


def _has_admissible_odd_cycle(size: int, demands: dict[tuple[int, int], int]) -> bool:
    for length in range(3, size + 1, 2):
        for cycle in permutations(range(size), length):
            if cycle[0] != min(cycle) or cycle[1] > cycle[-1]:
                continue
            edges = [tuple(sorted((u, v))) for u, v in zip(cycle, (*cycle[1:], cycle[0]), strict=True)]
            if any(edge not in demands for edge in edges):
                continue
            values = [demands[min(u, v), max(u, v)] for u, v in edges]
            if sum(values) % 2 == 0:
                continue
            twice = {cycle[0]: sum((-1)**i * d for i, d in enumerate(values))}
            for i in range(1, length):
                twice[cycle[i]] = 2 * values[i - 1] - twice[cycle[i - 1]]
            if min(twice.values()) >= 0 and all(
                twice[u] + twice[v] >= 2 * demand
                for (u, v), demand in demands.items() if u in twice and v in twice
            ):
                return True
    return False


def _has_nonbipartite_deficit_witness(size: int, demands: dict[tuple[int, int], int]) -> bool:
    # Coordinates on tight edges are at most the largest demand. Other
    # coordinates may be capped there while preserving feasibility.
    cap = max(demands.values(), default=0)
    colorings = tuple(product((0, 1), repeat=size))
    for twice in product(range(2 * cap + 1), repeat=size):
        if any(twice[u] + twice[v] < 2 * d for (u, v), d in demands.items()):
            continue
        deficits = [(u, v) for (u, v), d in demands.items() if twice[u] // 2 + twice[v] // 2 < d]
        if len(deficits) >= 3 and not any(all(c[u] != c[v] for u, v in deficits) for c in colorings):
            return True
    return False


def test_odd_cycle_obstruction_matches_half_integral_witness_enumeration():
    edges = tuple(combinations(range(4), 2))
    for weights in product((0, 1, 2), repeat=len(edges)):
        demands = {edge: weight for edge, weight in zip(edges, weights, strict=True) if weight}
        assert _has_admissible_odd_cycle(4, demands) == _has_nonbipartite_deficit_witness(4, demands)

    cycle = {(0, 1): 1, (1, 2): 1, (2, 3): 1, (3, 4): 1, (0, 4): 1}
    for vertex_count, demands, has_obstruction in (
        (5, cycle, True),
        (6, {**cycle, (0, 5): 2}, True),
        (5, {**cycle, (0, 2): 2}, False),
        (3, {(0, 1): 1, (1, 2): 1, (0, 2): 5}, False),
    ):
        assert _has_admissible_odd_cycle(vertex_count, demands) == has_obstruction
        assert _has_nonbipartite_deficit_witness(vertex_count, demands) == has_obstruction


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
