"""Compare bipartite target cuts against direct bounded allocation enumeration."""

from fractions import Fraction
from itertools import product
from math import ceil
from random import Random

from tools.risk_research.robust_bipartite_cut import (
    minimum_bipartite_edge_target_counts,
    minimum_weighted_bipartite_target_counts,
)


def test_bipartite_cut_matches_exact_enumeration():
    rng = Random(1534)
    for _ in range(100):
        size = rng.randrange(2, 6)
        split = rng.randrange(1, size)
        edges = tuple((u, v) for u in range(split) for v in range(split, size) if rng.randrange(3) == 0)
        target = Fraction(rng.randrange(3, 8), 8)
        active = {vertex for edge in edges for vertex in edge}
        upper = size + len(active) * (ceil(1 / target) - 1)

        def feasible(counts, edges=edges, target=target):
            return all(Fraction(1, 2 * counts[u]) + Fraction(1, 2 * counts[v]) <= target for u, v in edges)

        choices = [range(1, upper - size + 2) if v in active else (1,) for v in range(size)]
        expected = min(sum(counts) for counts in product(*choices) if sum(counts) <= upper and feasible(counts))
        result = minimum_bipartite_edge_target_counts(size, edges, target)
        assert sum(result) == expected
        assert feasible(result)


def test_star_optimum_can_use_more_than_the_uniform_count_on_its_center():
    edges = tuple((0, leaf) for leaf in range(1, 8))
    assert minimum_bipartite_edge_target_counts(9, edges, Fraction(3, 5)) == (5,) + (1,) * 8
    assert minimum_bipartite_edge_target_counts(4, (), Fraction(1, 2)) == (1, 1, 1, 1)


def test_weighted_cut_handles_unequal_profiles_parallel_support_and_floors():
    profiles = [{0: Fraction(3, 4), leaf: Fraction(1, 4)} for leaf in range(1, 8)]
    profiles.extend(({1: Fraction(1)}, {0: Fraction(2, 3), 2: Fraction(1, 3)}))
    result = minimum_weighted_bipartite_target_counts(profiles, [1] * 9, Fraction(1, 2))
    assert sum(result) == 13
    assert all(sum(coefficient / result[v] for v, coefficient in profile.items()) <= Fraction(1, 2) for profile in profiles)
    assert minimum_weighted_bipartite_target_counts([{}], [1, 2, 3], Fraction(1, 2)) == (1, 2, 3)


def test_weighted_cut_matches_exact_small_bipartite_allocations():
    rng = Random(701)
    for _ in range(140):
        size = rng.randrange(2, 6)
        split = rng.randrange(1, size)
        target = Fraction(rng.randrange(4, 9), 8)
        minima = [rng.randrange(1, 3) for _ in range(size)]
        profiles = []
        for u in range(split):
            for v in range(split, size):
                if rng.randrange(3) == 0:
                    profiles.append({u: Fraction(rng.randrange(1, 5), 8), v: Fraction(rng.randrange(1, 5), 8)})
        profiles.append({rng.randrange(size): Fraction(rng.randrange(1, 9), 8)})
        cap = max(ceil(sum(profile.values()) / target) for profile in profiles)
        upper = sum(max(floor, cap) for floor in minima)

        def feasible(counts, profiles=profiles, target=target):
            return all(sum(c / counts[v] for v, c in profile.items()) <= target for profile in profiles)

        choices = [range(floor, upper - sum(minima) + floor + 1) for floor in minima]
        expected = min(sum(counts) for counts in product(*choices) if sum(counts) <= upper and feasible(counts))
        result = minimum_weighted_bipartite_target_counts(profiles, minima, target)
        assert sum(result) == expected
        assert feasible(result)


def test_breakpoints_skip_arbitrarily_wide_constant_requirements():
    scale = 10**60
    epsilon = Fraction(1, scale**3)
    profiles = [{0: 1 - epsilon, leaf: epsilon} for leaf in (1, 2, 3)]
    assert minimum_weighted_bipartite_target_counts(profiles, [1] * 4, Fraction(1, scale)) == (scale + 1, 1, 1, 1)
