from fractions import Fraction as Q
from itertools import permutations
from random import Random

from check_directional_excess_cycle_rank import forest
from directed_oracle import direct, sets
from search_unicyclic_signed_net import budget_regions, fixed_interval


def undirected(arcs):
    return sorted((u, v, c) for (u, v), c in arcs.items() if u < v and c)


def cycle_core(cycle, margins, arcs):
    cycle_edges = {tuple(sorted(pair)) for pair in zip(cycle, cycle[1:] + cycle[:1])}
    remaining = [(u, v, c) for u, v, c in undirected(arcs) if (u, v) not in cycle_edges]
    components, location, chords = forest(len(margins), remaining)
    assert not chords and len({location[v] for v in cycle}) == len(cycle)
    totals = [sum(margins[v][0] - margins[v][1] for v, _, _ in components[location[root]]) for root in cycle]
    offsets = [0]
    for d in totals[1:]:
        offsets.append(offsets[-1] + d)
    assert offsets[0] - offsets[-1] == totals[0]
    K = sum(max(0, r - c) for r, c in margins)
    lo, hi = -max(offsets), -min(offsets)
    assert hi - lo <= sum(max(0, d) for d in totals) <= K
    return lo, hi, K


def residual(margins, arcs, chord, t):
    others = [(u, v, c) for u, v, c in undirected(arcs) if (u, v) != tuple(sorted(chord))]
    components, location, cotree = forest(len(margins), others)
    assert not cotree
    a, b = chord
    d = [r - c for r, c in margins]
    d[a] -= t
    d[b] += t
    directed_nets = [(a, b, arcs[a, b], t)]
    for comp in components:
        for v, parent, edge in reversed(comp[1:]):
            u, w, cap = others[edge]
            directed_nets.append((u, w, cap, d[v] if v == u else -d[v]))
            d[parent] += d[v]
        assert d[comp[0][0]] == 0
    r, c = map(list, zip(*margins))
    caps = {}
    for u, v, cap, amount in directed_nets:
        if abs(amount) > cap:
            return None
        caps[u, v] = caps[v, u] = cap - abs(amount)
        if amount < 0:
            u, v, amount = v, u, -amount
        r[u] -= amount
        c[v] -= amount
    assert r == c
    return (r, caps) if min(r) >= 0 else None


def residual_mode(problem, diagonal):
    if problem is None:
        return False
    r, caps = problem
    return direct([(v, v, min(up, v), 0) for v, up in zip(r, diagonal)], caps, ())


def verify(cycle, margins, arcs, free, paid, exhaustive):
    all_components, _, _ = forest(len(margins), undirected(arcs))
    if any(sum(margins[v][0] - margins[v][1] for v, _, _ in comp) for comp in all_components):
        all_open = [a if b is None else b for a, b in zip(free, paid)]
        assert fixed_interval(margins, arcs, all_open, (cycle[0], cycle[1])) is None
        return [], 0
    lo, hi, K = cycle_core(cycle, margins, arcs)
    chord = cycle[0], cycle[1]
    instances = {t: residual(margins, arcs, chord, t) for t in range(lo, hi + 1)}
    regions = list(budget_regions(margins, arcs, free, paid, chord))
    candidates = 0
    if exhaustive:
        sites = [i for i, p in enumerate(paid) if p is not None and p > free[i]]
        original_best = residual_best = None
        for selected in sets(sites):
            diagonal = [paid[i] if i in selected else a for i, a in enumerate(free)]
            original = fixed_interval(margins, arcs, diagonal, chord)
            for t, subproblem in instances.items():
                got = residual_mode(subproblem, diagonal)
                assert got == (original is not None and original[0] <= t <= original[1])
                candidates += 1
                if got:
                    residual_best = len(selected) if residual_best is None else min(residual_best, len(selected))
            if original is not None:
                original_best = len(selected) if original_best is None else min(original_best, len(selected))
        assert original_best == residual_best
    else:
        for fee, _, slices in regions:
            for a, b, selected in slices:
                diagonal = [paid[i] if i in selected else c for i, c in enumerate(free)]
                t = max(a, lo)
                assert t <= min(hi, b) and residual_mode(instances[t], diagonal)
                candidates += 1
    for budget, components, slices in regions:
        assert len(components) <= hi - lo + 1 <= K + 1
        for a, b, selected in slices:
            assert a == int(a) and b == int(b)
            assert max(lo, a) <= min(hi, b)
    return regions, candidates


def sharp(K, M):
    n = 2 * (K + 1)
    cycle = list(range(n))
    arcs = {}
    for u in cycle:
        v = (u + 1) % n
        arcs[u, v] = arcs[v, u] = M
    margins, free, paid = [], [], []
    for i in range(K + 1):
        delta = -1 if i < K else K
        margins.extend(((2 * M, 2 * M), (2 * M + max(0, delta), 2 * M + max(0, -delta))))
        free.extend((0, 2 * M))
        paid.extend((2 * M, None))
    regions, candidates = verify(cycle, margins, arcs, free, paid, K <= 4)
    assert regions[0][0] == K and regions[0][1] == [(t, t) for t in range(K + 1)]
    return candidates


if __name__ == '__main__':
    # The projection is continuous: t=0 is feasible, but no integral flow on this triangle has t=0.
    triangle = {(u, v): 1 for u in range(3) for v in range(3) if u != v}
    assert fixed_interval([(1, 1)] * 3, triangle, [0] * 3, (0, 1)) == (-1, 1)
    assert {int(p[0] == 1) - int(p[1] == 0) for p in permutations(range(3))
            if all(i != v for i, v in enumerate(p))} == {-1, 1}
    assert verify([0, 1, 2], [(1, 1)] * 3 + [(2, 1), (1, 2)], triangle,
                  [0, 0, 0, 2, 2], [None] * 5, True) == ([], 0)
    balanced = verify([0, 1, 2], [(1, 1)] * 3 + [(1, 0), (0, 1), (1, 1)],
                      {**triangle, (3, 4): 1, (4, 3): 1}, [0, 0, 0, 0, 0, 1], [None] * 6, True)
    assert balanced[0][0][1] == [(-1, 1)]
    exact = sum(sharp(K, K + 2) for K in range(1, 9)) + sharp(3, 2**160 + 17)
    print(f'9 sharp-family instances, {exact} fixed-net residual checks; odd triangle and two disconnected cases verified')
    rng = Random(265)
    checks = 0
    for sample in range(130):
        n = rng.randint(3, 7)
        d = rng.randint(3, n)
        cycle = list(range(d))
        arcs = {}
        for u, v in zip(cycle, cycle[1:] + [0]):
            arcs[u, v] = arcs[v, u] = rng.randint(1, 4)
        for i in range(d, n):
            u = rng.randrange(i)
            arcs[u, i] = arcs[i, u] = rng.randint(1, 4)
        row, col = [0] * n, [0] * n
        for (u, v), cap in arcs.items():
            load = rng.randrange(cap + 1)
            row[u] += load
            col[v] += load
        for i in range(n):
            diag = rng.randrange(5)
            row[i] += diag
            col[i] += diag
        if sample % 4 == 0:
            row[rng.randrange(n)] += 1
            col[rng.randrange(n)] += 1
        margins = list(zip(row, col))
        free = [rng.randint(0, min(r, c)) for r, c in margins]
        paid = [rng.randint(f, min(r, c)) if rng.randrange(4) else None for f, (r, c) in zip(free, margins)]
        _, num = verify(cycle, margins, arcs, free, paid, True)
        checks += num
    print(f'130 random reciprocal unicyclic instances with attached trees, {checks} exact fixed-net residual checks')
