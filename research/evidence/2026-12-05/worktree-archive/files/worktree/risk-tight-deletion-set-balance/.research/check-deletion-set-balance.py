from collections import deque
from fractions import Fraction
from itertools import combinations, product
from random import Random


def color(vertices, edges, excluded):
    adjacent = {v: [] for v in vertices - excluded}
    for u, v in edges:
        if u in adjacent and v in adjacent:
            adjacent[u].append(v)
            adjacent[v].append(u)
    state = {}
    for root in adjacent:
        if root in state:
            continue
        state[root] = 0
        classes = [set(), set()]
        next_vertices = deque([root])
        while next_vertices:
            u = next_vertices.popleft()
            classes[state[u]].add(u)
            for v in adjacent[u]:
                if v in state:
                    assert state[v] != state[u]
                else:
                    state[v] = 1 - state[u]
                    next_vertices.append(v)
        yield tuple(classes)


def check(dual, deletion):
    vertices = set(v for edge in dual for v in edge)
    prices = {v: sum(y for edge, y in dual.items() if v in edge) for v in vertices}
    picked = set(deletion)
    imbalance = 0
    for parts in color(vertices, dual, deletion):
        costs = [sum(prices[u] for u in part) for part in parts]
        imbalance += abs(costs[0] - costs[1])
        picked.update(parts[costs.index(min(costs))])
    deletion_weight = sum(prices[v] for v in deletion)
    internal = sum(y for (u, v), y in dual.items() if u in deletion and v in deletion)
    assert imbalance <= deletion_weight - 2 * internal
    assert all(u in picked or v in picked for u, v in dual)
    cover = sum(prices[v] for v in picked)
    assert cover == Fraction(sum(prices.values()) + deletion_weight - imbalance, 2)
    return imbalance, cover


rng = Random(167303)
for _ in range(450):
    k = rng.randrange(1, 4)
    deletion = set(range(k))
    weights = {pair: Fraction(rng.randrange(1, 19), rng.randrange(1, 11)) for pair in combinations(sorted(deletion), 2)}
    first = k
    for _ in range(rng.randrange(1, 3)):
        split = first + rng.randrange(1, 3)
        end = split + rng.randrange(1, 3)
        for edge in product(range(first, split), range(split, end)):
            weights[edge] = Fraction(rng.randrange(1, 19), rng.randrange(1, 11))
        for u in deletion:
            v = rng.randrange(first, end)
            weights[u, v] = Fraction(rng.randrange(1, 19), rng.randrange(1, 11))
        first = end
    check(weights, deletion)

tiny = dict.fromkeys(((0, 1), (0, 2), (1, 2), (0, 3), (4, 5), (4, 6), (5, 6), (4, 7), (0, 4)), 0)
for e in ((0, 3), (1, 2), (4, 7), (5, 6)):
    tiny[e] = 1
assert check(tiny, {0, 4}) == (2, 4)
assert check(tiny, {1, 5}) == (0, 5)
assert min(sum(x) for x in product(range(4), repeat=8) if all(x[u] + x[v] >= 3 for u, v in tiny)) == 12
print("450 weighted deletion-set cases and exact balanced/unbalanced integer example")
