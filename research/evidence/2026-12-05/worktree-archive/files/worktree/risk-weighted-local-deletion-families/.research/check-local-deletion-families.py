from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import inf
from random import Random


def recurrence(prices, families):
    members = [set().union(*options) for options in families]
    incidence = defaultdict(list)
    for index, vertices in enumerate(members):
        for v in vertices:
            incidence[v].append(index)
    visited = set()

    def vertex(v, parent=None):
        visited.add(v)
        subtotal = [0, prices[v]]
        for block in incidence[v]:
            if block == parent:
                continue
            costs = {u: vertex(u, block) for u in members[block] - {v}}
            base = sum(min(pair) for pair in costs.values())
            extra = {u: pair[1] - min(pair) for u, pair in costs.items()}
            for selected in (0, 1):
                subtotal[selected] += base + min(
                    (sum(extra[u] for u in option - {v})
                     for option in families[block] if selected or v not in option), default=inf)
        return subtotal

    value = 0
    for v in prices:
        if v not in visited:
            value += min(vertex(v))
    return value


rng = Random(91525)
for _ in range(500):
    end = 1
    families = []
    for _ in range(rng.randrange(1, 4)):
        clique = (rng.randrange(end), end, end + 1, end + 2)
        pairs = [set(pair) for pair in combinations(clique, 2)]
        families.append(rng.sample(pairs, rng.randrange(1, 7)))
        end += 3
    prices = {u: Fraction(rng.randrange(1, 19), rng.randrange(1, 8)) for u in range(end)}
    masks = [[sum(1 << u for u in option) for option in family] for family in families]
    reference = min(sum(prices[u] for u in range(end) if choice >> u & 1)
                    for choice in range(1 << end)
                    if all(any(choice & wanted == wanted for wanted in options) for options in masks))
    assert recurrence(prices, families) == reference

blocks = ((0, 1, 2, 3), (0, 4, 5, 6))
prices = (1, 2, 2, 2, 2, 2, 2)
assert recurrence(dict(enumerate(prices)), [[set(pair) for pair in combinations(clique, 2)] for clique in blocks]) == 5
edges = tuple(edge for clique in blocks for edge in combinations(clique, 2))
dual = {edge: Fraction(1, 6) if 0 in edge else Fraction(11, 12) for edge in edges}
assert all(sum(weight for edge, weight in dual.items() if u in edge) == price for u, price in enumerate(prices))
assert 3 * sum(dual.values()) == Fraction(39, 2)
assert min(sum(p*x for p,x in zip(prices, counts, strict=True)) for counts in product(range(4), repeat=7)
           if all(counts[u]+counts[v]>=3 for u,v in edges)) == 22
print("500 explicit deletion-family forests; deletion price 5, LP 39/2, integer optimum 22")
