from collections import defaultdict
from fractions import Fraction
from itertools import combinations, product
from math import inf
from random import Random


def cheapest(prices, admissible):
    incidences = defaultdict(list)
    for block, vertices in enumerate(admissible):
        for v in vertices:
            incidences[v].append(block)
    seen = set()

    def solve_vertex(v, parent):
        seen.add(v)
        costs = [(0, set()), (prices[v], {v})]
        for block in incidences[v]:
            if block == parent:
                continue
            children = [solve_vertex(child, block) for child in admissible[block] - {v}]
            best = [min(c, key=lambda state: state[0]) for c in children]
            base = sum(price for price, _ in best)
            members = set().union(*(sel for _, sel in best))
            added, replacement = min(
                ((one[0] - best[i][0], (members - best[i][1]) | one[1])
                 for i, (_, one) in enumerate(children)),
                default=(inf, members), key=lambda state: state[0],
            )
            omitted, selected = costs
            costs = [(omitted[0] + base + added, omitted[1] | replacement),
                     (selected[0] + base, selected[1] | members)]
        return costs

    chosen = set()
    price = 0
    for root in prices:
        if root not in seen:
            cost, vertices = min(solve_vertex(root, None), key=lambda state: state[0])
            chosen.update(vertices)
            price += cost
    return price, chosen


rng = Random(4581)
for _ in range(480):
    triangles = []
    eligible = []
    end = 1
    for _ in range(rng.randrange(1, 6)):
        triangle = (rng.randrange(end), end, end + 1)
        triangles.append(triangle)
        eligible.append(set(rng.sample(triangle, rng.randrange(1, 4))))
        end += 2
    prices = {v: Fraction(rng.randrange(1, 30), rng.randrange(1, 9)) for v in range(end)}
    value, chosen = cheapest(prices, eligible)
    assert all(chosen & block for block in eligible)
    assert value == sum(prices[v] for v in chosen)
    expected = min(sum(prices[v] for v in range(end) if bits >> v & 1)
                   for bits in range(1 << end)
                   if all(any(bits >> v & 1 for v in block) for block in eligible))
    assert value == expected

examples = ({0, 1, 2}, {0, 3, 4})
assert cheapest(dict(enumerate((1, 2, 2, 2, 2))), examples) == (1, {0})
edges = tuple(edge for triangle in examples for edge in combinations(triangle, 2))
assert min(sum(p * x for p, x in zip((1, 2, 2, 2, 2), counts, strict=True))
           for counts in product(range(4), repeat=5)
           if all(counts[u] + counts[v] >= 3 for u, v in edges)) == 14
print("480 exact incidence-forest selections; priced example optimum 14")
