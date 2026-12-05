from fractions import Fraction
from itertools import product
from random import Random


def check(components, edge_weights):
    vertices = {v for edge in edge_weights for v in edge}
    prices = {v: sum(y for e, y in edge_weights.items() if v in e) for v in vertices}
    imbalance = 0
    chosen = {0}
    for left, right in components:
        difference = sum(prices[u] for u in left) - sum(prices[v] for v in right)
        assert difference == sum(edge_weights.get((0, u), 0) for u in left) - sum(edge_weights.get((0, v), 0) for v in right)
        imbalance += abs(difference)
        chosen.update(left if difference <= 0 else right)
    lower = sum(prices.values()) / 2
    assert imbalance <= prices[0]
    assert all(u in chosen or v in chosen for u, v in edge_weights)
    cut_price = sum(prices[v] for v in chosen)
    assert cut_price == lower + (prices[0] - imbalance) / 2
    optimum = min(sum(prices[v] for v in vertices if mask >> v & 1)
                  for mask in range(1 << len(vertices))
                  if all((mask >> u) & 1 or (mask >> v) & 1 for u, v in edge_weights))
    assert lower <= optimum <= cut_price
    return cut_price, prices


rng = Random(30697)
for _ in range(400):
    components = []
    weights = {}
    position = 1
    for _ in range(rng.randrange(1, 3)):
        split = position + rng.randrange(1, 3)
        end = split + rng.randrange(1, 3)
        left, right = tuple(range(position, split)), tuple(range(split, end))
        components.append((left, right))
        for edge in product(left, right):
            weights[edge] = Fraction(rng.randrange(1, 17), rng.randrange(1, 11))
        for v in rng.sample(left + right, rng.randrange(1, len(left + right) + 1)):
            weights[(0, v)] = Fraction(rng.randrange(1, 17), rng.randrange(1, 11))
        position = end
    check(components, weights)


diamond = {(0, 1): Fraction(1, 2), (0, 2): Fraction(5, 4), (0, 3): Fraction(5, 4),
           (1, 2): Fraction(3, 4), (1, 3): Fraction(3, 4)}
cover, prices = check([((1,), (2, 3))], diamond)
assert sum(prices.values()) == 9 and cover == 5
assert min(sum(prices[v] * counts[v] for v in prices) for counts in product(range(4), repeat=4)
           if all(counts[a]+counts[b] >= 3 for a, b in diamond)) == 14
print("400 exact weighted residual tests; diamond optimum 14, sharp color imbalance 2")
