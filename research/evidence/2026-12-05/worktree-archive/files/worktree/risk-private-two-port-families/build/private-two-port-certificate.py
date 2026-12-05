from fractions import Fraction
from itertools import combinations, product
from random import Random


def path_cost(length, demand, p, q):
    states = {p: 0}
    for _ in range(length - 1):
        states = {
            vertex: min(cost + vertex for old, cost in states.items() if old + vertex >= demand)
            for vertex in range(demand + 1)
            if any(old + vertex >= demand for old in states)
        }
    return min(cost for vertex, cost in states.items() if vertex + q >= demand)


path_cases = 0
for length, demand in product(range(2, 15), range(1, 10)):
    for p, q in product(range(demand + 3), repeat=2):
        k, odd = divmod(length, 2)
        expected = k * demand + (max(0, demand - p - q) if odd else -min(p, q, demand))
        assert path_cost(length, demand, p, q) == expected
        path_cases += 1

rng = Random(8417)
tripartite_cases = 0
for _ in range(280):
    shores = [tuple(Fraction(rng.randint(1, 9), rng.randint(1, 7)) for j in range(rng.randint(1, 4))) for i in range(3)]
    groups = tuple(i for i, shore in enumerate(shores) for item in shore)
    prices = tuple(item for shore in shores for item in shore)
    a, b, c = tuple(map(sum, shores))
    maximum = max(a, b, c)
    for p, q in product(range(2), repeat=2):
        allowed = [
            subset
            for size in range(len(prices) + 1)
            for subset in combinations(range(len(prices)), size)
            if all(
                (groups[i] != 0 or p or i in subset) and (groups[i] != 1 or q or i in subset)
                for i in range(len(prices))
            )
            and all(i in subset or j in subset or groups[i] == groups[j] for i, j in combinations(range(len(prices)), 2))
        ]
        actual = min(sum(prices[i] for i in cover) for cover in allowed)
        predicted = (
            a + b + c - maximum
            + (maximum - max(b, c)) * (1 - p)
            + (maximum - max(a, c)) * (1 - q)
            + max(0, min(a, b) - c) * (1 - p) * (1 - q)
        )
        assert actual == predicted
        tripartite_cases += 1

network_cases = 0
for _ in range(160):
    demands = [
        (u, v, rng.randint(1, 3), rng.randint(1, 5))
        for u, v in combinations(range(4), 2)
    ]
    prices = [Fraction(rng.randint(0, 4), 4) for i in range(4)]
    assignments = list(product(range(4), repeat=4))
    options = [
        (
            sum(x[v] * prices[v] for v in range(4))
            + sum(path_cost(length, d, x[i], x[j]) for i, j, d, length in demands if length >= 2),
            all(x[i] + x[j] >= d for i, j, d, length in demands if length == 1),
            all(x[i] + x[j] >= d for i, j, d, length in demands if length % 2),
        )
        for x in assignments
    ]
    assert min(cost for cost, hard, _ in options if hard) == min(cost for cost, _, hardened in options if hardened)
    network_cases += 1

print(f"{path_cases} path instances, {tripartite_cases} weighted tripartite states, {network_cases} mixed networks")

