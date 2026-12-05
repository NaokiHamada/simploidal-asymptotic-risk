from fractions import Fraction
from itertools import product
from random import Random


def private_price(k, demand, left_port, right_port):
    return min(
        k * (a + b) + (k - 1) * c
        for a, b, c in product(range(demand + 1), repeat=3)
        if a + left_port >= demand
        and b + right_port >= demand
        and min(a + b, a + c, b + c) >= demand
    )


rng = Random(241)
cases = 0
for demand in (1, 3, 5):
    prices = {
        (k, left, right): private_price(k, demand, left, right)
        for k in (2, 3, 4)
        for left, right in product(range(demand + 1), repeat=2)
    }
    for _ in range(30):
        r = 2 if demand == 5 else rng.choice((2, 3))
        sizes = (2, 3) + tuple(rng.choice((2, 3, 4)) for _ in range(r - 2))
        core = {(i, r + (i + 1) % r) for i in range(r)}
        core |= {(i, r + j) for i, j in product(range(r), repeat=2) if rng.randrange(2)}
        other_ports = list(range(r, 2 * r))
        rng.shuffle(other_ports)
        best = min(
            sum(counts) + sum(prices[k, counts[i], counts[other_ports[i]]] for i, k in enumerate(sizes))
            for counts in product(range(demand + 1), repeat=2 * r)
            if all(counts[i] + counts[j] >= demand for i, j in core)
        )
        assert best == (demand // 2) * (2 * r + sum(3 * k - 1 for k in sizes)) + r + sum(2 * k - 1 for k in sizes)
        cases += 1


for small, large, expected_added, expected_total in ((15, 20, 485, 2925), (32, 12, 544, 3296)):
    r = small + large
    edges = [(i, r + (i + shift) % r) for i in range(r) for shift in range(1, 15)]
    selected = set(range(r))
    n = 2 * r
    for i, k in enumerate([2] * small + [3] * large):
        a = range(n, n + k)
        b = range(n + k, n + 2 * k)
        c = range(n + 2 * k, n + 3 * k - 1)
        edges.extend(product(a, b))
        edges.extend(product(a, c))
        edges.extend(product(b, c))
        edges.extend((i, j) for j in a)
        edges.extend((r + i, j) for j in b)
        selected.update(b)
        selected.update(c)
        n += 3 * k - 1
    assert n + len(selected) == expected_added
    assert 8 * n + expected_added == expected_total
    risks = [1 - Fraction(1 + (vertex in selected), 16) for vertex in range(n)]
    assert all((risks[i] + risks[j]) / 2 <= Fraction(29, 32) for i, j in edges)
    print(f"{n} blocks, {len(edges)} charts, {expected_added} added, {expected_total} total")

print(f"matched exact integer enumeration on {cases} mixed cores at three odd demands")
