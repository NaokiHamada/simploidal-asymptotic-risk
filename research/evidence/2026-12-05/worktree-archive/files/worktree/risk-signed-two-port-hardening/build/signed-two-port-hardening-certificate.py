from itertools import combinations, product
from random import Random


def table(p, q, scale, a, b, h, base):
    u, v = scale - p, scale - q
    interaction = h * max(0, u + v - scale) if h >= 0 else h * min(u, v)
    return scale * base + a * u + b * v + interaction


def hard_rules(tables, weights):
    rules = []
    for i, j, a, b, h, _ in tables:
        if h > 0 and (weights[i] <= a + h or weights[j] <= b + h):
            rules.append((i, j, "or"))
        if h < 0 and weights[i] <= a:
            rules.append((j, i, "order"))
        if h < 0 and weights[j] <= b:
            rules.append((i, j, "order"))
    return rules


def satisfies(bits, scale, rules):
    return all(bits[i] + bits[j] >= scale if op == "or" else bits[i] <= bits[j] for i, j, op in rules)


def make_tables(rng, n):
    result = []
    for _ in range(rng.randint(3, 12)):
        i, j = rng.sample(range(n), 2)
        a, b = rng.randrange(5), rng.randrange(5)
        h = rng.randint(-min(a, b), 4)
        result.append((i, j, a, b, h, rng.randrange(7)))
    return result


rng = Random(911)
grid_networks = 0
active_rule_types = set()
for trial in range(240):
    n = rng.randint(3, 5)
    scale = rng.randint(1, 5)
    prices = [rng.randrange(8) for _ in range(n)]
    tables = make_tables(rng, n)
    old = [(i, j, "or") for i, j in combinations(range(n), 2) if rng.random() < 0.3]
    new = hard_rules(tables, prices)
    active_rule_types.update(op for _, _, op in new)
    old_min, new_min = float("inf"), float("inf")
    for x in product(range(scale + 1), repeat=n):
        if not satisfies(x, scale, old):
            continue
        cost = sum(xi * wi for xi, wi in zip(x, prices)) + sum(table(x[i], x[j], scale, a, b, h, c) for i, j, a, b, h, c in tables)
        old_min = min(old_min, cost)
        if satisfies(x, scale, new):
            new_min = min(new_min, cost)
    assert old_min == new_min
    grid_networks += 1

binary_networks = 0
for trial in range(550):
    n = 6
    tables = make_tables(rng, n)
    edges = {(i, j) for i, j in combinations(range(n), 2) if rng.random() < 0.24}
    old_min = min(
        sum(x) + sum(table(x[i], x[j], 1, a, b, h, c) for i, j, a, b, h, c in tables)
        for x in product(range(2), repeat=n)
        if all(x[i] or x[j] for i, j in edges)
    )
    cls = list(range(n))
    for i, j, _, _, h, _ in tables:
        if h < 0:
            first, last = cls[i], cls[j]
            cls = [first if v == last else v for v in cls]
    classes = set(cls)
    costs = {k: cls.count(k) for k in classes}
    offset = 0
    for i, j, a, b, h, c in tables:
        if h < 0:
            assert cls[i] == cls[j]
            discount = a + b + h
            costs[cls[i]] -= discount
            offset += c + discount
        else:
            costs[cls[i]] -= a
            costs[cls[j]] -= b
            offset += c + a + b
            if h > 0:
                edges.add((i, j))
    assert all(cost <= 1 for cost in costs.values())
    quotient = {(cls[i], cls[j]) for i, j in edges}
    forced = {k for k in classes if costs[k] <= 0 or (k, k) in quotient}
    remainder = sorted(classes - forced)
    offset += sum(costs[k] for k in forced)
    reduced = min(
        sum(x)
        for x in product(range(2), repeat=len(remainder))
        if all(i in forced or j in forced or x[remainder.index(i)] or x[remainder.index(j)] for i, j in quotient)
    )
    assert old_min == offset + reduced
    binary_networks += 1

assert active_rule_types == {"or", "order"}
print(f"{grid_networks} weighted binary and rational-grid networks, {binary_networks} integer unweighted quotient checks")

