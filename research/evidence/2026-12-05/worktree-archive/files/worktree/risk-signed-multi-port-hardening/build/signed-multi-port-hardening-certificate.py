from itertools import product
from random import Random


def set_term(bits, scale, vertices, coefficients, change):
    values = tuple(bits[i] for i in vertices)
    affine = sum(a * (scale - v) for a, v in zip(coefficients, values))
    extra = max(0, scale - sum(values)) if change >= 0 else scale - max(values)
    return affine + change * extra


def satisfied(bits, scale, sets, orders):
    return all(sum(bits[i] for i in part) >= scale for part in sets) and all(bits[i] >= bits[j] for i, j in orders)


rng = Random(551)
checked = 0
unit_quotients = 0
for trial in range(300):
    n = rng.randrange(4, 7)
    scale = rng.randrange(1, 5)
    terms = []
    for _ in range(rng.randrange(2, 8)):
        vertices = tuple(rng.sample(range(n), rng.randrange(1, n + 1)))
        h = rng.randrange(-3, 4)
        coefficients = tuple(rng.randrange(max(0, -h), max(0, -h) + 4) for _ in vertices)
        terms.append((vertices, coefficients, h))
    hard = [tuple(rng.sample(range(n), rng.randrange(2, n + 1))) for _ in range(2)]
    prices = [rng.randrange(8) for _ in range(n)]
    add_sets, orders = [], []
    for vertices, coefficients, h in terms:
        if h > 0 and any(prices[i] <= a + h for i, a in zip(vertices, coefficients)):
            add_sets.append(vertices)
        if h < 0:
            orders.extend((i, j) for i, a in zip(vertices, coefficients) if prices[i] <= a for j in vertices)
    base, reduced = float("inf"), float("inf")
    for bits in product(range(scale + 1), repeat=n):
        if not satisfied(bits, scale, hard, ()):
            continue
        value = sum(bits[i] * prices[i] for i in range(n)) + sum(set_term(bits, scale, *term) for term in terms)
        base = min(base, value)
        if satisfied(bits, scale, add_sets, orders):
            reduced = min(reduced, value)
    assert base == reduced
    checked += 1

    cls = list(range(n))
    for vertices, _, h in terms:
        if h < 0:
            members = {cls[i] for i in vertices}
            chosen = min(members)
            cls = [chosen if current in members else current for current in cls]
    classes = set(cls)
    coefficients = {group: cls.count(group) for group in classes}
    constant = 0
    quotient_sets = [set(cls[i] for i in part) for part in hard]
    for vertices, a, h in terms:
        if h < 0:
            group = cls[vertices[0]]
            assert all(cls[i] == group for i in vertices)
            discount = sum(a) + h
            constant += discount
            coefficients[group] -= discount
        else:
            constant += sum(a)
            for i, cost in zip(vertices, a):
                coefficients[cls[i]] -= cost
            if h > 0:
                quotient_sets.append(set(cls[i] for i in vertices))
    assert max(coefficients.values()) <= 1
    selected = {group for group in coefficients if coefficients[group] <= 0}
    remaining = sorted(classes - selected)
    remaining_sets = [part for part in quotient_sets if not part & selected]
    constant += sum(coefficients[group] for group in selected)
    quotient_min = constant + min(
        sum(bits)
        for bits in product(range(2), repeat=len(remaining))
        if all(any(bits[remaining.index(group)] for group in part) for part in remaining_sets)
    )
    direct_min = min(
        sum(bits) + sum(set_term(bits, 1, *term) for term in terms)
        for bits in product(range(2), repeat=n)
        if satisfied(bits, 1, hard, ())
    )
    assert quotient_min == direct_min
    unit_quotients += 1

star_checks = 0
for arity in range(2, 11):
    for _ in range(100):
        scale = rng.randrange(1, 18)
        ports = tuple(rng.randrange(scale + 1) for _ in range(arity))
        h = rng.randrange(1, 7)
        weights = tuple(rng.randrange(h, h + 7) for _ in ports)
        result = min(
            h * hub + sum(w * max(scale - p, scale - hub) for p, w in zip(ports, weights))
            for hub in range(scale + 1)
        )
        assert result == h * scale + set_term(ports, scale, tuple(range(arity)), weights, -h)
        star_checks += 1

print(f"{checked} signed weighted networks, {unit_quotients} integer hypergraph quotients, {star_checks} private hub checks")

