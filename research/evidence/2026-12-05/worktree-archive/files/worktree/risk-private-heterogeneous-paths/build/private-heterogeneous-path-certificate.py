from functools import cache
from fractions import Fraction
from itertools import product
from random import Random


@cache
def private_total(demands, p, q):
    largest = max(demands)
    states = {p: 0}
    for d in demands[:-1]:
        states = {
            v: min(cost + v for u, cost in states.items() if u + v >= d)
            for v in range(largest + 1)
            if any(u + v >= d for u in states)
        }
    return min(cost for v, cost in states.items() if v + q >= demands[-1])


@cache
def matching_table(demands):
    result = {}
    for mask in product(range(2), repeat=len(demands)):
        if any(a and b for a, b in zip(mask, mask[1:])):
            continue
        state = mask[0], mask[-1]
        weight = sum(take * d for take, d in zip(mask, demands))
        result[state] = max(weight, result.get(state, 0))
    return tuple(result[p, q] for p, q in product(range(2), repeat=2))


def greedy(demands, p, q):
    privates = []
    for d in demands[:-1]:
        p = max(0, d - p)
        privates.append(p)
    privates[-1] = max(privates[-1], demands[-1] - q)
    return privates


rng = Random(1647)
path_cases = 0
for length in range(3, 12):
    for _ in range(46):
        demands = tuple(rng.randrange(10) for _ in range(length))
        a, cr, cl, both = matching_table(demands)
        left, right = cl - a, cr - a
        interaction = both + a - cl - cr
        assert (1 if length % 2 else -1) * interaction >= 0
        for p, q in (tuple(rng.randrange(13) for _ in range(2)) for j in range(17)):
            exact = private_total(demands, p, q)
            assert exact == max(a, cl - p, cr - q, both - p - q)
            if length % 2:
                assert exact == (
                    a + max(0, left - p) + max(0, right - q)
                    + max(0, interaction - max(0, p - left) - max(0, q - right))
                )
            else:
                x, y = max(0, left - p), max(0, right - q)
                assert exact == a + x + y - min(-interaction, x, y)
            privates = greedy(demands, p, q)
            assert sum(privates) == exact
            counts = [p, *privates, q]
            assert all(u + v >= d for u, v, d in zip(counts, counts[1:], demands))
            path_cases += 1

network_cases = 0
for _ in range(150):
    prices = tuple(Fraction(rng.randrange(1, 5), 4) for _ in range(3))
    paths = [
        (i, j, tuple(rng.randrange(5) for _ in range(rng.randint(3, 8))))
        for i, j in ((0, 1), (0, 2), (1, 2), (0, 1))
    ]
    floors = [0] * 3
    caps = [0] * 3
    edges = []
    centers = []
    constant = 0
    for i, j, demands in paths:
        a, cr, cl, both = matching_table(demands)
        caps[i] = max(caps[i], demands[0])
        caps[j] = max(caps[j], demands[-1])
        assert cl - a <= demands[0] and cr - a <= demands[-1]
        assert both - cr <= demands[0] and both - cl <= demands[-1]
        if len(demands) % 2:
            floors[i] = max(floors[i], cl - a)
            floors[j] = max(floors[j], cr - a)
            edges.append((i, j, max(0, both - a)))
        else:
            gamma = cl + cr - both - a
            floors[i] = max(floors[i], cl - a - gamma)
            floors[j] = max(floors[j], cr - a - gamma)
            centers.append((i, j, cl - a, cr - a))
        constant += a
    assignments = tuple(product(range(5), repeat=3))
    exact = min(
        sum(x * w for x, w in zip(counts, prices))
        + sum(private_total(d, counts[i], counts[j]) for i, j, d in paths)
        for counts in assignments
    )
    folded = constant + min(
        sum(x * w for x, w in zip(counts, prices))
        + sum(max(0, left - counts[i], right - counts[j]) for i, j, left, right in centers)
        for counts in assignments
        if all(x >= floor for x, floor in zip(counts, floors))
        and all(counts[i] + counts[j] >= d for i, j, d in edges)
    )
    assert exact == folded
    bounded = tuple(product(*(range(cap + 1) for cap in caps)))
    bounded_exact = min(
        sum(x * w for x, w in zip(counts, prices))
        + sum(private_total(d, counts[i], counts[j]) for i, j, d in paths)
        for counts in bounded
    )
    bounded_folded = constant + min(
        sum(x * w for x, w in zip(counts, prices))
        + sum(max(0, left - counts[i], right - counts[j]) for i, j, left, right in centers)
        for counts in bounded
        if all(x >= floor for x, floor in zip(counts, floors))
        and all(counts[i] + counts[j] >= d for i, j, d in edges)
    )
    assert bounded_exact == bounded_folded == exact
    network_cases += 1

print(f"{path_cases} varying-demand path states, {network_cases} mixed hardening networks, same networks with incident caps")

