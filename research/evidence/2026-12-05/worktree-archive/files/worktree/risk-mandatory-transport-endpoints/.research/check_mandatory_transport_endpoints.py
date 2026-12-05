from fractions import Fraction
from itertools import product
from random import Random


def masses(left, right, edges, mp, mq):
    values = set()
    caps = [min(left[i], right[j]) for i, j in edges]
    for flows in product(*(range(cap+1) for cap in caps)):
        loads_p, loads_q = [0]*len(left), [0]*len(right)
        for (i, j), load in zip(edges, flows):
            loads_p[i] += load
            loads_q[j] += load
        if any(u > v or (i in mp and u != v) for i, (u, v) in enumerate(zip(loads_p, left))):
            continue
        if any(u > v or (i in mq and u != v) for i, (u, v) in enumerate(zip(loads_q, right))):
            continue
        values.add(sum(flows))
    return values


def max_value(left, right, edges):
    # Independent max-flow/min-cut evaluation by source-side subsets.
    return min(
        sum(v for i, v in enumerate(left) if not (bits & (1 << i)))
        + sum(right[j] for j in {j for i, j in edges if bits & (1 << i)})
        for bits in range(1 << len(left))
    )


def verify(left, right, edges, mp, mq):
    require_left = [v if i in mp else 0 for i, v in enumerate(left)]
    require_right = [v if i in mq else 0 for i, v in enumerate(right)]
    a_p, a_q = sum(require_left), sum(require_right)
    feasible = (
        max_value(require_left, right, edges) == a_p
        and max_value(left, require_right, edges) == a_q
    )
    beta = max_value(left, right, edges)
    overlap = max_value(require_left, require_right, edges)
    alpha = a_p+a_q-overlap
    actual = masses(left, right, edges, mp, mq)
    assert feasible == bool(actual)
    if feasible:
        assert actual == set(range(alpha, beta+1))
    return actual, (alpha, beta)


def run():
    assert verify([2, 2], [1, 2], [(0, 0), (0, 1), (1, 1)], {0}, {0}) == ({2, 3}, (2, 3))
    assert verify([2, 3], [1, 3], [(0, 0), (1, 1)], {0}, set()) == (set(), (2, 4))
    # Starting mandatory flow on 0--0 cannot reach value 2 by forward-only
    # increases. Its augmenting path reverses that edge.
    assert verify([1, 1, 1], [1, 1, 1], [(0, 0), (0, 1), (1, 0), (1, 2), (2, 1)], {0, 1}, {0, 1}) == ({2, 3}, (2, 3))
    exact_prices = verify([6, 6], [3, 6], [(0, 0), (0, 1), (1, 1)], {0}, {0})[0]
    assert {Fraction(v, 6) for v in exact_prices} == {Fraction(v, 6) for v in range(6, 10)}
    cases = yes = 0
    for mask in range(16):
        edges = [(i, j) for bit, (i, j) in enumerate(product(range(2), repeat=2)) if mask & (1 << bit)]
        for p, q in product(range(4), repeat=2):
            must_p = {i for i in range(2) if p & (1 << i)}
            must_q = {j for j in range(2) if q & (1 << j)}
            for prices in product([1, 2], repeat=4):
                yes += bool(verify(prices[:2], prices[2:], edges, must_p, must_q)[0])
                cases += 1
    rng = Random(209)
    for _ in range(480):
        n, m = rng.randrange(4), rng.randrange(4)
        left = [rng.randint(1, 4) for _ in range(n)]
        right = [rng.randint(1, 4) for _ in range(m)]
        edges = [(i, j) for i in range(n) for j in range(m) if rng.randrange(2)]
        must_p = {i for i in range(n) if rng.randrange(2)}
        must_q = {j for j in range(m) if rng.randrange(2)}
        yes += bool(verify(left, right, edges, must_p, must_q)[0])
        cases += 1
    print(f"{cases} brute-feasible-mass vs cut-formula cases ({yes} feasible) plus rational grid and reverse-path examples passed")


if __name__ == "__main__":
    run()
