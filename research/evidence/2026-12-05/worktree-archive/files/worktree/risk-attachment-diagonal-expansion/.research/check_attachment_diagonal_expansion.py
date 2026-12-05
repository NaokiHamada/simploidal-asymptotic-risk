from functools import lru_cache
from itertools import combinations, product
from random import Random


def direct_transport(r, directed, cap):
    n = len(r)
    row_neighbors = [{j for i, j in directed if i==v} for v in range(n)]

    @lru_cache(None)
    def run(i, remaining):
        if i == n:
            return 0
        limits = [
            min(r[i], remaining[j]) if j in row_neighbors[i]
            else min(cap[i], remaining[j]) if i == j else 0
            for j in range(n)
        ]
        best = 0
        for values in product(*(range(hi+1) for hi in limits)):
            mass = sum(values)
            if mass <= r[i]:
                best = max(best, mass+run(i+1, tuple(a-b for a, b in zip(remaining, values))))
        return best

    return run(0, tuple(r))


def buys(r, c, b, edges):
    return [
        x for x in product(*(range(v+1) for v in b))
        if direct_transport(r, edges, [a+t for a, t in zip(c, x)]) == sum(r)
    ]


def verify(r, c, b, undirected):
    edges = [(i, j) for e in undirected for i, j in (e, e[::-1])]
    free_deficit = sum(r)-direct_transport(r, edges, c)
    independent = []
    for bits in range(1 << len(r)):
        subset = {i for i in range(len(r)) if bits & (1 << i)}
        neighbors = {j for i, j in edges if i in subset}
        if not (subset & neighbors):
            independent.append((subset, sum(r[i]-c[i] for i in subset)-sum(r[j] for j in neighbors)))
    feasible = buys(r, c, b, edges)
    by_hall = [
        x for x in product(*(range(v+1) for v in b))
        if all(sum(x[i] for i in subset) >= threshold for subset, threshold in independent)
    ]
    assert feasible == by_hall
    low = [x for x in feasible if sum(x) == free_deficit]
    for x in feasible:
        assert any(all(a <= q for a, q in zip(y, x)) for y in low)
    if feasible:
        for k in ([0]*len(r), list(range(len(r))), list(range(len(r), 0, -1))):
            def cost(x):
                return sum(a*q for a, q in zip(k, x))
            assert min(map(cost, feasible)) == min(map(cost, low))
    return len(feasible)


def run():
    chain = [(0, 1), (1, 2)]
    assert direct_transport([1]*3, chain, [0]*3) == 2
    assert buys([1]*3, [0]*3, [1]*3, chain) == [(1, 1, 1)]
    assert verify([1]*3, [0]*3, [0, 0, 1], chain) == 1
    assert verify([1]*3, [0]*3, [0, 1, 0], chain) == 0
    assert verify([3, 3, 2], [0, 1, 1], [2, 1, 1], chain) > 0

    undirected_path = [(0, 1), (1, 0), (1, 2), (2, 1)]
    # Common price two gives cost two for capacity deficit one.
    assert min(2*sum(x) for x in buys([1]*3, [0]*3, [1, 0, 1], undirected_path)) == 2
    # After division by two, integer purchase 1 permits smaller purchase 1/2.
    assert buys([2, 3, 2], [0]*3, [2, 0, 0], undirected_path) == [(1, 0, 0), (2, 0, 0)]
    cases = feasible_count = purchases = 0
    states = [(0, 0, 0), (1, 0, 0), (1, 0, 1), (2, 0, 2), (2, 1, 1), (2, 2, 0)]
    edge_list = list(combinations(range(3), 2))
    for mask in range(8):
        edges = [e for i, e in enumerate(edge_list) if mask & (1 << i)]
        for vertex in product(states, repeat=3):
            result = verify(*map(list, zip(*vertex)), edges)
            feasible_count += bool(result)
            purchases += result
            cases += 1

    rng = Random(211)
    for _ in range(180):
        n = rng.randint(2, 4)
        edges = [(i, j) for i, j in combinations(range(n), 2) if rng.randrange(2)]
        r = [rng.randint(0, 3) for _ in range(n)]
        c = [rng.randint(0, q) for q in r]
        b = [rng.randint(0, q-z) for q, z in zip(r, c)]
        result = verify(r, c, b, edges)
        feasible_count += bool(result)
        purchases += result
        cases += 1
    print(f"{cases} residual networks ({feasible_count} feasible), {purchases} feasible integer purchases, all exact slice, Hall, and weighted comparisons passed")


if __name__ == "__main__":
    run()
