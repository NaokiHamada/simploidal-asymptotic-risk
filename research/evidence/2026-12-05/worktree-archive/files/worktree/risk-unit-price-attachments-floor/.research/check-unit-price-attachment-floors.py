from itertools import combinations, product
from random import Random


rng = Random(166)
private_checks = 0
for _ in range(300):
    high = 4
    roots = rng.randrange(2, 5)
    root_floors = [rng.randrange(3) for _ in range(roots)]
    core = [(i, j, rng.randrange(1, high + 1)) for i, j in combinations(range(roots), 2) if rng.randrange(3)]
    tables = [[] for _ in range(roots)]
    raised = list(root_floors)
    constant = 0
    for root in range(roots):
        for _ in range(rng.randrange(1, 3)):
            n = rng.randrange(2, 5)
            floors = [rng.randrange(3) for _ in range(n)]
            edges = {(i, i + 1): rng.randrange(1, high + 1) for i in range(n - 1)}
            edges.update({
                (i, j): rng.randrange(1, high + 1)
                for i, j in combinations(range(n), 2) if (i - j) % 2 and rng.randrange(3) == 0
            })
            root_edges = [rng.randrange(high + 1) for _ in range(n)]
            profiles = [
                (sum(counts), max(demand - x for demand, x in zip(root_edges, counts)))
                for counts in product(*(range(floor, high + 1) for floor in floors))
                if all(counts[i] + counts[j] >= demand for (i, j), demand in edges.items())
            ]
            base = min(cost for cost, _ in profiles)
            values = [min(cost for cost, bound in profiles if bound <= k) for k in range(high + 1)]
            diffs = [b - a for a, b in zip(values, values[1:])]
            assert diffs == sorted(diffs) and max(diffs) <= 0
            first = next(k for k in range(root_floors[root], high + 1) if values[k] == base)
            assert all(values[k + 1] < values[k] for k in range(root_floors[root], first))
            raised[root] = max(raised[root], first)
            constant += base
            tables[root].append(values)
            private_checks += 1
    full = min(
        sum(counts) + sum(values[counts[i]] for i in range(roots) for values in tables[i])
        for counts in product(*(range(floor, high + 1) for floor in root_floors))
        if all(counts[i] + counts[j] >= demand for i, j, demand in core)
    )
    shifted = min(
        sum(counts)
        for counts in product(*(range(floor, high + 1) for floor in raised))
        if all(counts[i] + counts[j] >= demand for i, j, demand in core)
    )
    assert full == shifted + constant
print(f"300 exact cores and {private_checks} private bipartite components checked")
