from itertools import combinations, product
from random import Random


def check(n, edges, weights):
    vertices = tuple(range(n))
    seen = 0
    covers = []
    for mask in range(1 << n):
        cover = {i for i in vertices if mask >> i & 1}
        if any(i not in cover and j not in cover for i, j in edges):
            continue
        outside = set(vertices) - cover
        defect = None
        for bits in product((0, 1), repeat=len(cover)):
            subset = {v for v, bit in zip(sorted(cover), bits) if bit}
            nearby = {
                j if i in subset else i
                for i, j in edges
                if (i in subset and j in outside) or (j in subset and i in outside)
            }
            gap = sum(weights[i] for i in subset) - sum(weights[j] for j in nearby)
            if gap > 0:
                defect = (subset, nearby, gap)
                break
        covers.append((cover, defect))
    for demand in (1, 2, 3):
        optimum = {}
        for refinement in (1, 2):
            limit = demand * refinement
            optimum[refinement] = min(
                sum(w * x for w, x in zip(weights, counts))
                for counts in product(range(limit + 1), repeat=n)
                if all(counts[i] + counts[j] >= limit for i, j in edges)
            )
        for cover, defect in covers:
            value = demand * sum(weights[v] for v in cover)
            assert (optimum[2] == 2 * value) == (defect is None)
            if demand >= 2:
                assert (optimum[1] == value) == (defect is None)
            if defect is None:
                assert optimum[1] == value
            else:
                subset, nearby, gap = defect
                refinement = 2 if demand == 1 else 1
                counts = [demand * refinement if v in cover else 0 for v in vertices]
                for v in subset:
                    counts[v] -= 1
                for v in nearby:
                    counts[v] += 1
                assert all(counts[i] + counts[j] >= demand * refinement for i, j in edges)
                assert sum(w * x for w, x in zip(weights, counts)) == value * refinement - gap
            seen += 1
    return seen


count = 0
rng = Random(162)
for n in range(2, 5):
    pairs = tuple(combinations(range(n), 2))
    for mask in range(1 << len(pairs)):
        edges = [pair for i, pair in enumerate(pairs) if mask >> i & 1]
        for weights in ([1] * n, [rng.randrange(1, 13) for _ in range(n)]):
            count += check(n, edges, weights)
for _ in range(20):
    n = 5
    edges = [pair for pair in combinations(range(n), 2) if rng.randrange(2)]
    count += check(n, edges, [rng.randrange(1, 13) for _ in range(n)])
print(f"{count:,} weighted-cover and demand cases checked against integer and half-grid enumeration")
