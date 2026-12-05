from itertools import combinations, product
from random import Random


rng = Random(162)
checks = 0
positive = 0
for n in range(2, 5):
    vertices = range(n)
    pairs = tuple(combinations(vertices, 2))
    for graph in product((False, True), repeat=len(pairs)):
        edges = tuple(edge for edge, included in zip(pairs, graph) if included)
        for _ in range(8):
            # Integer units are one twelfth of the rational input price.
            dual = tuple(rng.randrange(7) for _ in edges)
            incident = tuple(sum(a for edge, a in zip(edges, dual) if v in edge) for v in vertices)
            weights = tuple(max(1, load + rng.randrange(4)) for load in incident)
            found = any(
                all(truth[u] or truth[v] for u, v in edges)
                and all(not a or truth[u] != truth[v] for (u, v), a in zip(edges, dual))
                and all(not truth[v] or incident[v] == weights[v] for v in vertices)
                for truth in product((0, 1), repeat=n)
            )
            for demand in (1, 3, 5):
                optimum = min(
                    sum(w * x for x, w in zip(counts, weights))
                    for counts in product(range(demand + 1), repeat=n)
                    if all(counts[u] + counts[v] >= demand for u, v in edges)
                )
                assert found == (optimum == demand * sum(dual))
                checks += 1
                positive += found
print(f"{checks:,} exact integer optimum comparisons, {positive:,} attained bounds")
