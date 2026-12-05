from itertools import combinations, product
from random import Random

rng = Random(167)
checks = 0
match_checks = 0
for n in range(2, 5):
    vertices = set(range(n))
    possible = tuple(combinations(range(n), 2))
    for included in product((0, 1), repeat=len(possible)):
        edges = [pair for pair, bit in zip(possible, included) if bit]
        if not edges:
            continue
        covers = [
            cover for flags in product((0, 1), repeat=n)
            if all((cover := {i for i, bit in enumerate(flags) if bit}).intersection(edge) for edge in edges)
        ]
        for weights in ([1] * n, [rng.randrange(1, 8) for _ in range(n)]):
            demands = [rng.randrange(1, 5) for _ in edges]
            q = max(demands)
            strongest = [e for e, d in zip(edges, demands) if d == q]
            minima = []
            for refinement in (1, 2):
                minimum = min(
                    sum(w * x for w, x in zip(weights, counts))
                    for counts in product(range(q * refinement + 1), repeat=n)
                    if all(counts[u] + counts[v] >= d * refinement for (u, v), d in zip(edges, demands))
                )
                minima.append(minimum)
            for cover in covers:
                outside = vertices - cover
                has_defect = False
                for size in range(1, len(cover) + 1):
                    for subset in combinations(cover, size):
                        matched_neighbors = {
                            v if u in subset else u
                            for u, v in strongest
                            if (u in subset and v in outside) or (v in subset and u in outside)
                        }
                        has_defect |= sum(weights[v] for v in subset) > sum(weights[v] for v in matched_neighbors)
                cost = q * sum(weights[v] for v in cover)
                assert (minima[1] == 2 * cost) == (not has_defect)
                if q >= 2:
                    assert (minima[0] == cost) == (not has_defect)
                checks += 1
            if weights == [1] * n:
                target = min(map(len, covers))
                matching = any(
                    len({v for edge in subset for v in edge}) == 2 * target
                    for subset in combinations(strongest, target)
                )
                assert (minima[1] == 2 * q * target) == matching
                match_checks += 1
print(f"{checks} weighted cover decisions and {match_checks} strongest matching checks")
