from itertools import combinations, product
from random import Random

rng = Random(172)


def certifies(cover, edges, labels, weights):
    for size in range(1, len(cover) + 1):
        for members in combinations(cover, size):
            chosen = set(members)
            neighbors = set()
            for u, v, d in edges:
                if u in chosen and v not in cover and labels[u] == d:
                    neighbors.add(v)
                if v in chosen and u not in cover and labels[v] == d:
                    neighbors.add(u)
            if sum(weights[u] for u in chosen) > sum(weights[v] for v in neighbors):
                return False
    return True


tested = 0
for n in range(2, 5):
    vertices = set(range(n))
    pairs = tuple(combinations(range(n), 2))
    for mask in range(1, 2 ** len(pairs)):
        edges = [(u, v, rng.randrange(1, 4)) for i, (u, v) in enumerate(pairs) if mask >> i & 1]
        weights = [rng.randrange(1, 8) for _ in vertices]
        q = max(d for _, _, d in edges)
        minima = [
            min(
                sum(w * x for w, x in zip(weights, counts))
                for counts in product(range(q * scale + 1), repeat=n)
                if all(counts[u]+counts[v]>=d*scale for u, v, d in edges)
            )
            for scale in (1, 2)
        ]
        for mask_c in range(1, 2 ** n):
            cover = {i for i in vertices if mask_c >> i & 1}
            if any(u not in cover and v not in cover for u, v, _ in edges):
                continue
            labels = {
                u: max([1] + [d for a, b, d in edges if u in (a, b)]) + rng.randrange(2)
                for u in cover
            }
            bound = sum(weights[i] * labels[i] for i in cover)
            found = certifies(cover, edges, labels, weights)
            assert found == (minima[1] == 2*bound)
            if all(labels[u]+labels[v]>=d+2 for u, v, d in edges if u in cover and v in cover):
                assert found == (minima[0] == bound)
            tested += 1

for seed in range(1000):
    edges = [(u, v, rng.randrange(1, 6)) for u in range(3) for v in range(3, 7) if rng.randrange(3)]
    if not edges:
        continue
    weights = [1] * 7
    sides = ({u for u,_,_ in edges}, {v for _,v,_ in edges})
    labels = {i:max(d for u,v,d in edges if i in (u,v)) for side in sides for i in side}
    opts = [(sum(labels[i] for i in side), certifies(side, edges, labels, weights)) for side in sides]
    if opts[0][1]:
        assert opts[0][0] <= opts[1][0]
    if opts[1][1]:
        assert opts[1][0] <= opts[0][0]
    if opts[0][0] == opts[1][0]:
        assert opts[0][1] == opts[1][1]
print(f"{tested} exact heterogeneous cover decisions plus 1,000 bipartite side comparisons")
