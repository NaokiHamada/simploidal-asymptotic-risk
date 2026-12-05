from itertools import combinations
from random import Random

from check_bipartite_backbone_two_unit_attachments import mode_bands


if __name__ == '__main__':
    rng = Random(272)
    count = {}
    for i in range(14000):
        n = rng.randint(3, 5)
        edges = {e: rng.randint(1, 3) for e in combinations(range(n), 2) if rng.randrange(4)}
        paid = sorted(rng.sample(list(range(1, n)), 2))
        chosen = {v: 1 for v in paid}
        # Known feasible closed mode supplies an integer-price reference interval.
        degree = [0] * n
        for (u, v), c in edges.items():
            x = rng.randrange(c + 1)
            degree[u] += x
            degree[v] += x
        private = []
        for v in range(1, n):
            free = rng.randrange(3)
            r = degree[v] + rng.randrange(free + 1)
            private.append((r, r, free, 2 if v in chosen else 0))
        bands = mode_bands(private, edges, chosen, exhaust=False, total_limit=4)
        a, b, _ = bands[()]
        for k, start in [(0, a), (1, b)]:
            direction = -1 if k == 0 else 1
            shifts = tuple(direction * (bands[p][k] - start) for p in ((paid[0],), (paid[1],), tuple(paid)))
            count[shifts] = count.get(shifts, 0) + 1
            if shifts == (1, 1, 3):
                print('FOUND', i, k, private, edges, chosen, bands)
                raise SystemExit
    print(sorted(count.items()))
