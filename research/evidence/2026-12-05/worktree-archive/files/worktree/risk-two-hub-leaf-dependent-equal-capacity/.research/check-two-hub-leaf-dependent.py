from collections import deque
from itertools import combinations, product


def reaches_margins(weights, target, closed):
    m = len(weights) // 2
    bound = 1 + target + sum(weights)
    hub = [m * bound - target, 3 * m * bound + 2 * target]
    leaf = [4 * bound + w for w in weights]
    edge = [3 * bound + 2 * w for w in weights]
    margins = hub + leaf
    count = len(margins)
    source, sink = 2 * count, 2 * count + 1
    residual = [dict() for _ in range(sink + 1)]

    def link(u, v, cap):
        residual[u][v] = cap
        residual[v].setdefault(u, 0)

    for u, margin in enumerate(margins):
        link(source, u, margin)
        link(count + u, sink, margin)
    for j in (0, 1):
        for i, cap in enumerate(edge, start=2):
            link(j, count + i, cap)
            link(i, count + j, cap)
    for i, margin in enumerate(leaf):
        if i not in closed:
            link(i + 2, count + i + 2, margin)

    flow = 0
    while True:
        parent = {source: source}
        pending = deque([source])
        while pending and sink not in parent:
            u = pending.popleft()
            for v, cap in residual[u].items():
                if cap > 0 and v not in parent:
                    parent[v] = u
                    pending.append(v)
        if sink not in parent:
            return flow == sum(margins)
        path = []
        u = sink
        while u != source:
            path.append((parent[u], u))
            u = parent[u]
        added = min(residual[a][b] for a, b in path)
        for a, b in path:
            residual[a][b] -= added
            residual[b][a] += added
        flow += added


def main():
    instances = modes = 0
    for size in range(1, 4):
        for values in product(range(1, 5), repeat=size):
            if tuple(sorted(values)) != values:
                continue
            reachable = {
                sum(values[i] for i in subset)
                for k in range(size + 1)
                for subset in combinations(range(size), k)
            }
            weights = values + (0,) * size
            for target in range(1, sum(values) + 2):
                instances += 1
                assert reaches_margins(weights, target, set())
                modes += 1
                within_budget = False
                for k in range(size, 2 * size + 1):
                    for subset in combinations(range(2 * size), k):
                        actual = reaches_margins(weights, target, set(subset))
                        expected = k == size and sum(weights[i] for i in subset) == target
                        assert actual == expected, (values, target, subset)
                        within_budget |= actual
                        modes += 1
                assert within_budget == (target in reachable)
    print(f"{instances} integer Subset Sum inputs, {modes} exact clone-flow modes")


if __name__ == "__main__":
    main()

