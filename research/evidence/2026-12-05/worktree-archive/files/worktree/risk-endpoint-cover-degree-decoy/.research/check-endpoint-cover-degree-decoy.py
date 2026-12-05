from itertools import combinations, product


def graph(m):
    c = [2 * i for i in range(m)]
    s = [2 * i + 1 for i in range(m)]
    pairs = set(zip(c, s))
    edges = (
        pairs | {(s[0], a) for a in c}
        | {(c[0], s[1]), (c[0], s[2])}
        | {(s[i], c[(i + 1) % m]) for i in range(1, m)}
        | set(combinations(c[:3], 2))
    )
    return {tuple(sorted(edge)) for edge in edges}


checked = 0
for m in range(7, 513):
    adjacency = [set() for _ in range(2 * m)]
    for a, b in graph(m):
        adjacency[a].add(b)
        adjacency[b].add(a)
    degrees = [len(row) for row in adjacency]
    assert min(degrees) == 2
    assert degrees[1] == m > max(degrees[:1] + degrees[2:])
    available = set(range(2 * m))
    for v in range(2 * m):
        if v in available:
            mate = min(adjacency[v] & available)
            assert mate == v + 1
            available.difference_update((v, mate))

for m in (7, 8):
    edges = graph(m)
    optimum_covers = [
        cover for chosen in combinations(range(2 * m), m)
        if all((cover := set(chosen)).intersection(edge) for edge in edges)
    ]
    assert optimum_covers == [set(range(0, 2 * m, 2))]
    for demand in (1, 2, 3, 4):
        optimal_profiles = []
        for a in product(range(demand + 1), repeat=m):
            counts = tuple(x for high in a for x in (high, demand - high))
            if all(counts[i] + counts[j] >= demand for i, j in edges):
                optimal_profiles.append(a)
            checked += 1
        assert optimal_profiles == [(high,) * m for high in range((demand + 1) // 2, demand + 1)]
print(f"{checked:,} matched optimum profiles checked and greedy matching confirmed for m=7..512")
