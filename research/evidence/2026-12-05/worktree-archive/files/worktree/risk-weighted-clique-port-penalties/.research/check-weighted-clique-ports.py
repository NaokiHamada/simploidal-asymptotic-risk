from fractions import Fraction as Q
from itertools import combinations
from random import Random


def subsets(vertices):
    items = tuple(vertices)
    for k in range(len(items) + 1):
        for group in combinations(items, k):
            yield frozenset(group)


def original(boundary, hard, private):
    weights = list(boundary)
    edges = list(hard)
    for clique in private:
        part = range(len(weights), len(weights) + len(clique))
        edges.extend(combinations(part, 2))
        for node, (weight, port) in zip(part, clique):
            weights.append(weight)
            if port is not None:
                edges.append((node, port))
    best = None
    for chosen in subsets(range(len(weights))):
        if all(u in chosen or v in chosen for u, v in edges):
            cost = sum(weights[v] for v in chosen)
            if best is None or cost < best:
                best = cost
    return best


def layered_cut(boundary, hard, private, left, right, pivots):
    penalties = []
    base = 0
    for clique in private:
        levels = sorted({weight for weight, _ in clique if weight})
        if not levels:
            continue
        base += sum(w for w, _ in clique) - levels[-1]
        previous = 0
        for level in levels:
            ports = {u for w, u in clique if w >= level}
            if None not in ports:
                penalties.append((ports, level - previous))
            previous = level
    inf = sum(boundary) + sum(cost for _, cost in penalties) + 1
    penalties.extend((set(pair), inf) for pair in hard)
    source, sink = -1, -2
    best = None
    for assignment in subsets(pivots):
        constant = sum(boundary[u] for u in assignment)
        arcs = [(u, sink, boundary[u]) for u in left]
        arcs += [(source, u, boundary[u]) for u in right]
        for people, charge in penalties:
            if people & assignment:
                continue
            still = people - set(pivots)
            if not still:
                constant += charge
            elif len(still) == 1:
                u, = still
                arcs.append((source, u, charge) if u in left else (u, sink, charge))
            else:
                assert len(still) == 2 and len(still.intersection(left)) == 1
                a, = still.intersection(left)
                b, = still.intersection(right)
                arcs.append((b, a, charge))
        for cut in subsets(left + right):
            charged = constant + sum(
                cost for u, v, cost in arcs
                if (u == source or u in cut) and (v == sink or v not in cut)
            )
            if charged < inf:
                if best is None or charged < best:
                    best = charged
                    selected = assignment | (cut & set(left)) | (set(right) - cut)
    assert all(u in selected or v in selected for u, v in hard)
    recovered = sum(boundary[u] for u in selected)
    for clique in private:
        allowed = [w for w, p in clique if p is None or p in selected]
        recovered += sum(w for w, _ in clique) - max(allowed, default=0)
    assert recovered == base + best
    return recovered


def verify():
    rng = Random(791091)
    samples = 360
    for trial in range(samples):
        left, right = (0, 1), (2, 3)
        pivots = (4, 5) if trial % 3 == 0 else (4,) if trial % 3 == 1 else ()
        n = len(left + right + pivots)
        possible_edges = [
            (u, v) for u, v in combinations(range(n), 2)
            if u in pivots or v in pivots or u in left and v in right
        ]
        hard = [pair for pair in possible_edges if rng.randrange(3) == 0]
        boundary = tuple(Q(rng.randrange(9), rng.randrange(1, 5)) for _ in range(n))
        cliques = []
        for _ in range(rng.randrange(1, 4)):
            ports = list(rng.choice(possible_edges))
            if rng.randrange(2):
                ports.append(None)
            clique = [
                (Q(rng.randrange(9), rng.randrange(1, 5)), rng.choice(ports))
                for _ in range(rng.randrange(1, 4))
            ]
            cliques.append(clique)
        brute = original(boundary, hard, cliques)
        exact = layered_cut(boundary, hard, cliques, left, right, pivots)
        assert brute == exact, (trial, brute, exact)
    print(f"{samples} original weighted cover optima, including 120 cases each with 0, 1, and 2 fixed boundary vertices")


if __name__ == "__main__":
    verify()

