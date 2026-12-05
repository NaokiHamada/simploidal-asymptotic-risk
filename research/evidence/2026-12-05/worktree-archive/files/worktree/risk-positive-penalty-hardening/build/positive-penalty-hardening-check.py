"""Exact independent checks of positive penalty hardening."""

from fractions import Fraction as F
from itertools import combinations, product
from random import Random


def threshold(S, weights, penalties):
    return [weights[i] - sum(value for T, value in penalties.items() if i in T and T <= S) for i in S]


def cost(x, weights, penalties, K):
    return K + sum(a * b for a, b in zip(x, weights)) + sum(
        penalty * max(0, 1 - sum(x[i] for i in T)) for T, penalty in penalties.items()
    )


def feasible(x, hard):
    return all(sum(x[i] for i in T) >= 1 for T in hard)


def compare(points, weights, hard, penalties, K):
    chosen = [S for S in penalties if min(threshold(S, weights, penalties)) <= 0]
    strict = [S for S in chosen if min(threshold(S, weights, penalties)) < 0]
    old = [x for x in points if feasible(x, hard)]
    new = [x for x in old if feasible(x, chosen)]
    value = min(cost(x, weights, penalties, K) for x in old)
    remaining = {T: p for T, p in penalties.items() if T not in chosen}
    assert min(cost(x, weights, remaining, K) for x in new) == value
    optima = [x for x in old if cost(x, weights, penalties, K) == value]
    assert all(feasible(x, strict) for x in optima)
    return len(chosen), sum(not feasible(x, chosen) for x in optima)


def samples(rng, n):
    subsets = [frozenset(c) for k in range(1, min(n, 4) + 1) for c in combinations(range(n), k)]
    hard = [S for S in subsets if rng.randrange(10) == 0]
    penalties = {S: F(rng.randint(0, 8), rng.randint(1, 4)) for S in subsets if rng.randrange(3) == 0}
    weights = [F(rng.randint(-3, 9), rng.randint(1, 4)) for _ in range(n)]
    return weights, hard, penalties, F(rng.randint(-4, 4), 3)


def hyperplanes(n, sets):
    rows = [(tuple(int(j == i) for j in range(n)), b) for i in range(n) for b in (0, 1)]
    rows.extend((tuple(int(j in T) for j in range(n)), 1) for T in sets)
    return tuple(set(rows))


def solve_system(rows, n):
    matrix = [[F(v) for v in (*a, b)] for a, b in rows]
    for i in range(n):
        pivot = next((k for k in range(i, n) if matrix[k][i]), None)
        if pivot is None:
            return None
        matrix[pivot], matrix[i] = matrix[i], matrix[pivot]
        scalar = matrix[i][i]
        matrix[i] = [a / scalar for a in matrix[i]]
        for j in range(n):
            if j != i and matrix[j][i]:
                scalar = matrix[j][i]
                matrix[j] = [a - scalar * b for a, b in zip(matrix[j], matrix[i])]
    return tuple(row[-1] for row in matrix)


def fractional_vertices(n, sets):
    found = set()
    for rows in combinations(hyperplanes(n, sets), n):
        point = solve_system(rows, n)
        if point is not None and all(0 <= b <= 1 for b in point):
            found.add(point)
    return found


def exact_samples():
    rng = Random(194)
    totals = [0, 0]
    for _ in range(550):
        size = rng.randint(1, 6)
        result = compare(list(product((0, 1), repeat=size)), *samples(rng, size))
        totals = [a + b for a, b in zip(totals, result)]
    print("550 integer instances, hardened sets / violating tied optima:", totals)
    totals = [0, 0, 0]
    for _ in range(180):
        size = rng.randint(1, 3)
        data = samples(rng, size)
        points = fractional_vertices(size, set(data[1]) | data[2].keys())
        result = compare(points, *data)
        totals = [a + b for a, b in zip(totals, (*result, len(points)))]
    print("180 exact hinge LPs, hardened sets / violating tied optima / cell vertices:", totals)
    full = frozenset(range(3))
    subset = frozenset((0, 1))
    assert threshold(full, [F(2)] * 3, {full: F(1), subset: F(1)})[:2] == [0, 0]
    assert threshold(full, [F(3)] * 3, {full: F(1), subset: F(1)})[:2] == [1, 1]


def bipartite_cover(m, pairs):
    adj = [[v for v in range(m) if (u, v) in pairs] for u in range(m)]
    matched = {}

    def augment(u, seen):
        for v in adj[u]:
            if v in seen:
                continue
            seen.add(v)
            if v not in matched or augment(matched[v], seen):
                matched[v] = u
                return True
        return False

    for u in range(m):
        augment(u, set())
    rev = {u: v for v, u in matched.items()}
    left, right = set(range(m)).difference(rev), set()
    queue = list(left)
    while queue:
        u = queue.pop()
        for v in adj[u]:
            if rev.get(u) == v or v in right:
                continue
            right.add(v)
            if v in matched and matched[v] not in left:
                left.add(matched[v])
                queue.append(matched[v])
    cover = set(range(m)).difference(left) | {m + v for v in right}
    assert len(cover) == len(matched)
    assert all(u in cover or m + v in cover for u, v in pairs)
    return cover


def crown():
    edges = [(i, j) for i, j in combinations(range(5), 2) if i // 2 != j // 2]
    witnesses = {}
    for a, b in product((0, 1), repeat=2):
        feasible_child = [x for x in product((0, 1), repeat=5)
                          if all(x[i] or x[j] for i, j in edges)
                          and (a or x[0] and x[1]) and (b or x[2] and x[3])]
        witnesses[a, b] = min(feasible_child, key=sum)
        assert sum(witnesses[a, b]) == (4 if not a and not b else 3)
    for m in (3, 4, 5, 30):
        combined = set(product(range(m), repeat=2))
        hard = {frozenset((u, m + v)) for u, v in combined if u != v}
        soft = {frozenset((i, m + i)): 1 for i in range(m)}
        cover = bipartite_cover(m, combined)
        child_cost = sum(sum(witnesses[int(i in cover), int(m + i in cover)]) for i in range(m))
        assert len(cover) + child_cost == 4 * m
        if m <= 5:
            full = min(cost(bits, [1] * (2 * m), soft, 3 * m)
                       for bits in product((0, 1), repeat=2 * m) if feasible(bits, hard))
            assert full == 4 * m
        print(f"Unit twin child reconstruction at m={m}: cost {len(cover) + child_cost}")


if __name__ == "__main__":
    exact_samples()
    crown()

