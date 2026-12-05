from collections import deque
from fractions import Fraction
from itertools import combinations, product
from random import Random


def direct_transport(r, directed, cap):
    n, target = len(r), sum(r)
    s, t = 2*n, 2*n+1
    g = [dict() for _ in range(2*n+2)]

    def arc(i, j, bound):
        g[i][j] = bound
        g[j][i] = 0

    for i, v in enumerate(r):
        arc(s, i, v)
        arc(n+i, t, v)
        arc(i, n+i, cap[i])
    for i, j in directed:
        arc(i, n+j, target)

    total = 0
    while total < target:
        pred = {s: s}
        queue = deque([s])
        while queue and t not in pred:
            i = queue.popleft()
            for j, capacity in g[i].items():
                if capacity and j not in pred:
                    pred[j] = i
                    queue.append(j)
        if t not in pred:
            break
        path = []
        j = t
        while j != s:
            i = pred[j]
            path.append((i, j))
            j = i
        amount = min(g[i][j] for i, j in path)
        for i, j in path:
            g[i][j] -= amount
            g[j][i] += amount
        total += amount
    return total


def verify(r, directed, cap, symmetric):
    n = len(r)
    all_deficits = []
    independent_deficits = []
    for mask in range(1 << n):
        s = {i for i in range(n) if mask & (1 << i)}
        adjacent = {j for i, j in directed if i in s}
        outside = s - adjacent
        deficiency = sum(r[i]-cap[i] for i in outside)-sum(r[i] for i in adjacent-s)
        all_deficits.append(deficiency)
        if not s & adjacent:
            independent_deficits.append(deficiency)
        if symmetric:
            neighbors_of_outside = {j for i, j in directed if i in outside}
            assert not neighbors_of_outside & s
            assert sum(r[i]-cap[i] for i in outside)-sum(r[i] for i in neighbors_of_outside) >= deficiency
    actual = sum(r)-direct_transport(r, directed, cap)
    assert actual == max(all_deficits)
    if symmetric:
        assert actual == max(independent_deficits)
    return actual


def both_directions(edges):
    return [(i, j) for edge in edges for i, j in (edge, edge[::-1])]


def run():
    core = [(0, 1), (1, 0)]
    triangle = both_directions([(0, 1), (1, 2), (0, 2)])
    path = both_directions([(0, 1), (0, 2)])
    for directed, amounts in [(triangle, {2, 3, 4}), (path, {2})]:
        assert {t for t in range(5) if direct_transport([6, 4, t], directed, [0, 0, 0]) == 10+t} == amounts
    assert Fraction(verify([2, 4], core, [2, 0], True), 4) == Fraction(1, 2)
    assert Fraction(verify([2, 1], core, [0, 0], True), 4) == Fraction(1, 4)
    all_edges = list(combinations(range(4), 2))
    pairs = [(0, 0), (1, 0), (1, 1), (2, 1)]
    count = with_deficit = 0
    for mask in range(1 << len(all_edges)):
        edges = [e for k, e in enumerate(all_edges) if mask & (1 << k)]
        for margins in product(pairs, repeat=4):
            r, cap = map(list, zip(*margins))
            with_deficit += bool(verify(r, both_directions(edges), cap, True))
            count += 1
    rng = Random(210)
    for _ in range(512):
        n = rng.randrange(6)
        directed = [(i, j) for i in range(n) for j in range(n) if i != j and rng.randrange(2)]
        r = [rng.randint(0, 5) for _ in range(n)]
        cap = [rng.randint(0, w) for w in r]
        with_deficit += bool(verify(r, directed, cap, False))
        count += 1
    print(f"{count} exact max-flow vs subset cases ({with_deficit} positive deficits), including 16,384 symmetric instances and two rational attachment examples passed")


if __name__ == "__main__":
    run()
