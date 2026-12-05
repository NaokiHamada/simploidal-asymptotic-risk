from collections import defaultdict, deque
from fractions import Fraction
from itertools import combinations


def petal_side(root, k):
    dual = {}
    epsilon = Fraction(1, 8*k)
    for j in range(k):
        cycle = [root, *range(root+6*j+1, root+6*j+7)]
        for p, (u, v) in enumerate(zip(cycle, cycle[1:] + [root], strict=True)):
            dual[tuple(sorted((u, v)))] = epsilon if p % 2 == 0 else 1-epsilon
        dual[root, cycle[3]] = 0
    first, second = root+6*k+1, root+6*k+2
    dual[root, first] = dual[root, second] = Fraction(1, 8)
    dual[first, second] = Fraction(7, 8)
    return dual, second+1


def cover(adjacency, removed):
    colors = {}
    selected = set(removed)
    for root in adjacency:
        if root in removed or root in colors:
            continue
        colors[root] = 0
        queue = deque([root])
        sides = [set(), set()]
        while queue:
            u = queue.popleft()
            sides[colors[u]].add(u)
            for v in adjacency[u]:
                if v in removed:
                    continue
                if v in colors:
                    if colors[v] == colors[u]:
                        return None
                else:
                    colors[v] = 1-colors[u]
                    queue.append(v)
        selected.update(min(sides, key=len))
    return selected


def replay(k,l):
    dual, b = petal_side(0,k)
    right, c = petal_side(b,l)
    dual.update(right)
    dual[0,c] = dual[b,c] = Fraction(1, 2)
    adjacency = defaultdict(list)
    degrees = defaultdict(Fraction)
    for (u, v), weight in dual.items():
        adjacency[u].append(v)
        adjacency[v].append(u)
        degrees[u] += weight
        degrees[v] += weight
    n = len(adjacency)
    assert n == 6*(k+l)+7
    assert all(value == 1 for value in degrees.values())
    assert 3*sum(dual.values()) == Fraction(3*n,2)
    leaders = set(sorted(adjacency, key=lambda v: len(adjacency[v]), reverse=True)[:2])
    assert leaders == {0,b}
    assert all(cover(adjacency, {u}) is None for u in adjacency)
    if n <= 31:
        assert [set(pair) for pair in combinations(adjacency,2) if cover(adjacency, set(pair)) is not None] == [leaders]
    selected = cover(adjacency, leaders)
    assert all(u in selected or v in selected for u,v in dual)
    assert len(selected) == (n+1)//2
    assert n+len(selected) == 9*(k+l)+11
    return n, n+len(selected)


for k,l in ((1,1), (1,2), (2,2), (3,7), (45,45), (46,46), (89,90)):
    print(k,l,*replay(k,l))
