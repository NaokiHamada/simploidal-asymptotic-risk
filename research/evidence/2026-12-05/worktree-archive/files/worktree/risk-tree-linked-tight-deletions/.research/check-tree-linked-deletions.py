from collections import defaultdict, deque
from fractions import Fraction
from random import Random


def check(tree, petals):
    r = len(petals)
    dual = {}
    adjacency = defaultdict(set)
    for u,v in tree:
        adjacency[u].add(v)
        adjacency[v].add(u)

    def side_size(root, blocked):
        seen = {root}
        queue = deque([root])
        while queue:
            for neighbor in adjacency[queue.popleft()]:
                if neighbor != blocked and neighbor not in seen:
                    seen.add(neighbor)
                    queue.append(neighbor)
        return len(seen)

    first = r
    for u,v in tree:
        nu, nv = side_size(u,v), side_size(v,u)
        assert nu+nv == r
        dual[u,first] = Fraction(nv,r)
        dual[v,first] = Fraction(nu,r)
        first += 1
    selected = set(range(r))
    for root, m in enumerate(petals):
        eps = Fraction(1,4*r*m)
        for _ in range(m):
            cycle = [root, *range(first,first+6)]
            for i, edge in enumerate(zip(cycle,cycle[1:]+[root],strict=True)):
                dual[tuple(sorted(edge))] = eps if i%2==0 else 1-eps
            dual[root,first+2] = 0
            selected.update(range(first,first+6,2))
            first += 6
        dual[root,first] = dual[root,first+1] = Fraction(1,4*r)
        dual[first,first+1] = 1-Fraction(1,4*r)
        selected.add(first)
        first += 2

    degree = defaultdict(Fraction)
    for (u,v),y in dual.items():
        degree[u] += y
        degree[v] += y
        assert u in selected or v in selected
    m = sum(petals)
    n = 6*m+4*r-1
    assert first == n == len(degree)
    assert all(value == 1 for value in degree.values())
    assert 3*sum(dual.values()) == Fraction(3*n,2)
    assert len(selected) == (n+1)//2 == 3*m+2*r
    assert n+len(selected) == 9*m+6*r-1


rng = Random(77321)
# Root-incident chords leave the six-vertex path. A chord between the
# first and third path vertices would leave an odd triangle instead.
good = {(v, v+1) for v in range(1,6)}
bad = good | {(1,3)}
assert all(u%2 != v%2 for u,v in good)
assert {(1,2),(2,3),(1,3)} <= bad
for trial in range(120):
    r = rng.randrange(2,16)
    patterns = [tuple((j-1,j) for j in range(1,r)), tuple((0,j) for j in range(1,r)),
                tuple((rng.randrange(j),j) for j in range(1,r))]
    check(patterns[trial%3], tuple(rng.randrange(1,18) for _ in range(r)))
print("120 tree-linked families checked exactly")
