from collections import Counter
from fractions import Fraction


def replay(k):
    dual = {}
    edges = []
    selection = {0}
    eps = Fraction(1, 4 * k)
    for copy in range(k):
        path = list(range(6 * copy + 1, 6 * copy + 7))
        cycle = [0] + path
        for index, (a, b) in enumerate(zip(cycle, cycle[1:] + [0], strict=True)):
            edge = tuple(sorted((a, b)))
            edges.append(edge)
            dual[edge] = eps if index % 2 == 0 else 1 - eps
        edges.append((0, path[2]))
        selection.update(path[::2])
    u, v = 6 * k + 1, 6 * k + 2
    triangle = {(0, u): Fraction(1, 4), (0, v): Fraction(1, 4), (u, v): Fraction(3, 4)}
    edges.extend(triangle)
    selection.add(u)
    dual.update(triangle)
    n = 6 * k + 3
    degrees = Counter(w for edge in edges for w in edge)
    assert max(degrees, key=degrees.get) == 0
    assert all(sum(w for edge, w in dual.items() if vertex in edge) == 1 for vertex in range(n))
    assert 3 * sum(dual.values()) == Fraction(3 * n, 2)
    assert all(a in selection or b in selection for a, b in edges)
    assert len(selection) == (n + 1) // 2
    assert n + len(selection) == 9 * k + 5
    if k <= 2:
        exhaustive = min(mask.bit_count() for mask in range(1 << n)
                         if all(mask >> a & 1 or mask >> b & 1 for a, b in edges))
        assert exhaustive == len(selection)
    return n, len(selection), n + len(selection)


for k in (1, 2, 10, 89, 90, 91, 120):
    print(k, *replay(k))
