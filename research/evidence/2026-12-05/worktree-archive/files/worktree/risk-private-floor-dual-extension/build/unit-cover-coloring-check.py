"""Exact checks of the graph-coloring reduction for unit cover messages."""

from fractions import Fraction as F
from itertools import combinations
from math import ceil, log2


def graph_masks(n):
    edge_list = tuple(combinations(range(n), 2))
    for mask in range(1 << len(edge_list)):
        yield tuple(e for i, e in enumerate(edge_list) if mask & (1 << i))


def area(n, edges, atom_sets):
    table = {frozenset(): 0}
    X = [("x", i) for i in range(n)]
    for p in X:
        table[frozenset((p,))] = 2
    allowed = set()
    for i, j in edges:
        y = ("y", i, j)
        table[frozenset((y,))] = 2
        table[frozenset((X[i], y))] = 2
        table[frozenset((X[j], y))] = 3
        allowed.update((frozenset((X[i], y)), frozenset((X[j], y))))
    z = ("z",)
    orthogonality = dict(table)
    for key in table:
        orthogonality[key | {z}] = 4
    ports = sorted(atom_sets)
    allowed.update(frozenset((p, z)) for p in ports if p != z)

    def independent_cliques(chosen, remaining):
        yield frozenset(chosen)
        for i, v in enumerate(remaining):
            suffix = [p for p in remaining[i + 1 :] if frozenset((p, v)) in allowed]
            yield from independent_cliques((*chosen, v), suffix)

    expected = set(independent_cliques((), ports))
    assert set(orthogonality) == expected
    assert len(expected) == 2 * (1 + n + 3 * len(edges))
    return orthogonality


def table_from_neighborhoods(masks, table, price):
    values = {}
    for ports in table:
        combined = 0
        for p in ports:
            combined |= masks[p]
        values[ports] = price * combined.bit_count()
    return values


def complete_neighborhoods(n, edges, X_masks, z_mask):
    masks = {("x", i): X_masks[i] for i in range(n)}
    masks.update({("y", i, j): X_masks[i] for i, j in edges})
    masks["z",] = z_mask
    return masks


def finite_field_masks(n, r):
    return [sum((1 << a) for a in range(1 << r) if (a & c).bit_count() % 2) for c in range(1, n + 1)]


def color(n, edges, palette, adjacent):
    prior = [{i for i, j in edges if v == j} for v in range(n)]

    def assign(prefix):
        if len(prefix) == n:
            return prefix
        v = len(prefix)
        for h in palette:
            if all(adjacent(prefix[i], h) for i in prior[v]):
                witness = assign((*prefix, h))
                if witness is not None:
                    return witness
        return None

    return assign(())


def exhaustive():
    pair_palette = tuple(mask for mask in range(16) if mask.bit_count() == 2)
    checks = [0, 0, 0]
    for n in range(6):
        for es in graph_masks(n):
            r = max(2, ceil(log2(n + 1)))
            weighted = complete_neighborhoods(n, es, finite_field_masks(n, r), (1 << (1 << r)) - 1)
            table = area(n, es, weighted)
            price = F(4, 1 << r)
            assert table_from_neighborhoods(weighted, table, price) == table
            coloring = color(n, es, (0, 1, 2), lambda a, b: a != b)
            embedding = color(n, es, pair_palette, lambda a, b: (a & b).bit_count() == 1)
            assert (coloring is None) == (embedding is None)
            if coloring is not None:
                membership = [3, 5, 9]
                constructed = complete_neighborhoods(n, es, [membership[c] for c in coloring], 15)
                forward = table_from_neighborhoods(constructed, table, 1)
                assert forward == table
                reverse = complete_neighborhoods(n, es, embedding, 15)
                assert table_from_neighborhoods(reverse, table, 1) == table
                checks[1] += 1
            checks[0] += 1
            checks[2] += len(table)
    return checks


def named():
    palette_1 = tuple(mask for mask in range(16) if mask.bit_count() == 2)
    palette_2 = tuple(mask for mask in range(256) if mask.bit_count() == 4)
    for n in (3, 4):
        es = tuple(combinations(range(n), 2))
        expected = area(n, es, complete_neighborhoods(n, es, finite_field_masks(n, 3), 255))
        c1 = color(n, es, palette_1, lambda a, b: (a & b).bit_count() == 1)
        c2 = color(n, es, palette_2, lambda a, b: (a & b).bit_count() == 2)
        assert (c1 is not None) == (n == 3)
        assert c2 is not None
        realized = complete_neighborhoods(n, es, c2, 255)
        assert table_from_neighborhoods(realized, expected, F(1, 2)) == expected


if __name__ == "__main__":
    print("Exhaustive graph, admitted unit cases, rational field-conditioned entries:", exhaustive())
    named()
    print("Triangle and K4 checked independently at scales one and two")

