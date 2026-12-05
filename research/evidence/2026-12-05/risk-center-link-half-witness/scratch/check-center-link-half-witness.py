from collections import deque
from fractions import Fraction
from itertools import combinations
from random import Random


def orientation(r, links):
    neighbors = {u: set() for u in range(r)}
    for u,v in links:
        neighbors[u].add(v)
        neighbors[v].add(u)
    leaves = deque(u for u in neighbors if len(neighbors[u])==1)
    incoming_head = {}
    while leaves:
        leaf = leaves.popleft()
        parent, = neighbors.pop(leaf)
        incoming_head[tuple(sorted((leaf,parent)))] = leaf
        neighbors[parent].remove(leaf)
        if len(neighbors[parent]) == 1:
            leaves.append(parent)
    root = min(neighbors)
    prev, current = root, min(neighbors[root])
    while current != root:
        incoming_head[tuple(sorted((prev,current)))] = current
        following, = neighbors[current] - {prev}
        prev, current = current, following
    incoming_head[tuple(sorted((prev,root)))] = root
    assert set(incoming_head.values()) == set(range(r))
    return incoming_head


def build(links, petals):
    r = len(petals)
    edges = set()
    matching = set()
    first = r
    heads = orientation(r, links) if len(links)==r else {}
    for u,v in links:
        edges.update(((u,first),(v,first)))
        if heads:
            matching.add((heads[u,v], first))
        first += 1
    end_links = first
    for root,m in enumerate(petals):
        for _ in range(m):
            cycle = [root, *range(first,first+6)]
            edges.update(tuple(sorted(e)) for e in zip(cycle,cycle[1:]+[root],strict=True))
            edges.add((root,first+2))
            matching.update((v,v+1) for v in range(first,first+6,2))
            first += 6
        edges.update(((root,first),(root,first+1),(first,first+1)))
        matching.add((first,first+1))
        first += 2
    return edges, matching, end_links, first


rng = Random(72103)
for _ in range(180):
    r = rng.randrange(4,16)
    petals = tuple(rng.randrange(1,12) for _ in range(r))
    tree = {(rng.randrange(j),j) for j in range(1,r)}
    extra = rng.sample(sorted(set(combinations(range(r),2)) - tree),2)
    links = sorted(tree | {extra[0]})
    edges, matching, _, n = build(links,petals)
    assert matching <= edges
    assert sorted(v for edge in matching for v in edge) == list(range(n))
    assert 3*len(matching) == Fraction(3*n,2) == 9*sum(petals)+6*r

    dense = sorted(tree | set(extra))
    edges, _, connector_end, n = build(dense,petals)
    counts = [Fraction(2)]*r + [Fraction(1)]*(connector_end-r) + [Fraction(3,2)]*(n-connector_end)
    assert all(counts[u]+counts[v]>=3 for u,v in edges)
    assert sum(counts) == Fraction(3*n + r-len(dense),2) < Fraction(3*n,2)

print("180 unicyclic matching certificates and 180 denser feasible improvements")
