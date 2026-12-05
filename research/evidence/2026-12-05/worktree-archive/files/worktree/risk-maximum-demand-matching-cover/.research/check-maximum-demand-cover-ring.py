from itertools import combinations

single = {(i, 5): 1 for i in (0, 1, 2)}
single.update({(3, j): 1 for j in range(5, 9)})
single.update({(4, j): 1 for j in range(6, 9)})
strongest = (0, 5), (3, 6), (4, 7)
cover_base = (3, 4, 5)
assert min(k for k in range(10) if any(
    all(set(candidate).intersection(edge) for edge in single)
    for candidate in combinations(range(9), k)
)) == 3
for r in range(2, 9):
    for q in range(2, 7):
        core = 9*r
        edges = {(9*g+i, 9*g+j): 4+(q if (i,j) in strongest else 1)
                 for g in range(r) for i,j in single}
        edges.update({(9*g+3,9*((g+1)%r)+8):5 for g in range(r)})
        cover = {9*g+i for i in cover_base for g in range(r)}
        matching = [(9*g+i,9*g+j) for i,j in strongest for g in range(r)]
        assert len({v for edge in matching for v in edge}) == 6*r
        assert set(cover) <= {v for edge in matching for v in edge}
        for root in range(core):
            a,b = core+2*root, core+2*root+1
            edges[root,a] = edges[root,b] = 3
            edges[a,b] = 2
        allocation = tuple(2 + q*(i in cover) if i < core else 1 for i in range(3*core))
        assert all(allocation[i]+allocation[j]>=d for (i,j),d in edges.items())
        assert sum(allocation) == (36+3*q)*r
print("35 complete weak-link ring instances checked")
