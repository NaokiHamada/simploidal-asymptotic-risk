from collections import deque
from fractions import Fraction as F
from itertools import chain, combinations
from random import Random


def hull(intervals):
    active = [value for value in intervals if value is not None]
    return (min(a for a, _ in active), max(b for _, b in active)) if active else None


def contains(interval, x):
    return interval is not None and interval[0] <= x <= interval[1]


def intersect(a, b):
    lo, hi = max(a[0], b[0]), min(a[1], b[1])
    return (lo, hi) if lo <= hi else None


def at(table, k):
    return table[min(k, len(table)-1)] if k >= 0 else None


class Forest:
    def __init__(self, data, edges):
        self.data = data
        self.edges = edges
        neighbors = [{j if i==u else i for i,j in edges if u in (i,j)} for u in range(len(data))]
        self.children, self.tables, self.parts, self.subtree = {}, {}, {}, {}

        def visit(u, parent):
            children = sorted(neighbors[u] - {parent})
            self.children[u] = children
            for v in children:
                visit(v, u)
            vertices = {u} | set(chain.from_iterable(self.subtree[v] for v in children))
            self.subtree[u] = vertices
            parts = self.parts[u] = [[(F(0), F(0))]]
            for v in children:
                left, right = parts[-1], self.tables[v]
                merged = [None]*(len(left)+len(right)-1)
                for k, a in enumerate(left):
                    for j, b in enumerate(right):
                        if a is not None and b is not None:
                            merged[k+j] = hull([merged[k+j], (a[0]+b[0], a[1]+b[1])])
                for k in range(1, len(merged)):
                    merged[k] = hull([merged[k-1], merged[k]])
                parts.append(merged)
            self.tables[u] = [hull([self.mode(u,k,0), self.mode(u,k,1)]) for k in range(len(vertices)+1)]

        self.roots = []
        for v in range(len(data)):
            if v not in self.subtree:
                self.roots.append(v)
                visit(v, None)

    def mode(self, u, k, z):
        child = at(self.parts[u][-1], k-z)
        if child is None:
            return None
        r,c,b = self.data[u]
        lo, hi = max(F(0), r-c-z*b-child[1]), r-child[0]
        return (lo, hi) if lo <= hi else None

    def witness(self, u, k, x):
        assert contains(at(self.tables[u], k), x)
        r,c,b = self.data[u]
        z = next(z for z in (0,1) if contains(self.mode(u,k,z), x))
        possible = at(self.parts[u][-1],k-z)
        target = intersect(possible, (r-c-z*b-x, r-x))[0]
        edges, opened = {}, ({u} if z else set())
        children = self.children[u]
        remaining = k-z
        for j in range(len(children)-1, -1, -1):
            v = children[j]
            left, right = self.parts[u][j], self.tables[v]
            split = (
                (p,q,child_load)
                for p, a in enumerate(left) if a is not None
                for q, b in enumerate(right) if b is not None and p+q <= remaining
                if (child_load := intersect(b, (target-a[1], target-a[0]))) is not None
            )
            p,q,interval = next(split)
            load = interval[0]
            edge_flows, selected = self.witness(v,q,load)
            edges.update(edge_flows)
            edges[min(u,v),max(u,v)] = load
            opened |= selected
            remaining, target = p, target-load
        assert target == 0
        return edges, opened


def saturated(vertices, data, edges, opened, root=None, root_load=0):
    labels = sorted(vertices)
    n = len(labels)
    residual = [dict() for _ in range(2*n+2)]
    source, sink = 2*n, 2*n+1

    def arc(i,j,cap):
        residual[i][j], residual[j][i] = cap, 0

    margins = [data[v][0]-(root_load if v==root else 0) for v in labels]
    total = sum(margins)
    for i,u in enumerate(labels):
        arc(source,i,margins[i])
        arc(n+i,sink,margins[i])
        arc(i,n+i,data[u][1]+(data[u][2] if u in opened else 0))
        for j,v in enumerate(labels):
            if (min(u,v),max(u,v)) in edges:
                arc(i,n+j,total)
    while total:
        pred = {source:source}
        queue = deque([source])
        while queue and sink not in pred:
            i = queue.popleft()
            for j, cap in residual[i].items():
                if cap and j not in pred:
                    pred[j] = i
                    queue.append(j)
        if sink not in pred:
            return False
        path, j = [], sink
        while j != source:
            i = pred[j]
            path.append((i,j))
            j = i
        delta = min(residual[i][j] for i,j in path)
        for i,j in path:
            residual[i][j] -= delta
            residual[j][i] += delta
        total -= delta
    return True


def check_witness(dp, vertex, k, load):
    flows, chosen = dp.witness(vertex,k,load)
    assert len(chosen) <= k
    nodes = dp.subtree[vertex]
    assert set(flows) == {e for e in dp.edges if set(e) <= nodes}
    for u in nodes:
        r,c,b = dp.data[u]
        degree = (load if u==vertex else 0)+sum(x for e,x in flows.items() if u in e)
        assert 0 <= r-degree <= c+(b if u in chosen else 0)


def verify(data, edges, grid):
    dp = Forest(data, edges)
    queries = 0
    for v, table in dp.tables.items():
        vertices = sorted(dp.subtree[v])
        r = data[v][0]
        candidates = {F(i,grid) for i in range(int(r*grid)+1)}
        for interval in table:
            if interval is not None:
                endpoints = [interval[0], (interval[0]+interval[1])/2, interval[1]]
                candidates.update(endpoints)
        for x in candidates:
            best = next((
                k for k in range(len(vertices)+1)
                if any(saturated(vertices,data,edges,set(opens),v,x)
                       for opens in combinations(vertices,k))
            ), len(vertices)+1)
            for k, interval in enumerate(table):
                assert contains(interval,x) == (k >= best)
                if k >= best:
                    check_witness(dp,v,k,x)
                queries += 1
    return queries


def run():
    star = [(0,1),(0,2)]
    data = [(F(3),F(0),F(3)),(F(2),F(0),F(2)),(F(2),F(0),F(2))]
    assert not saturated(range(3),data,star,{0})
    assert saturated(range(3),data,star,{1})
    count = verify(data,star,2)
    rng = Random(214)
    for _ in range(150):
        n = rng.randint(1,6)
        edges = [(rng.randrange(v),v) for v in range(1,n) if rng.randrange(5)]
        data = []
        for _ in range(n):
            grid = rng.choice([1,2,3])
            r = rng.randint(0,4)
            c = rng.randint(0,r)
            b = rng.randint(0,r-c)
            data.append((F(r,grid),F(c,grid),F(b,grid)))
        count += verify(data,edges,6)
    print(f"151 exact rational forests, {count} budget/load comparisons and reconstruction checks passed")


if __name__ == "__main__":
    run()
