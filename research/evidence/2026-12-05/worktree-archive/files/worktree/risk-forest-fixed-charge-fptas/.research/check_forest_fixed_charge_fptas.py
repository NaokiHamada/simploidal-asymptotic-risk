from collections import deque
from fractions import Fraction as F
from itertools import combinations
from random import Random


def hull(values):
    finite = [v for v in values if v is not None]
    return (min(a for a, _ in finite), max(b for _, b in finite)) if finite else None


def intersect(a, b):
    if a is None or b is None:
        return None
    lo, hi = max(a[0], b[0]), min(a[1], b[1])
    return (lo, hi) if lo <= hi else None


def budget_network(data, edges, fees, budget):
    n = len(data)
    adjacency = [{j if i == v else i for i, j in edges if v in (i, j)} for v in range(n)]
    root_of, tables, parts, children = {}, {}, {}, {}

    def mode(v, k, z):
        fee = fees[v] if z else 0
        if fee is None or fee > k:
            return None
        part = parts[v][-1][k-fee]
        if part is None:
            return None
        r,c,b = data[v]
        return intersect((0, r), (r-c-z*b-part[1], r-part[0]))

    def visit(v, parent, root):
        root_of[v] = root
        children[v] = sorted(adjacency[v] - {parent})
        parts[v] = [[(0,0)]*(budget+1)]
        for child in children[v]:
            visit(child,v,root)
            prev, current = parts[v][-1], tables[child]
            combined = []
            for k in range(budget+1):
                combined.append(hull((prev[p][0]+current[k-p][0], prev[p][1]+current[k-p][1])
                                     for p in range(k+1)
                                     if prev[p] is not None and current[k-p] is not None))
            parts[v].append(combined)
        tables[v] = [hull([mode(v,k,0), mode(v,k,1)]) for k in range(budget+1)]

    def recover(v, k, parent_load):
        z = next(z for z in (0,1) if intersect(mode(v,k,z), (parent_load,parent_load)) is not None)
        rem = k-(fees[v] if z else 0)
        r,c,b = data[v]
        child_sum = intersect(parts[v][-1][rem], (r-c-z*b-parent_load, r-parent_load))[0]
        flow, opened = {}, ({v} if z else set())
        for j in range(len(children[v])-1, -1, -1):
            child = children[v][j]
            for p in range(rem+1):
                stay, go = parts[v][j][p], tables[child][rem-p]
                if stay is None or go is None:
                    continue
                possible = intersect(go,(child_sum-stay[1],child_sum-stay[0]))
                if possible is None:
                    continue
                load = possible[0]
                found, bought = recover(child,rem-p,load)
                opened |= bought
                flow.update(found)
                flow[min(v,child),max(v,child)] = load
                child_sum -= load
                rem = p
                break
            else:
                raise AssertionError("unrecoverable sum")
        assert child_sum == 0
        return flow, opened

    roots = []
    for v in range(n):
        if v not in root_of:
            roots.append(v)
            visit(v,None,v)
    chosen = []
    for v in roots:
        first = next((k for k in range(budget+1) if intersect(tables[v][k],(0,0)) is not None), None)
        if first is None:
            return None
        chosen.append((v,first))
    if sum(k for _,k in chosen) > budget:
        return None
    flow, opened = {}, set()
    for root,k in chosen:
        added, picked = recover(root,k,0)
        flow.update(added)
        opened |= picked
    return flow, opened


def saturation(data, edges, opened):
    n = len(data)
    start, end = 2*n, 2*n+1
    residual = [dict() for _ in range(2*n+2)]

    def arc(i,j,cap):
        residual[i][j], residual[j][i] = cap, 0

    remaining = sum(r for r,_,_ in data)
    for i,(r,c,b) in enumerate(data):
        arc(start,i,r)
        arc(n+i,end,r)
        arc(i,n+i,c+(b if i in opened else 0))
    for i,j in edges:
        arc(i,n+j,remaining)
        arc(j,n+i,remaining)
    while remaining:
        parent = {start:start}
        queue = deque([start])
        while queue and end not in parent:
            i = queue.popleft()
            for j,cap in residual[i].items():
                if cap and j not in parent:
                    parent[j] = i
                    queue.append(j)
        if end not in parent:
            return False
        j, path = end, []
        while j != start:
            path.append((parent[j],j))
            j = parent[j]
        delta = min(residual[i][j] for i,j in path)
        for i,j in path:
            residual[i][j] -= delta
            residual[j][i] += delta
        remaining -= delta
    return True


def cost(fees, selected):
    return sum(fees[v] for v in selected)


def approximate(data, edges, fees, eps):
    def threshold(limit):
        return budget_network(data,edges,[0 if p is not None and p <= limit else None for p in fees],0)

    paid = sorted({p for p in fees if p is not None and p > 0})
    bound = paid[-1] if paid else 0
    if threshold(bound) is None:
        return None
    zero = threshold(0)
    if zero is not None:
        return zero
    i,j = 0,len(paid)-1
    while i < j:
        mid = (i+j)//2
        if threshold(paid[mid]) is None:
            i = mid+1
        else:
            j = mid
    n = len(data)
    m = paid[i]
    u, top = m,n*m
    h = (2*n)//eps
    result = None
    while True:
        delta = eps*u/(2*n)
        scaled = [p//delta if p is not None and p <= u else None for p in fees]
        candidate = budget_network(data,edges,scaled,h)
        if candidate is not None and (result is None or cost(fees,candidate[1]) < cost(fees,result[1])):
            result = candidate
        if u == top:
            break
        u = min(2*u, top)
    return result


def verify(data, edges, fees, eps):
    eligible = [i for i,p in enumerate(fees) if p is not None]
    feasible_costs = [cost(fees,opened)
                      for k in range(len(eligible)+1) for opened in combinations(eligible,k)
                      if saturation(data,edges,opened)]
    actual = approximate(data,edges,fees,eps)
    if not feasible_costs:
        assert actual is None
        return "infeasible"
    assert actual is not None
    optimum = min(feasible_costs)
    flows, opened = actual
    assert opened <= set(eligible)
    assert set(flows) == set(edges)
    assert all(value >= 0 for value in flows.values())
    for v,(r,c,b) in enumerate(data):
        s = sum(load for edge,load in flows.items() if v in edge)
        assert 0 <= r-s <= c+(b if v in opened else 0)
    assert optimum <= cost(fees,opened) <= (1+eps)*optimum
    return "zero" if optimum == 0 else "positive"


def run():
    star = [(0,1),(0,2)]
    unit = [(F(1),F(0),F(1))]*3
    cases = [
        (unit,star,[None,F(0),F(9)]),
        (unit,star,[None,None,F(9)]),
        (unit,star,[F(0),None,None]),
        ([],[],[]),
        ([(F(1),F(0),F(1))]*2,[],[F(1,2**520+3),F(2**517+7,2**53+1)]),
    ]
    near_tie_fees = [None,F(1,2),F(51,100),F(1)]
    near_tie_data = unit+unit[:1]
    recovered = approximate(near_tie_data,star,near_tie_fees,F(1,2))
    assert cost(near_tie_fees,recovered[1]) == F(151,100)
    cases.append((near_tie_data,star,near_tie_fees))
    rng = Random(215)
    for _ in range(200):
        n = rng.randint(1,6)
        edges = [(rng.randrange(v),v) for v in range(1,n) if rng.randrange(5)]
        data, fees = [], []
        for _ in range(n):
            den = rng.randint(1,5)
            r = rng.randint(0,4)
            c = rng.randint(0,r)
            b = rng.randint(0,r-c)
            data.append((F(r,den),F(c,den),F(b,den)))
            fees.append(None if rng.randrange(4)==0 else F(rng.randint(0,10),rng.randint(1,7)))
        cases.append((data,edges,fees))
    counts = {s:0 for s in ("infeasible","zero","positive")}
    for data,edges,fees in cases:
        for eps in (F(1,2),F(2,3),F(1)):
            counts[verify(data,edges,fees,eps)] += 1
    print(f"{len(cases)} forest inputs at 3 tolerances matched exact subset/flow: {counts}")


if __name__ == "__main__":
    run()
