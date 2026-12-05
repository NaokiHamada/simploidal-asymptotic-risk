from collections import deque
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random


def direct(margins, caps, arcs):
    n = len(margins)
    if min(margins, default=0) < 0:
        return False
    source, sink = 2*n, 2*n+1
    residual = [dict() for _ in range(2*n+2)]

    def arc(i,j,cap):
        residual[i][j], residual[j][i] = cap, 0

    total = sum(margins)
    for i,r in enumerate(margins):
        arc(source,i,r)
        arc(n+i,sink,r)
        arc(i,n+i,caps[i])
    for i,j,cap in arcs:
        arc(i,n+j,total if cap is None else cap)
        arc(j,n+i,total if cap is None else cap)
    while total:
        parent = {source:source}
        queue = deque([source])
        while queue and sink not in parent:
            i = queue.popleft()
            for j,cap in residual[i].items():
                if cap and j not in parent:
                    parent[j] = i
                    queue.append(j)
        if sink not in parent:
            return False
        path,j = [],sink
        while j != source:
            path.append((parent[j],j))
            j = parent[j]
        delta = min(residual[i][j] for i,j in path)
        for i,j in path:
            residual[i][j] -= delta
            residual[j][i] += delta
        total -= delta
    return True


def cut_works(data, tree, cut, loads, opened):
    margins = [Q(r) for r,_,_ in data]
    for (u,v,_),t in zip(cut,loads):
        margins[u] -= t
        margins[v] -= t
    if min(margins,default=0) < 0:
        return False
    caps = []
    for v,(r,c,b) in enumerate(data):
        free = min(c,margins[v])
        offered = min(c+b,margins[v])-free
        caps.append(free+(offered if v in opened else 0))
    return direct(margins,caps,tree)


def check_grid(data, tree, cut, bipartite):
    div = 1 if bipartite else 2
    grids = [
        [Q(i,div) for i in range(div*min(data[u][0],data[v][0], cap if cap is not None else data[u][0])+1)]
        for u,v,cap in cut
    ]
    checks = 0
    for k in range(len(data)+1):
        for opened in combinations(range(len(data)),k):
            caps = [c+(b if i in opened else 0) for i,(_,c,b) in enumerate(data)]
            expected = direct([r for r,_,_ in data],caps,tree+cut)
            found = any(cut_works(data,tree,cut,loads,opened) for loads in product(*grids))
            assert found == expected
            checks += 1
    return checks


def cycle_fixed_interval_sample(data, caps, opened, t):
    prev = (t,t)
    for v,(r,c,b) in enumerate(data[:-1]):
        lo,hi = prev
        upper = r-lo
        if caps[v] is not None:
            upper = min(upper,caps[v])
        prev = (max(0,r-c-(b if v in opened else 0)-hi),upper)
        if prev[0] > prev[1]:
            return False
    r,c,b = data[-1]
    return max(prev[0],0,r-c-(b if len(data)-1 in opened else 0)-t) <= min(prev[1],r-t)


def projections(data, caps, k, step):
    top = min(data[0][0],data[-1][0])
    if caps[-1] is not None:
        top = min(top,caps[-1])
    intervals = []
    for j in range(k+1):
        for opened in combinations(range(len(data)),j):
            values = [Q(i,step) for i in range(step*top+1)
                      if cycle_fixed_interval_sample(data,caps,opened,Q(i,step))]
            if values:
                intervals.append((values[0],values[-1]))
    merged = []
    for lo,hi in sorted(intervals):
        if merged and lo <= merged[-1][1]:
            merged[-1] = (merged[-1][0],max(hi,merged[-1][1]))
        else:
            merged.append((lo,hi))
    return merged


def run():
    assert projections([(4,0,2),(1,0,0),(4,0,2),(5,0,0)], [None]*4,1,1) == [(1,2),(3,4)]
    assert projections([(1,0,0),(2,0,1),(2,0,1)], [1]*3,1,2) == [(0,0),(1,1)]
    states = [(r,c,b) for r in range(4) for c in range(r+1) for b in range(r-c+1)]
    for data in product(states,repeat=3):
        for k in (1,2):
            assert len(projections(data,[None]*3,k,2)) <= 1
    rng = Random(219)
    checks = 0
    for _ in range(100):
        n = rng.randrange(3,7)
        tree = []
        for v in range(1,n):
            tree.append((rng.randrange(v),v,rng.choice([None,1,2,3])))
        available = [(i,j) for i,j in combinations(range(n),2) if (i,j) not in {(u,v) for u,v,_ in tree}]
        cut = [(i,j,rng.choice([None,1,2,3]))
               for i,j in rng.sample(available,min(len(available),rng.randint(1,2)))]
        data = [rng.choice(states) for _ in range(n)]
        parity = [0]*n
        for i,j,_ in tree:
            parity[j] = 1-parity[i]
        bipartite = all(parity[i] != parity[j] for i,j,_ in cut)
        checks += check_grid(data,tree,cut,bipartite)
        # Where a finer witness is allowed, every integer-grid result must survive.
        if bipartite:
            check_grid(data,tree,cut,False)
    print(f"{len(states)**3} pure triangle cases; {checks} fixed-opening checks on 100 graphs; both exact gap examples passed")


if __name__ == "__main__":
    run()
