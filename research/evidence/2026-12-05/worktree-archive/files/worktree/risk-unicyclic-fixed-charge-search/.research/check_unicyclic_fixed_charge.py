from collections import deque
from fractions import Fraction as Q
from itertools import combinations
from math import lcm
from random import Random


def hull(entries):
    intervals = [x for x in entries if x is not None]
    return (min(x[0] for x in intervals),max(x[1] for x in intervals)) if intervals else None


def contains(interval,x):
    return interval is not None and interval[0] <= x <= interval[1]


def fit(lo,hi):
    return (lo,hi) if lo <= hi else None


def merged(a,b):
    n = len(a)-1
    return [hull((a[s][0]+b[k-s][0],a[s][1]+b[k-s][1])
                 for s in range(k+1) if a[s] is not None and b[k-s] is not None)
            for k in range(n+1)]


def forest_table(data,edges,vertices,root,port_cap,n):
    # data[v] = (degree upper, closed lower, optional open lower).
    def visit(v,parent,cap):
        accum = [(0,0)]*(n+1)
        for (a,b), edge_cap in edges.items():
            if v not in (a,b):
                continue
            w = a if v==b else b
            if w in vertices and w != parent:
                accum = merged(accum,visit(w,v,edge_cap))
        upper, closed, opened = data[v]
        result = []
        for k in range(n+1):
            alternatives = []
            for z,lower in enumerate((closed,opened)):
                if lower is None or z>k or accum[k-z] is None:
                    continue
                lo,hi = accum[k-z]
                alternatives.append(fit(max(0,lower-hi),min(cap,upper-lo)))
            result.append(hull(alternatives))
        return result
    return visit(root,None,port_cap)


class Decision:
    def __init__(self,data,edges,d):
        self.n,self.d = n,d = len(data),d
        self.data,self.edges = data,edges
        self.cap = edges[(0,d-1)]
        self.points = {0,self.cap}
        self.tree = {e:c for e,c in edges.items() if e!=(0,d-1)}
        self.groups = {}
        adjacency = [{b if v==a else a for a,b in self.tree if v in (a,b)} for v in range(n)]

        def subtree(v,p):
            return {v}.union(*(subtree(w,v) for w in adjacency[v]-{p}))

        pref = set()
        for i in range(d):
            group = [(0,0)]*(n+1)
            extra = set()
            for v in adjacency[i]-set(range(d)):
                component = subtree(v,i)
                extra |= component
                group = merged(group,forest_table(data,self.tree,component,v,
                                                  self.tree[min(v,i),max(v,i)],n))
            output_cap = self.cap if i==d-1 else self.tree[i,i+1]
            upper,closed,opened = data[i]
            rows = {}
            for z,lower in enumerate((closed,opened)):
                if lower is None:
                    continue
                for b,child_sum in enumerate(group):
                    if child_sum is None:
                        continue
                    L,U = max(0,lower-child_sum[1]),upper-child_sum[0]
                    if L>U:
                        continue
                    modified = list(data)
                    modified[i] = (U,max(0,L-output_cap),None)
                    domains = forest_table(modified,self.tree,pref|{i},0,self.cap,n)
                    for a,interval in enumerate(domains):
                        if interval is not None and a+b+z<=n:
                            self.points.update(interval)
                            rows.setdefault(a+b+z,[]).append((a,L,U,output_cap,interval))
            self.groups[i] = rows
            pref |= extra|{i}
        self.points = sorted(self.points)
        self.evaluations = 0

    def evaluate(self,q):
        self.evaluations += 1
        previous = [(q,q)]*(self.n+1)
        for i in range(self.d):
            new = []
            for k in range(self.n+1):
                intervals = []
                for a,L,U,cap,domain in self.groups[i].get(k,[]):
                    if contains(domain,q):
                        prior = previous[a]
                        assert prior is not None
                        result = fit(max(0,L-prior[1]),min(cap,U-prior[0]))
                        assert result is not None
                        intervals.append(result)
                new.append(hull(intervals))
            previous = new
        return previous

    def witness_load(self,k,div=2):
        for q in self.points:
            if (q*div).denominator == 1 and contains(self.evaluate(q)[k],q):
                return q
        for left,right in zip(self.points,self.points[1:]):
            lo,hi = int(left*div)+1, -((-right*div)//1)-1
            if lo>hi:
                continue
            if self.evaluate(Q(lo,div))[k] is None:
                continue
            low,high = lo,hi+1
            while low<high:
                mid = (low+high)//2
                q = Q(mid,div)
                interval = self.evaluate(q)[k]
                assert interval is not None
                if q>=interval[0]:
                    high = mid
                else:
                    low = mid+1
            if low<=hi:
                q=Q(low,div)
                if contains(self.evaluate(q)[k],q):
                    return q
        return None


def direct(data,edges,selected,cut=None,q=0):
    n=len(data)
    source,sink=2*n,2*n+1
    graph=[dict() for _ in range(2*n+2)]
    margins=[Q(row[0]) for row in data]
    if cut is not None:
        for v in cut:
            margins[v] -= q
    if min(margins,default=0)<0:
        return False

    def insert(i,j,c):
        graph[i][j],graph[j][i] = c,0

    total=sum(margins)
    for v,(upper,closed,opened) in enumerate(data):
        diag = upper-(opened if v in selected and opened is not None else closed)
        insert(source,v,margins[v])
        insert(v+n,sink,margins[v])
        insert(v,v+n,diag)
    for (i,j),cap in edges.items():
        if (i,j)!=cut:
            insert(i,j+n,cap)
            insert(j,i+n,cap)
    while total:
        parent={source:source}
        queue=deque([source])
        while queue and sink not in parent:
            i=queue.popleft()
            for j,cap in graph[i].items():
                if cap and j not in parent:
                    parent[j]=i
                    queue.append(j)
        if sink not in parent:
            return False
        path,j=[],sink
        while j!=source:
            path.append((parent[j],j))
            j=parent[j]
        delta=min(graph[i][j] for i,j in path)
        for i,j in path:
            graph[i][j]-=delta
            graph[j][i]+=delta
        total-=delta
    return True


def optimum(data,edges,d,cut=None,q=0):
    allowed=[i for i,(_,_,v) in enumerate(data) if v is not None]
    return next((k for k in range(len(allowed)+1)
                 if any(direct(data,edges,S,cut,q) for S in combinations(allowed,k))),len(data)+1)


def verify(data,edges,d):
    solver=Decision(data,edges,d)
    exact=optimum(data,edges,d)
    if exact<=len(data):
        check=solver.witness_load(exact,1 if d%2==0 else 2)
        assert check is not None
        assert optimum(data,edges,d,(0,d-1),check)==exact
    if exact:
        assert solver.witness_load(min(exact-1,len(data)),1 if d%2==0 else 2) is None
    for t in range(3*solver.cap+1):
        q=Q(t,3)
        exact_at_q=optimum(data,edges,d,(0,d-1),q)
        intervals=solver.evaluate(q)
        assert all(contains(interval,q)==(k>=exact_at_q) for k,interval in enumerate(intervals))
    return exact


def run():
    square={(0,1):4,(1,2):4,(2,3):4,(0,3):4}
    data=[(4,4,2),(1,1,None),(4,4,2),(5,5,None)]
    assert verify(data,square,4)==1
    factor=2**150+1
    scaled_data=[(r*factor,c*factor,None if b is None else b*factor) for r,c,b in data]
    scaled_edges={e:u*factor for e,u in square.items()}
    scaled=Decision(scaled_data,scaled_edges,4)
    assert scaled.witness_load(1,1) is not None and scaled.witness_load(0,1) is None
    assert scaled.evaluations < 2000
    rational_data = [(Q(3,2),Q(4,3),Q(1,3)), (Q(3,4),Q(3,4),None),
                     (Q(5,3),Q(5,3),Q(2,3)), (Q(7,4),Q(3,2),None)]
    rational_edges = {(0,1):Q(4,3),(1,2):Q(7,6),(2,3):Q(5,4),(0,3):Q(3,2)}
    denom = lcm(*(x.denominator for row in rational_data for x in row if x is not None),
                *(x.denominator for x in rational_edges.values()))
    integer_data = [tuple(None if x is None else int(x*denom) for x in row) for row in rational_data]
    integer_edges = {e:int(cap*denom) for e,cap in rational_edges.items()}
    budget = optimum(rational_data,rational_edges,4)
    normalized = Decision(integer_data,integer_edges,4)
    assert budget<=len(rational_data)
    found = normalized.witness_load(budget,1)
    assert found is not None
    assert optimum(rational_data,rational_edges,4,(0,3),found/denom)==budget
    if budget:
        assert normalized.witness_load(budget-1,1) is None
    rng=Random(221)
    for _ in range(132):
        d=rng.randint(3,6)
        n=d+rng.randrange(3)
        edges={(v,v+1):rng.randrange(1,5) for v in range(d-1)}
        edges[0,d-1]=rng.randrange(1,5)
        for v in range(d,n):
            edges[rng.randrange(v),v]=rng.randrange(1,5)
        data=[]
        for i in range(n):
            r=rng.randrange(5)
            l=rng.randrange(r+1)
            b=None if rng.randrange(4)==0 else rng.randrange(l+1)
            data.append((r,l,b))
        verify(data,edges,d)
    print(f"134 exact subset/flow unicyclic cases; wide integer square needs {scaled.evaluations} fixed-load evaluations")


if __name__=="__main__":
    run()
