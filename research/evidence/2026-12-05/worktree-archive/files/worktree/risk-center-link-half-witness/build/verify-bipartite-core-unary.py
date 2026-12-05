from collections import deque
from fractions import Fraction
from itertools import product
from random import Random

def caps(floors, edges):
    upper = floors.copy()
    for u, v, demand in edges:
        upper[u] = max(upper[u], demand - floors[v])
        upper[v] = max(upper[v], demand - floors[u])
    return upper

def side(vertices, edges):
    color = {}
    for root in vertices:
        if root in color:
            continue
        color[root] = 0
        todo = [root]
        while todo:
            cur = todo.pop()
            for u, v, _ in edges:
                other = v if u == cur else u if v == cur else None
                if other is None:
                    continue
                if other in color:
                    assert color[other] != color[cur]
                else:
                    color[other] = 1-color[cur]
                    todo.append(other)
    return color

def threshold_solve(vertices, floors, upper, edges, values):
    color = side(vertices, edges)
    def x(i,t):
        return upper[i]-t if color[i] else floors[i]+t
    source, sink = object(), object()
    adjacency = {source:{}, sink:{}}
    widths = {i:upper[i]-floors[i] for i in vertices}
    unary = {}
    constant = Fraction(0)
    for i in vertices:
        constant += values[i][x(i,0)]
        for k in range(1,widths[i]+1):
            node=(i,k)
            adjacency[node] = {}
            unary[node] = values[i][x(i,k)] - values[i][x(i,k-1)]
    def arc(u,v,cap):
        adjacency[u][v]=adjacency[u].get(v,0)+cap
        adjacency[v].setdefault(u,0)
    barrier=1+sum(map(abs,unary.values()))
    for node, delta in unary.items():
        i,k=node
        if k>1: arc(node,(i,k-1),barrier)
        if delta<0:
            arc(source,node,-delta)
            constant+=delta
        elif delta>0:
            arc(node,sink,delta)
    for u,v,demand in edges:
        if color[u]: u,v=v,u
        alpha=floors[u]+upper[v]-demand
        assert alpha >=0
        for k in range(1+alpha,widths[v]+1):
            assert 1<=k-alpha<=widths[u]
            arc((v,k),(u,k-alpha),barrier)
    flow=Fraction(0)
    while True:
        parent={source:None}
        queue=deque([source])
        while queue and sink not in parent:
            u=queue.popleft()
            for v,residual in adjacency[u].items():
                if residual>0 and v not in parent:
                    parent[v]=u
                    queue.append(v)
        if sink not in parent:
            break
        path=[]
        v=sink
        while v is not source:
            u=parent[v]
            path.append((u,v))
            v=u
        amount=min(adjacency[u][v] for u,v in path)
        flow+=amount
        for u,v in path:
            adjacency[u][v]-=amount
            adjacency[v][u]+=amount
    assert flow < barrier
    witness={i:x(i,sum((i,k) in parent for k in range(1,widths[i]+1))) for i in vertices}
    assert all(witness[u]+witness[v]>=d for u,v,d in edges)
    assert constant+flow==sum(values[i][k] for i,k in witness.items())
    return constant+flow,witness

def solve(floors, weights, all_edges, core, components):
    upper=caps(floors,all_edges)
    core_edges=[(u,v,d) for u,v,d in all_edges if u in core and v in core]
    cost={i:{k:weights[i]*k for k in range(floors[i],upper[i]+1)} for i in core}
    private_witness={}
    unanchored_cost=0
    for component,root in components:
        internal=[(u,v,d) for u,v,d in all_edges if u in component and v in component]
        attached=[]
        if root is not None:
            for u,v,d in all_edges:
                if u==root and v in component: attached.append((v,d))
                if v==root and u in component: attached.append((u,d))
        states=[None] if root is None else range(floors[root],upper[root]+1)
        for k in states:
            lifted={i:floors[i] for i in component}
            for i,d in attached:
                lifted[i]=max(lifted[i],d-k)
            price={i:{n:weights[i]*n for n in range(lifted[i],upper[i]+1)} for i in component}
            value,witness=threshold_solve(component,lifted,upper,internal,price)
            private_witness[tuple(component),root,k]=witness
            if root is None:
                unanchored_cost+=value
            else:
                cost[root][k]+=value
    value,witness=threshold_solve(core,floors,upper,core_edges,cost)
    final=witness.copy()
    for component,root in components:
        tag=tuple(component),root,None if root is None else witness[root]
        final.update(private_witness[tag])
    assert all(final[u]+final[v]>=d for u,v,d in all_edges)
    assert sum(weights[i]*n for i,n in final.items())==value+unanchored_cost
    return value+unanchored_cost,final,cost

def brute(floors,weights,edges):
    upper=caps(floors,edges)
    best=None
    for counts in product(*(range(floors[i],upper[i]+1) for i in range(len(floors)))):
        if all(counts[u]+counts[v]>=d for u,v,d in edges):
            value=sum(w*x for w,x in zip(weights,counts))
            if best is None or value<best: best=value
    return best

sample=[(0,1,5),(1,2,5),(2,3,5),(3,0,5),(0,4,4),(0,5,4),(4,5,3)]
res,witness,unary=solve([1]*6,[Fraction(w) for w in (1,1,1,1,3,1)],sample,range(4),[((4,5),0)])
assert res==15 and list(unary[0].values())==[13,10,8,9]
assert res==brute([1]*6,[Fraction(w) for w in (1,1,1,1,3,1)],sample)
print("C4 + attached triangle:",res,witness,unary[0])

rng=Random(81057)
for _ in range(110):
    core=range(4)
    edges=[(u,v,rng.randrange(2,6)) for u,v in ((0,1),(1,2),(2,3),(3,0)) if rng.random()<.85]
    components=[]
    n=4
    for j in range(rng.randrange(1,4)):
        m=rng.randrange(1,3)
        group=tuple(range(n,n+m))
        root=rng.choice([*core,None])
        components.append((group,root))
        if m==2: edges.append((n,n+1,rng.randrange(2,6)))
        if root is not None:
            for vertex in group:
                if vertex==n or rng.random()<.5: edges.append((root,vertex,rng.randrange(2,6)))
        n+=m
    floors=[rng.randrange(1,3) for _ in range(n)]
    weights=[Fraction(rng.randrange(1,7),rng.randrange(1,5)) for _ in range(n)]
    optimum,witness,cost=solve(floors,weights,edges,core,components)
    assert optimum==brute(floors,weights,edges), (floors,weights,edges,optimum,witness,cost)
print("110 randomized exact full-enumeration comparisons passed")
