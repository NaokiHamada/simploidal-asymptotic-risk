from collections import defaultdict
from itertools import combinations, product
from math import prod
from pathlib import Path
from random import Random
from runpy import run_path

root=Path(__file__).resolve().parents[2]
oracle=root/"risk-bounded-cycle-rank-reciprocal-core/.research/directed_oracle.py"
direct=run_path(str(oracle))["direct"]
source=(root/"risk-blockwise-concentrated-clone-imbalance/.research/blockwise-clone-check.py").read_text(encoding="utf-8-sig")
exec(source[source.index("def block_components("):source.index("def reduction(")])

def side_divergences(edges,B,delta):
    graph=defaultdict(list)
    for u,v in set(edges)-set(B):
        graph[u].append(v); graph[v].append(u)
    b={}
    covered=set()
    for v in set().union(*map(set,B)):
        seen={v}; q=[v]
        for u in q:
            for w in graph[u]:
                if w not in seen:
                    q.append(w); seen.add(w)
        assert not seen&covered
        covered|=seen
        b[v]=sum(delta[u] for u in seen)
    assert sum(b.values())==0
    return b

def forest(vertices,ordered):
    ptr={u:u for u in vertices}
    def root(u):
        while ptr[u]!=u: u=ptr[u]
        return u
    tree=[]
    for e in ordered:
        u,v=map(root,e)
        if u!=v:
            ptr[u]=v
            tree.append(e)
    return tuple(tree)

def complete_flow(B,tree,chords,params,b,caps):
    adj=defaultdict(list)
    for u,v in tree:
        adj[u].append(v); adj[v].append(u)
    rem=b.copy()
    net={}
    for (u,v),x in zip(chords,params):
        net[u,v]=x
        rem[u]-=x; rem[v]+=x
    q=[(min(b),None)]
    for u,p in q:
        for v in adj[u]:
            if v!=p: q.append((v,u))
    assert len(q)==len(b)
    for u,p in reversed(q):
        if p is None:
            assert rem[u]==0
            break
        e=tuple(sorted((p,u)))
        x=rem[u]
        if abs(x)>caps[e]: return None
        net[e]=x if u<p else -x
        rem[p]+=x
    assert set(net)==set(B)
    return net

def on_block(B,b,C):
    K=sum(max(0,x) for x in b.values())
    deg={v:sum(v in e for e in B) for v in b}
    if all(n==2 for n in deg.values()):
        adj={u:sorted(v for e in B if u in e for v in e if v!=u) for u in b}
        order=[min(b),adj[min(b)][0]]
        while True:
            v=next(x for x in adj[order[-1]] if x!=order[-2])
            if v==order[0]: break
            order.append(v)
        oriented=list(zip(order,order[1:]+order[:1]))
        offsets=[]
        running=0
        for u,v in oriented:
            running+=b[u]
            offsets.append(running)
        assert offsets[-1]==0
        lo=max(-max(offsets),max(-C[tuple(sorted(e))]-s for e,s in zip(oriented,offsets)))
        hi=min(-min(offsets),min(C[tuple(sorted(e))]-s for e,s in zip(oriented,offsets)))
        return ({tuple(sorted((u,v))):(t+s) if u<v else -(t+s) for (u,v),s in zip(oriented,offsets)}
                for t in range(lo,hi+1)),max(0,hi-lo+1)
    factor={e:2*min(C[e],K)+1 for e in B}
    tree=forest(b,sorted(B,key=lambda e:(-factor[e],e)))
    chords=tuple(sorted(B-set(tree)))
    bound=prod(factor[e] for e in chords)
    best=min(prod(factor[e] for e in B-set(T)) for T in combinations(B,len(b)-1)
             if forest(b,T)==T)
    assert bound==best
    points=product(*(range(-min(C[e],K),1+min(C[e],K)) for e in chords))
    return (net for p in points if (net:=complete_flow(B,tree,chords,p,b,C)) is not None),bound

def grid(R,S,C):
    out=[]
    bounds=[]
    for B in block_components(C,len(R)):
        b=side_divergences(C,B,[a-z for a,z in zip(R,S)])
        net,bound=on_block(B,b,C)
        out.append(tuple(net))
        bounds.append(bound)
    return [{e:x for local in blocks for e,x in local.items()} for blocks in product(*out)],bounds

def paired(C):
    return {(a,b):c for (u,v),c in C.items() for a,b in ((u,v),(v,u))}

def reduce(R,S,C,y):
    r,s=list(R),list(S)
    residual={}
    for (u,v),x in y.items():
        if x<0: u,v,x=v,u,-x
        r[u]-=x; s[v]-=x
        residual[u,v]=residual[v,u]=C[tuple(sorted((u,v)))]-x
    assert r==s
    return r,s,residual

def audit(R,S,C,choices):
    nets,bounds=grid(R,S,C)
    comparisons=feasible=0
    for caps in product(*choices):
        original=direct(list(zip(R,S,caps,[0]*len(R))),paired(C),())
        reduced=False
        for net in nets:
            r,s,c=reduce(R,S,C,net)
            if min(r)<0: continue
            if direct(list(zip(r,s,caps,[0]*len(r))),c,()):
                reduced=True
                break
        assert original==reduced,(R,S,C,bounds,caps)
        comparisons+=1
        feasible+=original
    return comparisons,feasible,bounds

# A diamond and a triangle sharing only vertex zero, with a singleton cycle band.
C={(0,1):1,(1,2):2,(0,2):3,(0,3):4,(2,3):1,(0,4):1,(4,5):1,(0,5):2}
flow={(1,2):2,(0,3):3,(2,0):2,(0,4):1,(5,4):1,(5,0):1}
flow.update({(v,v):1 for v in range(6)})
def margins(flow):
    R=tuple(sum(x for (u,v),x in flow.items() if u==i) for i in range(6))
    S=tuple(sum(x for (u,v),x in flow.items() if v==i) for i in range(6))
    return R,S
R,S=margins(flow)
sample=audit(R,S,C,((0,1,3),)*6)
assert sorted(sample[2])==[1,9]
print("diamond + capped cycle:",sample)

rng=Random(120428)
checked=feasible=instances=0
for i in range(48):
    caps={e:rng.randrange(1,5) for e in C}
    flow={e:rng.randrange(c+1) for e,c in paired(caps).items()}
    flow.update({(v,v):rng.randrange(3) for v in range(6)})
    R,S=margins(flow)
    choices=[(rng.randrange(3),rng.randrange(3)) if v in (0,1,2,4) else (rng.randrange(3),)
             for v in range(6)]
    n,x,bound=audit(R,S,caps,choices)
    checked+=n; feasible+=x; instances+=1
print("random diamond+circular cases / exact mode comparisons / feasible:",instances,checked,feasible)
from fractions import Fraction as Q

def reduce_coherent(seed,caps):
    load={e:Q(x) for e,x in seed.items()}
    n=len(seed)-2*len(caps)
    def positive_cycles():
        def visit(v,path):
            for w in range(n):
                if load.get((v,w),0)<=load.get((w,v),0): continue
                if w==path[0]:
                    yield tuple(zip(path,path[1:]+(w,)))
                elif w not in path:
                    yield from visit(w,path+(w,))
        for v in range(n): yield from visit(v,(v,))
    steps=0
    while (cycle:=next(positive_cycles(),None)) is not None:
        f=min(load[u,v]-load[v,u] for u,v in cycle)/2
        assert f>0
        for u,v in cycle:
            load[u,v]-=f
            load[v,u]+=f
        steps+=1
    assert margins(load)==margins(seed)
    assert all(load[v,v]==seed[v,v] for v in range(n))
    assert all(0<=load[e]<=c for e,c in paired(caps).items())
    y={e:load[e]-load[e[::-1]] for e in caps}
    assert all(x.denominator==1 for x in y.values())
    return y,steps

steps=0
for i in range(60):
    caps={e:rng.randrange(1,6) for e in C}
    seed={e:rng.randrange(c+1) for e,c in paired(caps).items()}
    seed.update({(v,v):rng.randrange(3) for v in range(6)})
    y,n=reduce_coherent(seed,caps)
    R,S=margins(seed)
    assert y in grid(R,S,caps)[0]
    steps+=n
assert steps
print("Exact coherent-cancellation witnesses inside optimized box:",60,"cycles cancelled:",steps)
