from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path

root=Path(__file__).resolve().parents[2]
old=run_path(str(root/"risk-private-port-linkability-rank/.research/private-port-rank-check.py"))
max_flow=old["max_flow"]
oracle=root/"risk-bounded-cycle-rank-reciprocal-core/.research/directed_oracle.py"
direct=run_path(str(oracle))["direct"]
stats=Counter()

def solve_envelope(R,S,arcs,diag):
    n=len(R)
    if sum(R)!=sum(S): return None
    cells={(i,i):v for i,v in enumerate(diag)}|arcs
    caps={(i,n+j):c for (i,j),c in cells.items()}
    caps.update({(2*n,i):r for i,r in enumerate(R)})
    caps.update({(n+i,2*n+1):s for i,s in enumerate(S)})
    amount,residual=max_flow(2*n+2,caps,2*n,2*n+1)
    if amount!=sum(R): return None
    return cells,{(i,j):residual.get((n+j,i),0) for i,j in cells}

def arc_max(cells,x,e,n,wrong=None):
    u,v=e
    residual={}
    for (i,j),c in cells.items():
        if (i,j)==e and wrong!="retain_target_reverse": continue
        if wrong=="remove_opposite_original" and (i,j)==(v,u): continue
        if (i,j)!=e:
            residual[i,n+j]=c-x[i,j]
        residual[n+j,i]=x[i,j]
    q,_=max_flow(2*n,residual,n+v,u)
    return x[e]+min(cells[e]-x[e],q)

def fixed_amount(R,S,arcs,diag,e,x):
    u,v=e
    if x>min(R[u],S[v],arcs.get(e,0)): return False
    r,s=list(R),list(S)
    r[u]-=x; s[v]-=x
    data=list(zip(r,s,diag,[0]*len(r)))
    return direct(data,arcs|{e:0},())

def delta(cap):
    return sum(abs(cap.get((u,v),0)-cap.get((v,u),0))
               for u,v in {tuple(sorted(e)) for e in cap})

def support(arcs):
    return {tuple(sorted(e)) for e,c in arcs.items() if c}

def spanning(n,edges):
    ptr=list(range(n))
    def root(u):
        while ptr[u]!=u: u=ptr[u]
        return u
    tree=[]
    for u,v in sorted(edges):
        a,b=root(u),root(v)
        if a!=b:
            ptr[a]=b
            tree.append((u,v))
    return tuple(tree)

def recover(n,edges,tree,chord,delta):
    values={e:x for e,x in chord.items()}
    remainder=list(delta)
    for (u,v),x in chord.items():
        remainder[u]-=x
        remainder[v]+=x
    linked=[[] for _ in range(n)]
    for u,v in tree:
        linked[u].append(v); linked[v].append(u)
    seen=set()
    for r in range(n):
        if r in seen: continue
        fringe=[(r,None)]; seen.add(r)
        for u,p in fringe:
            for v in linked[u]:
                if v in seen: continue
                seen.add(v); fringe.append((v,u))
        for u,p in reversed(fringe):
            if p is None:
                assert remainder[u]==0
                break
            values[tuple(sorted((u,p)))]=remainder[u] if u<p else -remainder[u]
            remainder[p]+=remainder[u]
    assert set(values)==edges
    return values

def two_coordinates(R,S,arcs,reduced,flow,oldtree=None,newtree=None):
    n=len(R)
    old=support(arcs)
    new=support(reduced)
    if oldtree is None: oldtree=spanning(n,old)
    if newtree is None: newtree=spanning(n,new)
    d=[r-s for r,s in zip(R,S)]
    y={e:flow.get(e,0)-flow.get(e[::-1],0) for e in old}
    oldchords=tuple(sorted(old-set(oldtree)))
    newchords=tuple(sorted(new-set(newtree)))
    z=recover(n,old,oldtree,{e:y[e] for e in oldchords},d)
    assert z==y and all(z[e]==0 for e in old-new)
    padded=recover(n,new,newtree,{e:z[e] for e in newchords},d)|{e:0 for e in old-new}
    assert padded==y
    return tuple(y[e] for e in oldchords),tuple(y[e] for e in newchords)

def trim_pairwise(R,S,arcs,tiers):
    diag=tuple(max(t) for t in tiers)
    found=solve_envelope(R,S,arcs,diag)
    if found is None: return None
    cells,x=found
    new={}
    for a in sorted(support(arcs)):
        b=a[::-1]
        if arcs.get(a,0)<arcs.get(b,0): a,b=b,a
        A=arcs.get(a,0)
        B=arcs.get(b,0)
        original_max=[]
        for e in (a,b):
            orig=arcs.get(e,0)
            expected=max(p for p in range(min(R[e[0]],S[e[1]],orig)+1)
                         if fixed_amount(R,S,arcs,diag,e,p))
            found=arc_max(cells,x,e,len(R)) if orig else 0
            assert found==expected
            original_max.append(expected)
        M,N=original_max
        u,v=(max(M,N),max(M,N)) if M<=B else (M,B)
        key=lambda uv:(abs(uv[0]-uv[1]),min(uv))
        if max(A,B)<=10:
            assert (u,v)==min(product(range(M,A+1),range(N,B+1)),key=key)
            stats["brute pair box minima"]+=1
        stats["case M_a<=m"]+=M<=B
        stats["case M_a>m"]+=M>B
        new[a],new[b]=u,v
    assert delta(new)<=delta(arcs)
    assert {e for e,c in new.items() if c and new.get(e[::-1],0)} <= {
        e for e,c in arcs.items() if c and arcs.get(e[::-1],0)}
    stats["D strictly reduced"]+=delta(new)<delta(arcs)
    stats["union support edges deleted"]+=len(support(arcs)-support(new))
    return new

def check(R,S,arcs,tiers,restricted=None):
    new=trim_pairwise(R,S,arcs,tiers)
    for d in product(*tiers):
        if restricted is not None and not restricted(d): continue
        orig=solve_envelope(R,S,arcs,d)
        reduced=solve_envelope(R,S,new,d) if new is not None else None
        assert (orig is None)==(reduced is None)
        stats["allowed mode comparisons"]+=1
        if orig is not None:
            two_coordinates(R,S,arcs,new,orig[1])
            two_coordinates(R,S,arcs,new,reduced[1])
            stats["feasible coordinate roundtrips"]+=1
    stats["instances"]+=1
    return new

def paired(edges):
    return {(a,b):c for (u,v),c in edges.items() for a,b in ((u,v),(v,u))}

# All original nodes have positive margins; both a reciprocal chord and a bridge disappear.
R=S=(1,)*6
square=[(0,1),(1,2),(2,3),(3,0)]
arcs=paired({e:1 for e in square})|paired({(0,2):2,(0,4):3,(4,5):1})
new=check(R,S,arcs,((0,),)*6)
assert support(arcs)-support(new)=={(0,2),(0,4)}
oldtree=((0,2),(0,1),(2,3),(0,4),(4,5))
newtree=((0,1),(1,2),(2,3),(4,5))
for k in range(-4,5):
    t=Q(k,4)
    flow={(u,v):(1+t)/2 for u,v in square}|{(v,u):(1-t)/2 for u,v in square}|{(4,5):1,(5,4):1}
    assert all(0<=v<=new[e] for e,v in flow.items())
    assert [sum(x for (a,b),x in flow.items() if a==v) for v in range(6)]==list(R)
    assert [sum(x for (a,b),x in flow.items() if b==v) for v in range(6)]==list(S)
    assert two_coordinates(R,S,arcs,new,flow,oldtree,newtree)==((-t,t),(-t,))

# A deleted bridge disconnects two components with nonzero local vertex divergences.
arcs=paired({(0,1):3,(2,3):3,(0,2):3})
R=(2,1,1,2); S=(1,2,2,1)
new=check(R,S,arcs,((0,),)*4)
assert support(new)=={(0,1),(2,3)}

# Envelope-optimality can differ from behavior under a joint opening limit.
R=S=(1,1,1,1)
arcs=paired({(0,1):1,(0,2):1,(1,3):1})|{(0,1):3}
tiers=((0,),(0,),(0,1),(0,1))
new=check(R,S,arcs,tiers,lambda d:sum(d)<=1)
assert support(new)==support(arcs)
for d in ((0,0,0,0),(0,0,0,1),(0,0,1,0)):
    assert not fixed_amount(R,S,arcs,d,(0,1),1)
    assert not fixed_amount(R,S,arcs,d,(1,0),1)

rng=Random(120502)
for j in range(160):
    n=4
    arcs={(u,v):rng.randrange(1,4) for u,v in product(range(n),repeat=2)
          if u!=v and rng.randrange(3)}
    seed={e:rng.randrange(c+1) for e,c in arcs.items()}
    seed.update({(v,v):rng.randrange(3) for v in range(n)})
    R=[sum(x for (u,v),x in seed.items() if u==i) for i in range(n)]
    S=[sum(x for (u,v),x in seed.items() if v==i) for i in range(n)]
    if j%3==0 and R[0]>0: R[0]-=1; R[3]+=1
    tiers=tuple((rng.randrange(2),rng.randrange(1,4)) for v in range(n))
    check(tuple(R),tuple(S),arcs,tiers,(lambda d:sum(d)<=4) if j%2 else None)
print(stats)
