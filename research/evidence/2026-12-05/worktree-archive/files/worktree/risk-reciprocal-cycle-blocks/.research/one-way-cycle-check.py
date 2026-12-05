from fractions import Fraction as Q
from itertools import product
from random import Random

from directed_oracle import exact

Z=Q(0)

def plus(x,y):
    return x[0]+y[0], x[1]+y[1]

def minus(x,y):
    return x[0]-y[0], x[1]-y[1]

def eval_at(f,t):
    return f[0]*t+f[1]

def normalized_arcs(data,arcs):
    ans={}
    for (a,b),cap in arcs.items():
        implied=min(data[a][0],data[b][1])
        ans[a,b]=implied if cap is None else min(cap,implied)
    return ans

def reduce_nets(data,arcs,cycle,tree):
    n=len(data)
    delta=[a-b for a,b,_,_ in data]
    if sum(delta):
        return None
    graph=[[] for _ in data]
    for a,b in tree:
        graph[a].append(b)
        graph[b].append(a)
    residual_edges={}
    reserve={}
    row=[(0,d[0]) for d in data]
    col=[(0,d[1]) for d in data]
    children={}
    interval=None
    def add(a,b,load):
        reserve[a,b]=load
        row[a]=minus(row[a],load)
        col[b]=minus(col[b],load)
    def descend(v,p):
        children[v]=[u for u in graph[v] if u!=p]
        d=delta[v]
        for u in children[v]:
            net=descend(u,v)
            if net is None:
                return None
            d+=net
        if p is None:
            return d
        a,b=(v,p) if d>=0 else (p,v)
        if abs(d)>arcs.get((a,b),Z):
            return None
        add(a,b,(0,abs(d)))
        residual_edges[p,v]=min(arcs.get((a,b),Z)-abs(d),arcs.get((b,a),Z))
        return d
    rem={v:descend(v,None) for v in cycle}
    if any(d is None for d in rem.values()):
        return None
    offset=Z
    for i,(v,u) in enumerate(zip(cycle,(*cycle[1:],cycle[0]))):
        if i:
            offset+=rem[v]
        if (v,u) in arcs:
            span=(-offset,arcs[v,u]-offset)
            add(v,u,(1,offset))
        else:
            span=(-arcs[u,v]-offset,-offset)
            add(u,v,(-1,-offset))
        interval=span if interval is None else (max(interval[0],span[0]),min(interval[1],span[1]))
    assert row==col
    low,high=interval
    for slope,const in row:
        if slope>0:
            low=max(low,-const/slope)
        elif slope<0:
            high=min(high,-const/slope)
        elif const<0:
            return None
    if low>high:
        return None
    return (low,high),row,residual_edges,reserve,children

def local_fixed(root,opened,children,edges,margins,data,parent_cap):
    bands={}
    def recurse(v,p):
        cs=children[v]
        for child in cs:
            if not recurse(child,v):
                return False
        low=sum(bands[c][0] for c in cs)
        high=sum(bands[c][1] for c in cs)
        cap=parent_cap if p is None else edges[p,v]
        mode_cap=min(margins[v],data[v][2]+(data[v][3] if v in opened else 0))
        margin=margins[v]
        band=max(Z,margin-mode_cap-high),min(cap,margin-low)
        if band[0]>band[1]:
            return False
        bands[v]=band
        return True
    return bands if recurse(root,None) else None

def invert(domain,f,band):
    left,right=domain
    a,b=f
    if not a:
        return domain if band[0]<=b<=band[1] else None
    x,y=(band[0]-b)/a,(band[1]-b)/a
    lo,hi=max(left,min(x,y)),min(right,max(x,y))
    return (lo,hi) if lo<=hi else None

def witness_for(v,parent_load,opened,children,bands,margins,data,out):
    cs=children[v]
    base=sum(bands[u][0] for u in cs)
    cap=data[v][2]+(data[v][3] if v in opened else 0)
    excess=max(Z,margins[v]-parent_load-cap-base)
    for u in cs:
        lo,hi=bands[u]
        extras=min(excess,hi-lo)
        excess-=extras
        load=lo+extras
        witness_for(u,load,opened,children,bands,margins,data,out)
        out[v,u]=out[u,v]=load
    assert excess==0
    out[v,v]=margins[v]-parent_load-sum(out[v,u] for u in cs)
    assert 0<=out[v,v]<=cap

def solve(data,arcs,cycle,tree,fees,budget):
    arcs=normalized_arcs(data,arcs)
    available=reduce_nets(data,arcs,cycle,tree)
    if available is None:
        return None
    domain,affine,edges,reservations,children=available
    margins=[max(eval_at(f,domain[0]),eval_at(f,domain[1])) for f in affine]
    local={}
    param={v:(-affine[v][0],margins[v]-affine[v][1]) for v in cycle}
    def subtree(v):
        return [v]+[w for u in children[v] for w in subtree(u)]
    breaks=set(domain)
    for v in cycle:
        sites=[i for i in subtree(v) if fees[i] is not None]
        intervals=[]
        cap=max(eval_at(param[v],e) for e in domain)
        for bits in product((0,1),repeat=len(sites)):
            opened={k for k,b in zip(sites,bits) if b}
            cost=sum(fees[k] for k in opened)
            if cost>budget:
                continue
            bands=local_fixed(v,opened,children,edges,margins,data,cap)
            if bands is not None:
                interval=invert(domain,param[v],bands[v])
                if interval is not None:
                    intervals.append((cost,interval,opened,bands))
        local[v]=intervals
        # Independently enumerate local modes and check the at-most budget union is an interval.
        for b in range(budget+1):
            modes=sorted(interval for cost,interval,*_ in intervals if cost<=b)
            if not modes:
                continue
            left,right=modes[0]
            for l,r in modes[1:]:
                assert l<=right
                right=max(right,r)
            breaks.update((left,right))
    ordered=sorted(breaks)
    probes=set(ordered)|{(a+b)/2 for a,b in zip(ordered,ordered[1:])}
    best=None
    for t in sorted(probes):
        choices=[]
        for v in cycle:
            candidates=[item for item in local[v] if item[1][0]<=t<=item[1][1]]
            if not candidates:
                break
            choices.append(min(candidates,key=lambda x:x[0]))
        else:
            cost=sum(item[0] for item in choices)
            if cost>budget or (best is not None and cost>=best[0]):
                continue
            out={}
            opened=set()
            for v,(_,_,active,bands) in zip(cycle,choices):
                witness_for(v,eval_at(param[v],t),active,children,bands,margins,data,out)
                opened |= active
            for (a,b),load in reservations.items():
                out[a,b]=out.get((a,b),Z)+eval_at(load,t)
            for (a,b),x in out.items():
                cap=(data[a][2]+(data[a][3] if a in opened else 0)) if a==b else arcs.get((a,b),Z)
                assert 0<=x<=cap
            for v,(r,c,_,_) in enumerate(data):
                assert sum(x for (a,b),x in out.items() if a==v)==r
                assert sum(x for (a,b),x in out.items() if b==v)==c
            best=(cost,opened,t)
    return best

def audit(data,arcs,cycle,tree,fees):
    cap=sum(k for k in fees if k is not None)
    expected=exact(data,normalized_arcs(data,arcs),fees)
    candidate=solve(data,arcs,cycle,tree,fees,cap)
    assert (candidate[0] if candidate is not None else None)==expected
    if expected is not None and expected>0:
        assert solve(data,arcs,cycle,tree,fees,expected-1) is None
    return expected, None if candidate is None else candidate[-1]

def controls():
    cycle=(0,1,2)
    full=(2**100)+1
    arcs={(0,1):full,(1,2):None,(2,0):full}
    data=[(full,full,0,0) for _ in cycle]
    assert audit(data,arcs,cycle,(),(None,None,None))==(0,full)
    # For a positive-width raw range, a root's free cap makes a single nonintegral interior point feasible.
    arcs={(0,1):2,(1,2):2,(2,0):2,(2,3):Q(3,2),(3,2):Q(3,2)}
    data=[(Q(2),Q(2),Q(2),0),(Q(2),Q(2),Q(2),0),(Q(2),Q(2),Z,0),(Q(3,2),Q(3,2),Z,0)]
    tree=((2,3),)
    assert reduce_nets(data,normalized_arcs(data,arcs),cycle,tree)[0]==(0,2)
    assert audit(data,arcs,cycle,tree,(None,)*4)==(0,Q(1,2))
    # A mixed orientation and one attached vertex with unequal reciprocal capacities.
    arcs={(0,1):3,(1,2):3,(0,2):3,(2,3):2,(3,2):3}
    data=[(Q(3),Q(1),Q(1),0),(Q(2),Q(2),0,Q(2)),(Q(3),Q(5),Q(1),1),(Q(2),Q(2),0,1)]
    assert audit(data,arcs,cycle,((2,3),),(None,0,3,1))==(0,0)
    print('binary-long singleton, interior rational singleton, and mixed-orientation controls passed')

if __name__=='__main__':
    controls()
    rng=Random(925894)
    stats=[0,0,0,0]
    for rep in range(518):
        q=rng.randrange(3,6)
        n=q+rng.randrange(4)
        cycle=tuple(range(q))
        tree=tuple((rng.randrange(i),i) for i in range(q,n))
        arcs={}
        for a,b in zip(cycle,(*cycle[1:],cycle[0])):
            edge=(a,b) if rng.randrange(2) else (b,a)
            arcs[edge]=Q(rng.randrange(1,9),rng.choice((1,2,3)))
        for a,b in tree:
            caps=[Q(rng.randrange(5),rng.choice((1,2,3))) for _ in range(2)]
            if not any(caps):
                caps[0]=Q(1)
            for edge,cap in zip(((a,b),(b,a)),caps):
                if cap:
                    arcs[edge]=cap
        rows=[Z]*n
        cols=[Z]*n
        for (a,b),cap in arcs.items():
            amount=cap*rng.randrange(4)/3
            rows[a]+=amount
            cols[b]+=amount
        if rep%17==0:
            arcs[next(iter(arcs))]=None
        fees=tuple(rng.randrange(4) if rng.randrange(5) else None for i in range(n))
        data=[]
        for a,b in zip(rows,cols):
            diag=Q(rng.randrange(4),3)
            c=Q(rng.randrange(4),3)
            d=Q(rng.randrange(5),3)
            data.append((a+diag,b+diag,c,d))
        if rep%13==0:
            a,b,c,d=data[0]
            data[0]=(a+Q(1,7),b,c,d)
        opt,_=audit(data,arcs,cycle,tree,fees)
        stats[0]+=1
        stats[1]+=opt is not None
        stats[2]+=opt==0
        stats[3]+=opt is not None and opt>0
    print('rational one-way unicyclic inputs / feasible / zero / positive',stats)

