from fractions import Fraction as Q
from heapq import heappop,heappush
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path
api=run_path(str(Path(__file__).with_name('single-deviation-check.py')))
baseline,direct_opt,fee_at,verify=(api[k] for k in ('baseline','direct_opt','fee_at','verify'))

def linear(n,arcs,s,t,k):
    g=[[] for _ in range(n)]
    refs={}
    for (a,b),(cap,cost) in arcs.items():
        i,j=len(g[a]),len(g[b])
        g[a].append([b,j,cap,cost]); g[b].append([a,i,0,-cost])
        refs[a,b]=i,cap,cost
    while k:
        d={s:0}; pred={}
        for _ in range(n-1):
            grew=False
            for a,bucket in enumerate(g):
                if a not in d: continue
                for i,(b,j,c,w) in enumerate(bucket):
                    if c and (b not in d or d[a]+w<d[b]):
                        d[b]=d[a]+w; pred[b]=a,i; grew=True
            if not grew: break
        if t not in pred: return None
        v=t; route=[]
        while v!=s:
            a,i=pred[v]; route.append((a,i)); v=a
            assert len(route)<n
        units=min(k,*(g[a][i][2] for a,i in route))
        for a,i in route:
            b,j,_,_=g[a][i]
            g[a][i][2]-=units; g[b][j][2]+=units
        k-=units
    use={e:c-g[e[0]][i][2] for e,(i,c,w) in refs.items() if c!=g[e[0]][i][2]}
    return sum(q*refs[e][2] for e,q in use.items()),use

def both(n,arcs,s,t):
    aux=[{} for _ in range(n)]
    def offer(a,b,c,flows):
        if b not in aux[a] or c<aux[a][b][0]: aux[a][b]=c,flows
    for (a,b),menu in arcs.items():
        if len(menu)>2: offer(a,b,menu[2],{(a,b):2})
    unit={e:(1,c[1]) for e,c in arcs.items()}
    for a,b in product(range(n),repeat=2):
        if a!=b and (part:=linear(n,unit,a,b,2)) is not None: offer(a,b,*part)
    dist={s:0}; pred={}; todo=[(0,s)]
    while todo:
        c,a=heappop(todo)
        if c!=dist[a]: continue
        if a==t: break
        for b,(w,loads) in aux[a].items():
            if b not in dist or c+w<dist[b]:
                dist[b]=c+w; pred[b]=a,loads; heappush(todo,(c+w,b))
    if t not in dist: return None
    union={}; v=t
    while v!=s:
        a,loads=pred[v]
        for e,q in loads.items(): union[e]=max(q,union.get(e,0))
        v=a
    recovered=linear(n,{e:(cap,0) for e,cap in union.items()},s,t,2)
    assert recovered is not None
    flow=recovered[1]
    cost=sum(arcs[e][q] for e,q in flow.items())
    assert cost<=dist[t]
    return cost,flow

def brute(n,arcs,s,t):
    best=None; order=tuple(arcs)
    for numbers in product(*(range(len(arcs[e])) for e in order)):
        balance=[0]*n
        for (a,b),x in zip(order,numbers): balance[a]+=x; balance[b]-=x
        if all(z==(2 if v==s else -2 if v==t else 0) for v,z in enumerate(balance)):
            p=sum(arcs[e][x] for e,x in zip(order,numbers))
            best=p if best is None else min(best,p)
    return best

def optimize(row,col,modes,known=None):
    prepaid={e:0 for e,p in modes.items() if not max(c for c,_ in p)}
    paid=sum(fee_at(modes[e],0) for e in prepaid)
    active={e:p for e,p in modes.items() if e not in prepaid}
    F,S,mins=baseline(row,col,active)
    if known is not None:
        assert verify(row,col,modes,known|prepaid) is not None
        assert sum(max(0,known[e]-mins[e]) for e in active)==S
        F=known
    if F is None or S>2: return None,S,None
    exposed=tuple(e for e in active if F[e]>mins[e])
    options=[(None,*sorted({c for c,p in active[e] if c<F[e]})) for e in exposed]
    best=verify(row,col,modes,F|prepaid); category=()
    n=len(row); source,sink=2*n,2*n+1
    for choice in product(*options):
        pins={e:b for e,b in zip(exposed,choice) if b is not None}
        if not pins: continue
        supplies={}; demands={}; start=paid; allowed={}; arcs={}; k=0
        for (u,v),levels in active.items():
            e=u,v
            if e in pins:
                b=pins[e]; q=F[e]-b
                k+=q
                supplies[u]=supplies.get(u,0)+q
                demands[v]=demands.get(v,0)+q
                allowed[e]=tuple((c,p) for c,p in levels if c==b)
                start+=min(p for c,p in allowed[e])
            else:
                allowed[e]=tuple((c,p) for c,p in levels if c>=F[e])
                start+=fee_at(allowed[e],F[e])
        assert 1<=k<=S<=2
        for (u,v),levels in allowed.items():
            e=u,v
            if e in pins: continue
            p0=fee_at(levels,F[e])
            values=tuple(p-p0 for i in range(1,k+1) if (p:=fee_at(levels,F[e]+i)) is not None)
            if values: arcs[u,n+v]=(0,*values)
            if F[e]>0: arcs[n+v,u]=(0,)*(min(k,F[e])+1)
        for u,q in supplies.items(): arcs[source,u]=(0,)*(q+1)
        for v,q in demands.items(): arcs[n+v,sink]=(0,)*(q+1)
        ans=(linear(2*n+2,{e:(1,c[1]) for e,c in arcs.items()},source,sink,1) if k==1
             else both(2*n+2,arcs,source,sink))
        if ans is None: continue
        path_cost,flows=ans
        w=F|pins; actual=start
        for (u,v),levels in allowed.items():
            e=u,v
            if e not in pins:
                w[e]+=flows.get((u,n+v),0)-flows.get((n+v,u),0)
                actual+=fee_at(levels,w[e])-fee_at(levels,F[e])
        assert actual<=start+path_cost
        assert verify(row,col,modes,w|prepaid)<=actual
        if actual<best:
            best=actual; category=tuple(sorted(F[e]-b for e,b in pins.items()))
    return best,S,category

def audit(row,col,modes,known=None):
    fee,S,pattern=optimize(row,col,modes,known)
    if S is None or S<=2:
        assert fee==direct_opt(row,col,modes),(row,col,modes,fee,S,pattern)
    return fee,S,pattern

def controls():
    for capacity in (1,2):
        row=col=(2,2,2)
        modes={(0,0):((0,0),(2,10)),(0,1):((0,0),(1,1),(capacity,2)),
               (0,2):((0,0),(2,Q(3,2))),(1,1):((2,0),),(2,2):((2,0),),
               (1,0):((2,0),),(2,0):((2,0),)}
        answer=audit(row,col,modes,{e:2 if e[0]==e[1] else 0 for e in modes})
        assert answer==(Q(3,2),2,(2,)), answer
    cell={(0,0):((0,0),(1,Q(1,2)),(2,10)),(0,1):((0,0),(1,1),(2,8)),
          (1,1):((2,0),),(1,0):((2,0),)}
    answer=audit((2,2),(2,2),cell,{e:2 if e[0]==e[1] else 0 for e in cell})
    assert answer==(Q(3,2),2,(1,)),answer
    cell={(0,0):((0,0),(1,9)),(1,1):((0,0),(1,9)),(0,1):((0,0),(1,1)),
          (1,0):((0,0),(1,1))}
    f,R,_=baseline((1,1),(1,1),cell)
    if f[0,0]==0:
        cell[0,0],cell[0,1]=cell[0,1],cell[0,0]
        cell[1,1],cell[1,0]=cell[1,0],cell[1,1]
    assert audit((1,1),(1,1),cell)==(2,2,(1,1))
    print('shared capacity, arbitrary discount, intermediate cap, two deficient cells passed')

if __name__=='__main__':
    controls()
    rng=Random(395712)
    hits=0
    for case in range(424):
        n=rng.randrange(2,6)
        edges=[(a,b) for a,b in product(range(n),repeat=2) if a!=b]
        rng.shuffle(edges); arcs={}
        for e in edges[:rng.randrange(min(8,len(edges))+1)]:
            c=Q(rng.randrange(8),rng.randrange(1,5))
            arcs[e]=(0,c,c+Q(rng.randrange(8),rng.randrange(1,5)))[:rng.randrange(2,4)]
        z=both(n,arcs,0,n-1); truth=brute(n,arcs,0,n-1)
        assert (None if z is None else z[0])==truth
        hits+=truth is not None
    print('arbitrary directed networks / feasible',424,hits)
    stats={}
    for case in range(418):
        n=rng.randrange(1,4); modes={}; row=[0]*n; col=[0]*n
        for a,b in product(range(n),repeat=2):
            if rng.randrange(6)==0: continue
            bias=rng.randrange(3)
            modes[a,b]=tuple(sorted({(bias+rng.randrange(3),Q(rng.randrange(9),rng.randrange(1,5)))
                               for _ in range(rng.randrange(1,4))}))
            v=rng.randrange(max(c for c,p in modes[a,b])+1); row[a]+=v; col[b]+=v
        if case%21==0: row[0]+=1
        _,radius,pattern=audit(row,col,modes)
        k=(radius,pattern)
        stats[k]=stats.get(k,0)+1
    print('all-cell candidates by radius and winning pattern',418,stats)

