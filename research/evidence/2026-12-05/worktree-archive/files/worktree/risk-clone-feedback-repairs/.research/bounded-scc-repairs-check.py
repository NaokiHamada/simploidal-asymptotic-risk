from fractions import Fraction as Q
from functools import lru_cache
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path

common=run_path(str(Path(__file__).with_name('single-deviation-check.py')))
baseline,direct_opt,verify,fee_at=(common[k] for k in ('baseline','direct_opt','verify','fee_at'))

def components(n,edges):
    reachable=[{v} for v in range(n)]
    for a,b in edges: reachable[a].add(b)
    for v in range(n):
        for u in range(n):
            if v in reachable[u]: reachable[u]|=reachable[v]
    remaining=set(range(n)); blocks=[]
    while remaining:
        v=min(remaining)
        group=tuple(sorted(u for u in remaining if u in reachable[v] and v in reachable[u]))
        blocks.append(group); remaining-=set(group)
    which={v:j for j,b in enumerate(blocks) for v in b}
    successors=[set() for _ in blocks]
    for a,b in edges:
        if which[a]!=which[b]: successors[which[a]].add(which[b])
    ordered=[]; pending=set(range(len(blocks)))
    while pending:
        lowest=min(i for i in pending if not any(i in successors[j] for j in pending))
        ordered.append(blocks[lowest]); pending.remove(lowest)
    return ordered,{v:i for i,b in enumerate(ordered) for v in b}

def tokens(n,arcs,s,t,k):
    if k==0: return 0,{}
    sk,tk=n,n+1
    graph=arcs|{(sk,s):(0,)*(k+1),(t,tk):(0,)*(k+1)}
    groups,idx=components(n+2,graph)
    inner=[[] for _ in groups]; outer=[[] for _ in groups]
    for e,menu in graph.items():
        a,b=e
        (inner if idx[a]==idx[b] else outer)[idx[a]].append((e,menu[:k+1]))
    @lru_cache(None)
    def walk(state):
        if all(v==tk for v in state): return 0,{}
        at=min(idx[v] for v in state if v!=tk)
        members=groups[at]
        staying=[v for v in state if idx[v]!=at]
        now=[v for v in state if idx[v]==at]
        best=None
        for out_indices in product(range(len(outer[at])),repeat=len(now)):
            frequency={j:out_indices.count(j) for j in set(out_indices)}
            if any(x>=len(outer[at][j][1]) for j,x in frequency.items()): continue
            tally={v:now.count(v) for v in members}
            cost=0; paths={}; future=staying.copy()
            for j,x in frequency.items():
                (u,v),menu=outer[at][j]
                tally[u]-=x; cost+=menu[x]; paths[u,v]=x; future+=[v]*x
            possible=walk(tuple(sorted(future)))
            if possible is None: continue
            for values in product(*(range(len(menu)) for e,menu in inner[at])):
                bal=tally.copy(); fee=cost; assigned=paths.copy()
                for ((u,v),menu),x in zip(inner[at],values):
                    bal[u]-=x; bal[v]+=x; fee+=menu[x]
                    if x: assigned[u,v]=x
                if any(bal.values()): continue
                total=fee+possible[0]
                if best is None or total<best[0]:
                    assert not (assigned.keys() & possible[1].keys())
                    best=total,assigned|possible[1]
        return best
    result=walk((sk,)*k)
    if result is not None:
        fee,flows=result
        owned={e:x for e,x in flows.items() if e in arcs}
        assert fee==sum(arcs[e][x] for e,x in owned.items())
        balance=[0]*n
        for (a,b),z in owned.items(): balance[a]+=z; balance[b]-=z
        assert all(x==(k if v==s else -k if v==t else 0) for v,x in enumerate(balance))
        return fee,owned
    return None

def brute(n,arcs,s,t,k):
    answer=None
    for q in product(*(range(len(xs)) for xs in arcs.values())):
        b=[0]*n
        for (a,v),z in zip(arcs,q): b[a]+=z; b[v]-=z
        if all(x==(k if v==s else -k if v==t else 0) for v,x in enumerate(b)):
            c=sum(xs[z] for xs,z in zip(arcs.values(),q))
            answer=c if answer is None else min(answer,c)
    return answer

def exposure(row,col,modes,known=None):
    zero={e:0 for e,ls in modes.items() if not any(c for c,p in ls)}
    charge=sum(fee_at(modes[e],0) for e in zero)
    modes={e:ls for e,ls in modes.items() if e not in zero}
    F,S,minima=baseline(row,col,modes)
    if F is None or S>4: return None,S,None,None,None
    if known is not None:
        assert verify(row,col,modes,known) is not None
        assert sum(max(0,known[e]-minima[e]) for e in modes)==S
        F=known
    n=len(row); s,t=2*n,2*n+1
    exposed={e for e in modes if F[e]>minima[e]}
    shape=set()
    for (u,v),ls in modes.items():
        e=u,v
        if e not in exposed:
            if fee_at(ls,F[e]+1) is not None: shape.add((u,n+v))
            if F[e]: shape.add((n+v,u))
    groups,_=components(2*n,shape)
    q=max(map(len,groups))
    best=verify(row,col,modes,F)+charge
    pins_best=(); arc_best={}
    choices=[range(max(0,F[e]-S),min(max(c for c,p in modes[e]),F[e]+S)+1) for e in sorted(exposed)]
    for picked in product(*choices):
        pin=dict(zip(sorted(exposed),picked))
        rho=[0]*(2*n); initial=charge
        for (u,v),w in pin.items():
            e=u,v; diff=w-F[e]
            rho[u]-=diff; rho[n+v]+=diff
            initial+=fee_at(modes[e],w)
        k=sum(max(0,z) for z in rho)
        assert k<=S*S
        w=F|pin
        if not k:
            assert verify(row,col,modes,w)+charge==initial+sum(fee_at(ls,F[e]) for e,ls in modes.items() if e not in exposed)
            cost=verify(row,col,modes,w)+charge
            if cost<best:
                best=cost; pins_best=tuple(pin[e]-F[e] for e in sorted(exposed)); arc_best={}
            continue
        arcs={}
        for (u,v),ls in modes.items():
            e=u,v
            if e in pin: continue
            price=fee_at(ls,F[e])
            initial+=price
            vals=tuple(p-price for j in range(1,k+1) if (p:=fee_at(ls,F[e]+j)) is not None)
            if vals: arcs[u,n+v]=(0,*vals)
            if F[e]>0: arcs[n+v,u]=(0,)*(min(k,F[e])+1)
        assert set(arcs)==shape
        for v,z in enumerate(rho):
            if z>0: arcs[s,v]=(0,)*(z+1)
            if z<0: arcs[v,t]=(0,)*(-z+1)
        got=tokens(2*n+2,arcs,s,t,k)
        if got is None: continue
        extra,loads=got
        for u,v in modes:
            e=u,v
            if e not in pin: w[e]+=loads.get((u,n+v),0)-loads.get((n+v,u),0)
        actual=verify(row,col,modes,w)+charge
        assert actual<=initial+extra
        if actual<best:
            best=actual; pins_best=tuple(pin[e]-F[e] for e in sorted(exposed)); arc_best=loads
    return best,S,q,pins_best,arc_best

def audit(row,col,modes,known=None):
    cost,S,q,pins,arc=exposure(row,col,modes,known)
    if S is None or S<=4:
        assert cost==direct_opt(row,col,modes),(row,col,modes,cost,S,q,pins)
    return cost,S,q,pins,arc

def controls():
    modes={(0,0):((0,0),(3,10)),(0,1):((0,0),(3,1)),(1,0):((3,0),),(1,1):((6,0),)}
    F={(0,0):3,(0,1):0,(1,0):0,(1,1):3}
    cost,S,q,p,flow=audit((3,3),(3,3),modes,F)
    assert (cost,S,q,p)==(1,3,2,(-3,)) and flow[3,1]==3
    modes[1,1]=((3,0),)
    assert audit((3,3),(3,3),modes,F)[:4]==(1,3,1,(-3,))
    modes={(0,0):((0,0),(3,8)),(0,1):((0,0),(3,2)),(1,0):((3,0),),(1,1):((3,0),)}
    F={(0,0):1,(0,1):2,(1,0):2,(1,1):1}
    assert audit((3,3),(3,3),modes,F)[:4]==(2,3,3,(-1,1))
    print('required internal 2-SCC reverse flow, DAG control, and signed mixed pins passed')

if __name__=='__main__':
    controls()
    rng=Random(61783)
    network=[0,0,0,0]
    for case in range(260):
        n=rng.randrange(2,6); k=rng.randrange(1,5)
        edges=[(a,b) for a,b in product(range(n),repeat=2) if a!=b]
        rng.shuffle(edges); arcs={}
        for e in edges[:rng.randrange(min(8,len(edges))+1)]:
            menu=[0]
            for _ in range(rng.randrange(1,k+1)):
                menu.append(menu[-1]+Q(rng.randrange(8),rng.randrange(1,5)))
            arcs[e]=tuple(menu)
        got=tokens(n,arcs,0,n-1,k)
        expected=brute(n,arcs,0,n-1,k)
        assert (None if got is None else got[0])==expected
        network[0]+=1
        network[1]+=got is not None
        network[2]+=got is not None and k>=3
        network[3]=max(network[3],max(map(len,components(n,arcs)[0])))
    print('directed nonlinear networks / feasible / feasible value at least 3 / largest SCC',network)
    transport=[0,0,0,0]
    for case in range(210):
        n=rng.randrange(1,4); modes={}; row=[0]*n; col=[0]*n
        for a,b in product(range(n),repeat=2):
            if rng.randrange(6)==0: continue
            base=rng.randrange(4)
            ls=tuple(sorted({(base+rng.randrange(3),Q(rng.randrange(7),rng.randrange(1,5)))
                               for _ in range(rng.randrange(1,4))}))
            modes[a,b]=ls
            z=rng.randrange(max(c for c,p in ls)+1)
            row[a]+=z; col[b]+=z
        if case%19==0: row[0]+=1
        result,S,q,pins,flows=audit(row,col,modes)
        transport[0]+=1
        transport[1]+=S is None or S<=4
        transport[2]+=S is not None and 3<=S<=4
        transport[3]+=pins is not None and bool(pins)
    print('clone cases / checked / excess 3 or 4 / nonbaseline optimum',transport)

