from fractions import Fraction as Q
from heapq import heappop,heappush
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path

oracle=run_path(str(Path(__file__).with_name('clone-deviation-check.py')))
clone_min_cost=oracle['clone_min_cost']

def baseline(row,col,modes):
    maxcaps={e:max(c for c,_ in pairs) for e,pairs in modes.items()}
    mincaps={e:min(c for c,_ in pairs) for e,pairs in modes.items()}
    w=clone_min_cost(row,col,maxcaps,mincaps)
    excess=None if w is None else sum(max(0,w[e]-c) for e,c in mincaps.items())
    return w,excess,mincaps

def fee_at(pairs,x):
    found=[p for c,p in pairs if c>=x]
    return min(found) if found else None

def verify(row,col,modes,values):
    cost=0
    for e,pairs in modes.items():
        assert values[e]>=0
        p=fee_at(pairs,values[e])
        assert p is not None
        cost+=p
    for v,(r,c) in enumerate(zip(row,col)):
        assert sum(x for (a,b),x in values.items() if a==v)==r
        assert sum(x for (a,b),x in values.items() if b==v)==c
    return cost

def direct_opt(row,col,modes):
    minimum=None
    for selected in product(*modes.values()):
        c={e:cap for e,(cap,_) in zip(modes,selected)}
        p=sum(fee for _,fee in selected)
        if (minimum is None or p<minimum) and clone_min_cost(row,col,c,{}) is not None:
            minimum=p
    return minimum

def solve_active(row,col,modes):
    F0,radius,mins=baseline(row,col,modes)
    if F0 is None:
        return None,None,'infeasible'
    baseline_price=verify(row,col,modes,F0)
    if radius==0:
        return baseline_price,0,'baseline'
    if radius>1:
        return None,radius,'outside radius'
    a,=tuple(e for e in modes if F0[e]>mins[e])
    assert F0[a]==mins[a]+1
    n=len(row)
    start,end=a[0],a[1]+n
    dig=[[] for i in range(2*n)]
    others=0
    for (u,v),pairs in modes.items():
        e=u,v
        if e==a:
            continue
        old=fee_at(pairs,F0[e])
        assert old==min(p for _,p in pairs)
        others+=old
        after=fee_at(pairs,F0[e]+1)
        if after is not None:
            assert after>=old
            dig[u].append((n+v,after-old,e,1))
        if F0[e]:
            dig[n+v].append((u,0,e,-1))
    d={start:0}
    pred={}
    heap=[(0,start)]
    while heap:
        distance,v=heappop(heap)
        if v==end:
            break
        if distance!=d[v]:
            continue
        for u,p,e,sign in dig[v]:
            val=distance+p
            if u not in d or val<d[u]:
                d[u]=val
                pred[u]=(v,e,sign)
                heappush(heap,(val,u))
    if end not in d:
        return baseline_price,1,'no path'
    capfee=min(p for c,p in modes[a] if c==mins[a])
    cost=others+capfee+d[end]
    w=F0.copy()
    w[a]-=1
    v=end
    while v!=start:
        v,e,sign=pred[v]
        w[e]+=sign
    # The actual chosen cap at the distinguished cell is exactly the minimum one.
    assert verify(row,col,modes,w)-fee_at(modes[a],w[a])+capfee==cost
    if cost<baseline_price:
        return cost,1,'replacement'
    return baseline_price,1,'kept better baseline'

def single(row,col,modes):
    fixed={e for e,levels in modes.items() if not any(cap for cap,fee in levels)}
    total=sum(fee_at(modes[e],0) for e in fixed)
    price,radius,status=solve_active(row,col,{e:levels for e,levels in modes.items() if e not in fixed})
    return (None if price is None else price+total),radius,status


def check(row,col,modes):
    exact=direct_opt(row,col,modes)
    price,radius,status=single(row,col,modes)
    if radius is None or radius<=1:
        assert price==exact
    return price,radius,status

def controls():
    n=2
    row=(1,1)
    col=(1,1)
    modes={(0,0):((0,0),(1,1)),(0,1):((0,0),(1,1)),
           (1,0):((1,0),),(1,1):((1,0),)}
    base,radius,mins=baseline(row,col,modes)
    distinguished,=(e for e in base if base[e]>mins[e])
    competitor=(0,1-distinguished[1])
    modes[distinguished]=((0,Q(5,7)),(1,Q(8,3)))
    modes[competitor]=((0,0),(1,Q(2,5)))
    assert check(row,col,modes)==(Q(39,35),1,'replacement')
    prepaid=modes|{(2,0):((0,Q(7,3)),),(2,2):((0,Q(2,9)),)}
    assert check((*row,0),(*col,0),prepaid)==(Q(39,35)+Q(7,3)+Q(2,9),1,'replacement')
    assert check((1,),(1,),{(0,0):((0,2),(1,9))})==(9,1,'no path')
    H=2**160
    assert check((H,),(H,),{(0,0):((H-1,0),(H,Q(9,7)))})==(Q(9,7),1,'no path')
    # The smallest cap can have a higher fee than a baseline-compatible cap.
    modes[distinguished]=((0,2),(1,Q(1,9)))
    assert check(row,col,modes)==(Q(1,9),1,'kept better baseline')
    print('positive minimum-cap fee, priced replacement arc, unavailable path, and 160-bit controls passed')

if __name__=='__main__':
    controls()
    rng=Random(2859466)
    stats={}
    for case in range(288):
        n=rng.randrange(1,4)
        modes={}
        row=[0]*n
        col=[0]*n
        for a,b in product(range(n),repeat=2):
            if rng.randrange(5)==0:
                continue
            base=rng.randrange(3)
            choices=set((base+rng.randrange(2),Q(rng.randrange(8),rng.randrange(1,6))) for _ in range(rng.randrange(1,4)))
            modes[a,b]=tuple(sorted(choices))
            x=rng.randrange(max(c for c,_ in choices)+1)
            row[a]+=x
            col[b]+=x
        if case%16==0:
            row[0]+=1
        price,radius,status=check(row,col,modes)
        stats[status]=stats.get(status,0)+1
    print('exhaustive mode comparisons in random all-cell lists',stats)

