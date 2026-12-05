from fractions import Fraction as Q
from functools import lru_cache
from itertools import combinations, product
from random import Random

from check_bipartite_backbone_closed_ports import runflow
from check_bipartite_backbone_two_unit_attachments import tail_signature
from directed_oracle import direct


def row_graph(data, arcs, amount):
    n = len(data)
    s,z = 2*n,2*n+1
    lowers = [max(0,a-c-x) for (a,b,c,_),x in zip(data,amount)]
    cap = {(s,i):lo for i,lo in enumerate(lowers)}
    cap.update({(n+i,z):b for i,(_,b,_,_) in enumerate(data)})
    cap.update({(i,n+j):c for (i,j),c in arcs.items()})
    value,_ = runflow(2*n+2,cap,s,z)
    return value == sum(lowers)


def mode_optimum(data,arcs,tariffs, *, equivalent=True):
    n = len(data)
    by_mode = []
    for levels in product(*(tariffs.get(i,{0:0}) for i in range(n))):
        mode = [(a,b,c+x,0) for (a,b,c,_),x in zip(data,levels)]
        true = direct(mode,arcs,())
        if equivalent:
            assert row_graph(data,arcs,levels) == true, (data,arcs,levels)
        if true:
            p = sum(tariffs.get(i,{0:0})[x] for i,x in enumerate(levels))
            by_mode.append((p,levels))
    if not by_mode:
        return None,None
    return min(by_mode)


def matching_dp(data, arcs, tariffs):
    # Enumerate the bipartite clone edge loads; eliminate each private price
    # gadget by its independently checked exact two-port matching signature.
    n = len(data)
    outputs = []
    for i,(a,b,free,_) in enumerate(data):
        old = max(0,a-free)
        levels = tariffs.get(i,{0:0})
        upto = min(max(levels),old)
        local = tuple(min(p for x,p in levels.items() if x>=j) for j in range(upto+1))
        costs = tail_signature(local,False)
        nbrs = [(j,c) for (u,j),c in arcs.items() if u==i]
        ways = []
        for support in product(*(range(min(c,old)+1) for _,c in nbrs)):
            bought = old - sum(support)
            if bought in costs:
                ways.append((tuple((j,x) for (j,_),x in zip(nbrs,support) if x),costs[bought],bought))
        outputs.append(ways)

    @lru_cache(None)
    def dp(i, rem):
        if i == n:
            return 0,()
        acc=[]
        for flow,p,bought in outputs[i]:
            new=list(rem)
            for j,x in flow:
                new[j]-=x
            if min(new)<0:
                continue
            downstream, units = dp(i+1,tuple(new))
            if downstream is not None:
                acc.append((p+downstream,(bought,*units)))
        return min(acc) if acc else (None,None)

    p, units = dp(0,tuple(b for _,b,_,_ in data))
    if units is None:
        return p,None
    witness = tuple(min((fee,x) for x,fee in tariffs.get(i,{0:0}).items() if x>=bought)[1]
                    for i,bought in enumerate(units))
    return p,witness


def compare(data,arcs,tariffs,*,run_dp=True):
    original, _ = mode_optimum(data,arcs,tariffs)
    if run_dp:
        p,selected = matching_dp(data,arcs,tariffs)
        assert p == original, (data,arcs,tariffs,original,p)
        if selected:
            clone = [(a,b,c+x,0) for (a,b,c,_),x in zip(data,selected)]
            assert direct(clone,arcs,())
    return original


def full_pair_backward():
    for n in (1,2,3):
        edge = list(combinations(range(n),2))
        for amounts in product(range(3),repeat=len(edge)):
            arcs = {(u,v):c for e,c in zip(edge,amounts) if c
                    for u,v in (e,e[::-1])}
            for ds in product(((0,0),(1,0),(1,1),(2,0),(2,1),(3,1)),repeat=n):
                private=[(r,r,f,2) for r,f in ds]
                price = {i:{0:0,1:Q(i+1,4),2:Q(i+2,4)} for i in range(n)}
                compare(private,arcs,price)

if __name__ == '__main__':
    # Equal margins but directional capacities differ.
    for data,arcs,fees in [
        ([(2,2,0,1),(2,2,2,0)],{(0,1):2,(1,0):1},{0:{0:0,1:1}}),
        ([(2,1,2,0),(1,2,0,1)],{(0,1):1,(1,0):1},{1:{0:0,1:1}})]:
        assert mode_optimum(data,arcs,fees,equivalent=False)[0] == 1
        assert matching_dp(data,arcs,fees)[0] == 0

    # Non-bipartite support, closed infeasible, exact first tier strictly best.
    data=[(2,2,0,2),(2,2,0,0),(2,2,0,1)]
    arcs={(i,j):1 for i in range(3) for j in range(3) if i!=j}
    fees={0:{0:0,1:Q(2,7),2:Q(4,7)},2:{0:0,1:Q(1,3)}}
    assert compare(data,arcs,fees) == 0
    data[0]=(3,3,0,2)
    assert compare(data,arcs,fees) == Q(2,7)

    # Large binary capacities refilled by identical finite original mode flow.
    m=2**222+86
    data=[(2*m+1,2*m+1,0,2),(m,m,0,0),(m,m,0,0)]
    arcs={(i,j):m for i in range(3) for j in range(3) if i!=j}
    fees={0:{0:0,1:Q(2,7),2:Q(4,7)}}
    assert compare(data,arcs,fees,run_dp=False) == Q(2,7)

    full_pair_backward()
    rng=Random(1447)
    counts=[0,0,0]
    for trial in range(375):
        n=rng.randint(3,7)
        arcs={}
        for i,j in combinations(range(n),2):
            if (i<3 and j<3) or rng.randrange(3)==0:
                arcs[i,j]=arcs[j,i]=rng.randint(1,2)
        data=[];fees={}
        for i in range(n):
            r=rng.randrange(4)
            f=rng.randrange(4)
            mx=rng.randrange(3)
            data.append((r,r,f,mx))
            if mx:
                p=Q(rng.randrange(6),rng.randint(1,8))
                fees[i]={0:0,mx:p}
                if mx==2 and rng.randrange(2):
                    fees[i][1]=p*Q(rng.randrange(5),4)
        p=compare(data,arcs,fees)
        counts[0 if p is None else 1 if p==0 else 2] += 1
    print('5,946 exhaustive reciprocal inputs on up to 3 labels')
    print('375 random inputs including an odd cycle:',counts,'infeasible / zero / positive optimum')
    print('222+ bit replay and two asymmetric negative controls')
