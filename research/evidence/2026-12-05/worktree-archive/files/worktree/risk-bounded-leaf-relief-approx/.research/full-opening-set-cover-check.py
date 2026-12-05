from collections import defaultdict, deque
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, product
from math import lcm
from random import Random

Z=Q(0)

@dataclass(frozen=True)
class Model:
    cap: tuple
    hub: tuple
    leaf: tuple
    free: tuple
    fees: tuple

def subsets(n):
    return tuple(frozenset(x for x,bit in enumerate(bits) if bit) for bits in product((0,1),repeat=n))

def maxflow(weights,s,t):
    edges=defaultdict(dict)
    for (u,v),w in weights.items():
        edges[u][v]=w
        edges[v].setdefault(u,Z)
    total=Z
    while True:
        queue=deque([s])
        entered={s:None}
        while t not in entered and queue:
            u=queue.popleft()
            for v,w in edges[u].items():
                if w>0 and v not in entered:
                    entered[v]=u
                    queue.append(v)
        if t not in entered:
            return total
        route=[]
        v=t
        while v!=s:
            u=entered[v]
            route.append((u,v))
            v=u
        delta=min(edges[u][v] for u,v in route)
        for u,v in route:
            edges[u][v]-=delta
            edges[v][u]+=delta
        total+=delta

def clones(m,opened):
    h,n=len(m.hub),len(m.leaf)
    margins=(*m.hub,*m.leaf)
    s,q=(2,0),(3,0)
    weights={(s,(0,i)):r for i,r in enumerate(margins)}
    weights.update({((1,i),q):r for i,r in enumerate(margins)})
    for j in range(h):
        for i in range(n):
            amount=m.cap[j][i]
            weights[(0,j),(1,h+i)]=amount
            weights[(0,h+i),(1,j)]=amount
    for i in range(n):
        weights[(0,h+i),(1,h+i)]=m.leaf[i] if i in opened else m.free[i]
    return maxflow(weights,s,q)==sum(margins)

def lower(m,closed):
    h,n=len(m.hub),len(m.leaf)
    targets=tuple(max(Z,m.leaf[i]-m.free[i]) if i in closed else Z for i in range(n))
    s,q=(2,0),(3,0)
    weights={(s,(0,j)):value for j,value in enumerate(m.hub)}
    weights.update({((0,j),(1,i)):m.cap[j][i] for j in range(h) for i in range(n)})
    weights.update({((1,i),q):t for i,t in enumerate(targets)})
    served=maxflow(weights,s,q)
    return sum(targets)-served

def upper(m):
    h,n=len(m.hub),len(m.leaf)
    s,q=(2,0),(3,0)
    weights={(s,(0,j)):value for j,value in enumerate(m.hub)}
    weights.update({((0,j),(1,i)):m.cap[j][i] for j in range(h) for i in range(n)})
    weights.update({((1,i),q):t for i,t in enumerate(m.leaf)})
    return maxflow(weights,s,q)==sum(m.hub)

def cover_model(h,sets,balanced=False):
    if len(sets)==1:
        sets=(*sets,frozenset())
    n=len(sets)
    B=Q(n+1)
    cap=tuple(tuple(B if j in S else Q(1) for S in sets) for j in range(h))
    r=tuple(map(sum,zip(*cap)))
    H=tuple(sum(row)-B for row in cap)
    if balanced:
        R=max(r)+1
        correction=tuple(R-li for li in r)
        cap=(*cap,correction)
        H=(*H,sum(correction))
        r=(R,)*n
    assert all(x>0 for x in (*H,*r)) and all(x>0 for row in cap for x in row)
    return Model(cap,H,r,(Z,)*n,(Q(1),)*n),sets,B

def explicit(m,sets,chosen,B,h):
    f=[list(row) for row in m.cap]
    for j in range(h):
        i=next(i for i in chosen if j in sets[i])
        f[j][i]-=B
    assert tuple(map(sum,f))==m.hub
    diagonal=tuple(r-sum(f[j][i] for j in range(len(m.hub))) for i,r in enumerate(m.leaf))
    for i,d in enumerate(diagonal):
        assert Z<=d<=m.leaf[i]
        assert i in chosen or d==0
    for j,row in enumerate(f):
        assert all(Z<=v<=m.cap[j][i] for i,v in enumerate(row))
    return tuple(tuple(row) for row in f),diagonal

def setcover_checks(h,sets,balanced):
    m,S,B=cover_model(h,sets,balanced)
    U=frozenset(range(h))
    leaves=frozenset(range(len(S)))
    k_values={}
    true_k=None
    checks=witness=0
    assert upper(m)
    for A in subsets(len(S)):
        union=frozenset().union(*(S[i] for i in A))
        deprived=len(U-union)
        target=(B-len(A))*deprived
        assert lower(m,leaves-A)==target
        assert clones(m,A)==(not deprived),(m,S,A)
        k_values[len(A)]=max(k_values.get(len(A),0),len(union))
        if not deprived:
            explicit(m,S,A,B,h)
            true_k=len(A) if true_k is None else min(true_k,len(A))
            witness+=1
        checks+=1
    return m,true_k,k_values,checks,witness

def qr(*x):
    return tuple(map(Q,x))

def seeded(r):
    h=r.randrange(1,5)
    n=r.randrange(1,6)
    cap=tuple(tuple(Q(r.randrange(1,7),r.choice((1,2,3,5))) for _ in range(n)) for _ in range(h))
    H=tuple(Q(r.randrange(1,9),r.choice((1,2,3))) for _ in range(h))
    R=tuple(Q(r.randrange(1,8),r.choice((1,2,3))) for _ in range(n))
    free=tuple(z*r.choice(qr(0,0,'1/2',1)) for z in R)
    fees=tuple(r.choice(qr(0,'1/7','3/5',1,2,3)) for _ in range(n))
    return Model(cap,H,R,free,fees)

def greedy_audit(m,eligible):
    n=len(m.leaf)
    full=frozenset(range(n))
    opening_sets=[A for A in subsets(n) if A<=eligible]
    d={A:lower(m,full-A) for A in opening_sets}
    D={A:lower(m,A) for A in subsets(n)}
    for A in D:
        for B in D:
            assert D[A]+D[B]<=D[A|B]+D[A&B]
    possible=upper(m)
    valid=[a for a in opening_sets if clones(m,a)]
    assert all((A in valid)==(possible and d[A]==0) for A in opening_sets)
    if not valid:
        assert not possible or d[eligible] != 0
        return False,False
    opt=min(sum(m.fees[i] for i in A) for A in valid)
    A=frozenset(i for i in eligible if not m.fees[i])
    start=d[A]
    sampled=[]
    while d[A]:
        prev=d[A]
        # Inverse slope first, then stable tie by original index.
        goods=[j for j in eligible-A if d[A|{j}]<prev]
        j=min(goods,key=lambda i:(m.fees[i]/(prev-d[A|{i}]),i))
        B=A|{j}
        assert m.fees[j]*prev<=opt*(prev-d[B])
        sampled.append(j)
        A=B
    actual=sum(m.fees[i] for i in A)
    assert clones(m,A) and actual>=opt
    if start:
        den=lcm(*(x.denominator for x in d.values()))
        scaled=int(den*start)
        harmonic=sum(Q(1,j) for j in range(1,scaled+1))
        assert actual<=opt*harmonic
    else:
        assert actual==opt==0
    return True,actual>opt

if __name__=='__main__':
    h=3
    S=tuple(map(frozenset,((0,1),(1,2),(0,))))
    for balanced in (False,True):
        M,opt,coverage,checks,count=setcover_checks(h,S,balanced)
        print('hand',balanced,M,'opt',opt,'coverage profile',coverage)
        assert opt==2 and coverage=={0:0,1:2,2:3,3:3}
    families=opening_count=feasible_count=0
    for cols in product(range(8),repeat=3):
        S=tuple(frozenset(j for j in range(3) if col>>j&1) for col in cols)
        if frozenset().union(*S)!=frozenset(range(3)):
            continue
        families+=1
        control=None
        for balanced in (False,True):
            M,opt,coverage,checks,count=setcover_checks(3,S,balanced)
            if control is None:
                control=opt,coverage
            else:
                assert control==(opt,coverage)
            opening_count+=checks
            feasible_count+=count
    rng=Random(254016)
    extras=0
    for seed in range(120):
        h=rng.randrange(1,5)
        n=rng.randrange(1,6)
        S=[set(j for j in range(h) if rng.random()<.35) for _ in range(n)]
        for j in range(h):
            if not any(j in r for r in S):
                S[rng.randrange(n)].add(j)
        for balanced in (False,True):
            M,opt,coverage,checks,count=setcover_checks(h,tuple(map(frozenset,S)),balanced)
            opening_count+=checks
            feasible_count+=count
        extras+=1
    print('set cover matrices',families,'seeded',extras,'opening modes',opening_count,'constructive witnesses',feasible_count)
    feasible_zero = Model((qr(1),), qr(1), qr(1), qr(0), qr(1))
    infeasible_zero = Model((qr(1),), qr(2), qr(1), qr(0), qr(1))
    for fixture in (feasible_zero, infeasible_zero):
        assert lower(fixture, frozenset({0})) == 0
    assert greedy_audit(feasible_zero, frozenset({0})) == (True, False)
    assert greedy_audit(infeasible_zero, frozenset({0})) == (False, False)
    print('zero deficit with feasible and infeasible hub margins checked')
    feasible=greedy_strict=0
    for rep in range(160):
        M=seeded(rng)
        eligible=frozenset(i for i in range(len(M.leaf)) if rng.random()<.82)
        yes,strict=greedy_audit(M,eligible)
        feasible+=yes
        greedy_strict+=strict
    print('rational arbitrary-profile submodularity + weighted greedy',160,feasible,greedy_strict)

