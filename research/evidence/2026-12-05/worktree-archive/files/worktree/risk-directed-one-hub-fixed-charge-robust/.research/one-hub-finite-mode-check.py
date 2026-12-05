from collections import defaultdict, deque
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

def flow(cap,s,t):
    rows=defaultdict(dict)
    for (u,v),c in cap.items():
        rows[u][v]=c
        rows[v].setdefault(u,Z)
    total=Z
    while True:
        queue=deque([s])
        previous={s:None}
        while t not in previous and queue:
            u=queue.popleft()
            for v,c in rows[u].items():
                if c>0 and v not in previous:
                    previous[v]=u
                    queue.append(v)
        if t not in previous:
            return total,rows
        route=[]
        v=t
        while v!=s:
            u=previous[v]
            route.append((u,v))
            v=u
        shift=min(rows[u][v] for u,v in route)
        total+=shift
        for u,v in route:
            rows[u][v]-=shift
            rows[v][u]+=shift


def masks(values):
    for bits in product((False,True),repeat=len(values)):
        yield frozenset(x for x,take in zip(values,bits) if take)


def intersect(left,right):
    if left is None or right is None:
        return None
    a,b=max(left[0],right[0]),min(left[1],right[1])
    return (a,b) if a<=b else None


def minkowski(left,right):
    if left is None or right is None:
        return None
    return left[0]+right[0],left[1]+right[1]

Z=Q(0)
EMPTY=(Z,Z)

@dataclass
class Case:
    row: tuple
    col: tuple
    arcs: tuple
    c: dict
    b: dict
    p: dict

def diagonal(case,v,opened):
    return case.c.get(v,Z)+(case.b.get(v,Z) if v in opened else Z)

def transport(case,sites,opened,hub=None,synthetic=None):
    nodes=set(sites)
    row={v:case.row[v] for v in sites}
    col={v:case.col[v] for v in sites}
    if hub is not None:
        row[0],col[0]=hub
    if sum(row.values())!=sum(col.values()):
        return None
    caps={(u,v):min(row[u],col[v]) if c is None else min(row[u],col[v],c)
          for u,v,c in case.arcs if u in nodes and v in nodes}
    for v in sites:
        allowed=(synthetic or Z) if v==0 and hub is not None else diagonal(case,v,opened)
        caps[v,v]=min(row[v],col[v],allowed)
    source,sink=(2,0),(3,0)
    network={((0,u),(1,v)):c for (u,v),c in caps.items()}
    network.update({(source,(0,v)):x for v,x in row.items()})
    network.update({((1,v),sink):x for v,x in col.items()})
    value,res=flow(network,source,sink)
    if value!=sum(row.values()):
        return None
    return caps,{(u,v):c-res[0,u][1,v] for (u,v),c in caps.items()}

def components(case):
    adj=defaultdict(set)
    for u,v,c in case.arcs:
        if u and v:
            adj[u].add(v)
            adj[v].add(u)
    unseen=set(range(1,len(case.row)))
    result=[]
    while unseen:
        seed=min(unseen)
        unseen.remove(seed)
        comp=[seed]
        for v in comp:
            for to in sorted(adj[v]&unseen):
                unseen.remove(to)
                comp.append(to)
        result.append(tuple(sorted(comp)))
    return result

def imbalance(case,comp):
    return sum((case.row[v]-case.col[v] for v in comp),Z)

def interval(case,comp,opened):
    d=imbalance(case,comp)
    upper=min(case.row[0],case.col[0]-d)
    lower=max(Z,-d)
    if lower>upper:
        return None
    dcap=upper-lower
    result=transport(case,(0,*comp),opened,(upper,upper+d),dcap)
    if result is None:
        return None
    caps,flows=result
    base=flows[0,0]
    network={}
    for (u,v),c in caps.items():
        if u or v:
            sent=flows[u,v]
            network[(0,u),(1,v)]=c-sent
            network[(1,v),(0,u)]=sent
    increase=min(dcap-base,flow(network,(1,0),(0,0))[0])
    decrease=min(base,flow(network,(0,0),(1,0))[0])
    return upper-base-increase,upper-base+decrease

def cut_interval(case,comp,opened):
    nodes=(0,*comp)
    sites=set(nodes)
    d=imbalance(case,comp)
    lo,hi=max(Z,-d),min(case.row[0],case.col[0]-d)
    if lo>hi:
        return None
    caps={(u,v):min(case.row[u],case.col[v]) if c is None else min(case.row[u],case.col[v],c)
          for u,v,c in case.arcs if u in sites and v in sites}
    caps.update({(v,v):diagonal(case,v,opened) for v in comp})
    parts=tuple(masks(nodes))
    for I in parts:
        for J in parts:
            lhs=sum((case.row[v] for v in I if v),Z)-sum((case.col[v] for v in J if v),Z)-int(0 in J)*d
            cap=sum((c for (u,v),c in caps.items() if u in I and v not in J),Z)-lhs
            coeff=int(0 in I)-int(0 in J)
            if coeff==0 and cap<0:
                return None
            if coeff<0:
                lo=max(lo,-cap)
            if coeff>0:
                hi=min(hi,cap)
            if lo>hi:
                return None
    return lo,hi

def union(intervals):
    merged=[]
    for lo,hi in sorted(e for e in intervals if e is not None):
        if merged and lo<=merged[-1][1]:
            merged[-1]=(merged[-1][0],max(hi,merged[-1][1]))
        else:
            merged.append((lo,hi))
    return tuple(merged)

def hull(intervals):
    ends=union(intervals)
    assert len(ends)<=1,ends
    return ends[0] if ends else None

def true_opt(case):
    free={v for v in case.b if not case.p[v]}
    candidates=[]
    for paid in masks([v for v in case.b if case.p[v]]):
        if transport(case,range(len(case.row)),paid|free) is not None:
            candidates.append(sum((case.p[v] for v in paid),Z))
    return min(candidates,default=None)

def verify(case,opens,f):
    assert all(x>=0 for x in f.values())
    for u,v,c in case.arcs:
        assert (u,v) in f and (c is None or f[u,v]<=c)
    for i,(a,b) in enumerate(zip(case.row,case.col)):
        assert sum(x for (u,v),x in f.items() if u==i)==a
        assert sum(x for (u,v),x in f.items() if v==i)==b
        assert f[i,i]<=diagonal(case,i,opens)

counts=defaultdict(int)
class Model:
    def __init__(self,case):
        self.case=case
        self.paid={v for v in case.b if case.p[v]}
        self.free={v for v in case.b if not case.p[v]}
        self.groups=components(case)
        self.options=[]
        self.exceptions=[]
        for j,group in enumerate(self.groups):
            modes=[]
            for S in masks(sorted(self.paid.intersection(group))):
                extent=interval(case,group,S|self.free)
                if len(group)<=4:
                    assert extent==cut_interval(case,group,S|self.free),(case,group,S,extent)
                    counts['cut_endpoint_checks']+=1
                if extent is not None:
                    d=imbalance(case,group)
                    for x in (*extent,sum(extent)/2):
                        assert transport(case,(0,*group),S|self.free,(x,x+d)) is not None
                    modes.append((sum((case.p[v] for v in S),Z),S,extent))
            self.options.append(modes)
            costs={c for c,_,_ in modes}
            if any(len(union(v for b,_,v in modes if b<=c))>1 for c in costs):
                self.exceptions.append(j)
        counts['regular_groups']+=len(self.groups)-len(self.exceptions)
        counts['exceptional_groups']+=len(self.exceptions)

    def solution(self,scale,budget,fee_cut,t):
        case=self.case
        if sum(case.row)!=sum(case.col):
            return None
        if len(self.exceptions)>t:
            raise ValueError('exception limit')
        eligible=[[(scale(c),S,i) for c,S,i in modes if c<=fee_cut] for modes in self.options]
        h=[(0,frozenset())]
        if 0 in self.paid and case.p[0]<=fee_cut:
            h.append((scale(case.p[0]),frozenset({0})))
        best=None
        for select in product(*(eligible[i] for i in self.exceptions)):
            choices=dict(zip(self.exceptions,select))
            modes=[(choices[i],) if i in choices else block for i,block in enumerate(eligible)]
            local=[[hull(i for c,_,i in block if c<=k) for k in range(budget+1)] for block in modes]
            prefix=[[EMPTY]*(budget+1)]
            for table in local:
                prefix.append([hull(minkowski(prefix[-1][k-b],table[b]) for b in range(k+1)) for k in range(budget+1)])
            for k in range(budget+1):
                if best is not None and k>best[0]:
                    break
                for hfee,hmode in h:
                    if hfee>k:
                        continue
                    lower=max(Z,case.row[0]-diagonal(case,0,hmode|self.free))
                    hit=intersect((lower,case.row[0]),prefix[-1][k-hfee])
                    if hit is None:
                        continue
                    w=self.witness(k-hfee,hit[0],hmode,modes,local,prefix)
                    cost=sum((case.p[v] for v in w[0]),Z)
                    result=(k,cost,w)
                    if best is None or result[:2]<best[:2]:
                        best=result
        return best

    def witness(self,k,z,hub_mode,modes,local,prefix):
        case=self.case
        opens=set(hub_mode|self.free)
        f={(0,0):case.row[0]-z}
        for i in reversed(range(len(self.groups))):
            b=next(b for b in range(k+1) if intersect(minkowski(prefix[i][k-b],local[i][b]),(z,z)))
            x=max(local[i][b][0],z-prefix[i][k-b][1])
            S=next(S for cost,S,ext in modes[i] if cost<=b and ext[0]<=x<=ext[1])
            opens.update(S)
            delta=imbalance(case,self.groups[i])
            local_flow=transport(case,(0,*self.groups[i]),S|self.free,(x,x+delta))
            assert local_flow is not None
            f.update({a:v for a,v in local_flow[1].items() if a!=(0,0)})
            k-=b
            z-=x
        assert z==0
        verify(case,opens,f)
        return frozenset(opens),f

    def exact_scaled_integer(self,t):
        assert all(v.denominator==1 for v in self.case.p.values())
        cap=sum(self.case.p.values())
        sol=self.solution(int,int(cap),cap,t)
        return None if sol is None else sol[1]

    def approx(self,eps,t):
        case=self.case
        if transport(case,range(len(case.row)),self.paid|self.free) is None:
            return None
        if transport(case,range(len(case.row)),self.free) is not None:
            sol=self.solution(lambda x:0,0,Z,t)
            assert sol is not None and sol[1]==0
            return Z
        M=next(fee for fee in sorted({case.p[v] for v in self.paid}) if transport(
            case,range(len(case.row)),self.free|{v for v in self.paid if case.p[v]<=fee}) is not None)
        n=len(case.row)
        U=M
        answers=[]
        while True:
            delta=eps*U/(2*n)
            sol=self.solution(lambda x:x//delta,(2*n)//eps,U,t)
            if sol is not None:
                answers.append(sol[1])
            if U==n*M:
                break
            U=min(2*U,n*M)
        assert answers
        return min(answers)

def qr(*x):
    return tuple(map(Q,x))

def counterexample():
    # r,a,b,c,u,f,g,d. The last rigid piece occupies one hub unit.
    r=qr(2,2,2,2,2,1,1,1)
    arcs=tuple((u,v,None) for u,v in ((0,1),(1,4),(4,3),(3,0),(0,3),(2,3),(3,2),(5,4),(4,5),(6,4),(4,6),(0,7),(7,0)))
    return Case(r,r,arcs,{3:Q(2),4:Q(2)},{1:Q(2),2:Q(2),5:Q(1),6:Q(1)},
                {1:Q(8),2:Q(8),5:Q('18/5'),6:Q('23/5')})

def exceptional(weights,goal):
    r=[Q(goal)]
    arcs=[]
    eligible={}
    free={}
    price={}
    for w in map(Q,weights):
        a,b,c,d=range(len(r),len(r)+4)
        r.extend([w]*4)
        arcs.extend((u,v,None) for u,v in ((0,a),(a,c),(c,d),(d,0),(b,c),(c,b)))
        eligible.update({a:w,b:w})
        free.update({c:w,d:w})
        price.update({a:Q(1),b:Q(1)})
    return Case(tuple(r),tuple(r),tuple(arcs),free,eligible,price)

def hand():
    g=counterexample()
    assert true_opt(g)==16
    mod=Model(g)
    assert not mod.exceptions
    modes=mod.options[0]
    assert union(I for c,S,I in modes if c<16)==((Z,Z),)
    assert union(I for c,S,I in modes if c<=16)==((Z,Q(2)),)
    assert union(I for c,S,I in modes if sum(g.p[v]//1 for v in S)<=15)==((Z,Z),(Q(2),Q(2)))
    assert union(I for c,S,I in modes if c//1<=15)==((Z,Z),)
    assert mod.solution(lambda x:x//1,15,Q(32),0) is None
    assert mod.solution(lambda x:x//1,16,Q(32),0)[1]==16
    assert all(transport(g,range(8),S) is None for S in masks([1,2,5,6]) if sum(g.p[v]//1 for v in S)<=15)
    assert mod.approx(Q('1/2'),0)==16
    print('four-site counterexample',modes,flush=True)
    problem=exceptional((2,2),3)
    model=Model(problem)
    assert model.exceptions==[0,1] and true_opt(problem)==model.exact_scaled_integer(2)==3
    assert model.approx(Q('1/3'),2)==3
    try:
        model.exact_scaled_integer(1)
    except ValueError:
        pass
    else:
        raise AssertionError('exception limit')
    print('two exceptional disconnected prefixes',model.options,flush=True)
    q=Case(qr(1,2),qr(2,1),((0,1,None),(1,0,None)),{},{},{})
    model=Model(q)
    assert model.options==[[(Z,frozenset(),(Q(1),Q(1)))]] and model.approx(Q('1/2'),0)==0
    q=Case(qr(4,2,1,1),qr(4,1,2,1),((0,1,1),(1,0,None),(0,2,None),(2,0,1)),
           {},{0:Q(1),3:Q(1)},{0:Q('1/13'),3:Q('1/71')})
    model=Model(q)
    assert model.approx(Q('1/2'),0)==true_opt(q)==Q('1/71')+Q('1/13')
    print('unequal clone margins',model.options,'off-hub paid 1/71 and hub 1/13',flush=True)
    q=Case(qr(4,2,1,1),qr(4,1,2,1),((0,1,1),(1,0,None),(0,2,None),(2,0,Q('1/2'))),
           {},{0:Q(1),3:Q(1)},{0:Q('1/13'),3:Q('1/71')})
    assert Model(q).approx(Q('1/2'),0) is None and true_opt(q) is None
    print('finite cap infeasibility exact',flush=True)

def seeded(rng,index):
    n=rng.randrange(2,8)
    a=[Z]*n
    b=[Z]*n
    adj=[rng.randrange(3) for _ in range(n)]
    arcs=[]
    for u,v in product(range(n),repeat=2):
        if u==v or (u and v and adj[u]!=adj[v]) or rng.random()>.55:
            continue
        x=Q(rng.randrange(3),rng.choice((1,2,3)))
        a[u]+=x
        b[v]+=x
        arcs.append((u,v,None if rng.random()<.6 else x+Q(rng.randrange(3),3)))
    c={}
    offer={}
    price={}
    for v in range(n):
        x=Q(rng.randrange(3),rng.choice((1,2,3)))
        a[v]+=x
        b[v]+=x
        if rng.random()<.6:
            free=rng.choice((Z,x/2,x))
        else:
            free=Z
        c[v]=free
        if x>free and (index%4!=0 or rng.random()<.7):
            offer[v]=x-free
            price[v]=Q(rng.randrange(1,8)) if index%2 else rng.choice(qr(0,'1/73','3/5',1,'7/4',3))
    return Case(tuple(a),tuple(b),tuple(arcs),c,offer,price)

if __name__=='__main__':
    hand()
    rng=Random(236501)
    ncases=120
    for index in range(ncases):
        q=seeded(rng,index)
        oracle=true_opt(q)
        model=Model(q)
        t=len(model.exceptions)
        if index%2:
            got=model.exact_scaled_integer(t)
            assert got==oracle,(q,got,oracle)
            counts['exact_integer']+=1
        else:
            for eps in (Q('1/3'),Q(1)):
                got=model.approx(eps,t)
                assert (got is None)==(oracle is None)
                if oracle is not None:
                    assert oracle<=got<=(1+eps)*oracle,(q,got,oracle,eps)
                counts['rational_approx']+=1
        counts['feasible_seeded']+=oracle is not None
        counts['infeasible_seeded']+=oracle is None
    for w in ((2,2),(2,3),(3,4),(4,5),(3,3),(5,5)):
        q=exceptional(w,sum(w)-1)
        d=len(q.row)
        q.row=(q.row[0]+1,*q.row[1:],Q(1))
        q.col=(q.col[0]+1,*q.col[1:],Q(1))
        q.arcs+=((0,d,None),(d,0,None))
        q.p={v:Q(i+2,3) for i,v in enumerate(q.p)}
        model=Model(q)
        assert model.exceptions==[0,1] and len(model.groups)==3
        got=model.approx(Q('1/2'),2)
        opt=true_opt(q)
        assert opt<=got<=Q('3/2')*opt
        counts['two_exception_plus_rigid']+=1
    print('seeded and exact comparisons',ncases,dict(counts),flush=True)


