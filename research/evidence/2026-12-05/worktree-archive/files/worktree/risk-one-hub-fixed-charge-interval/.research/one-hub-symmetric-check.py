from collections import defaultdict, deque
from dataclasses import dataclass
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

Z=Q(0)
EMPTY=(Z,Z)

@dataclass
class Case:
    r: tuple
    edges: tuple
    c: dict
    b: dict
    p: dict

def masks(values):
    for bits in product((False,True),repeat=len(values)):
        yield frozenset(x for x,take in zip(values,bits) if take)

def diag(case,i,opens):
    return case.c.get(i,Z)+(case.b.get(i,Z) if i in opens else Z)

def maximum_flow(cap,s,t):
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

def transport(case,group,opens,root_margin=None,surrogate=False):
    group=tuple(group)
    loc={v:i for i,v in enumerate(group)}
    n=len(group)
    margin={v:case.r[v] if v or root_margin is None else root_margin for v in group}
    source,sink=2*n,2*n+1
    arcs={}
    for u,v,c in case.edges:
        if u in loc and v in loc:
            effective=min(margin[u],margin[v]) if c is None else min(c,margin[u],margin[v])
            arcs[u,v]=arcs[v,u]=effective
    for v in group:
        d=margin[v] if v==0 and surrogate else diag(case,v,opens)
        arcs[v,v]=min(d,margin[v])
    caps={(loc[u],loc[v]+n):c for (u,v),c in arcs.items()}
    caps.update({(source,loc[v]):margin[v] for v in group})
    caps.update({(loc[v]+n,sink):margin[v] for v in group})
    value,rows=maximum_flow(caps,source,sink)
    if value!=sum(margin.values()):
        return None
    return arcs,{(u,v):c-rows[loc[u]][loc[v]+n] for (u,v),c in arcs.items()}

def verify(case,opened,flows):
    assert all(v>=0 for v in flows.values())
    for u,v,cap in case.edges:
        assert flows[u,v]==flows[v,u] and (cap is None or flows[u,v]<=cap)
    for u,r in enumerate(case.r):
        assert sum(v for (i,j),v in flows.items() if i==u)==r
        assert sum(v for (i,j),v in flows.items() if j==u)==r
        assert Z<=flows[u,u]<=diag(case,u,opened)

def components(case):
    adj=defaultdict(set)
    for a,b,c in case.edges:
        if a and b:
            adj[a].add(b)
            adj[b].add(a)
    unseen=set(range(1,len(case.r)))
    result=[]
    while unseen:
        seed=min(unseen)
        unseen.remove(seed)
        comp=[seed]
        for v in comp:
            for to in sorted(adj[v]&unseen):
                comp.append(to)
                unseen.remove(to)
        result.append(tuple(sorted(comp)))
    return result

def bounds(case,comp,opened):
    result=transport(case,(0,*comp),opened,surrogate=True)
    if result is None:
        return None
    caps,flows=result
    r=case.r[0]
    current=flows[0,0]
    left_root,right_root=(0,0),(1,0)
    residual={}
    for (u,v),cap in caps.items():
        if u or v:
            value=flows[u,v]
            residual[(0,u),(1,v)]=cap-value
            residual[(1,v),(0,u)]=value
    up=min(r-current,maximum_flow(residual,right_root,left_root)[0])
    down=min(current,maximum_flow(residual,left_root,right_root)[0])
    return r-current-up,r-current+down


cut_checks=0
def cut_endpoints(case,component,opened):
    # Independently intersect all doubled s-t cut bounds on the shared hub load.
    nodes=(0,*component)
    vertices=set(nodes)
    cap={(v,v):diag(case,v,opened) for v in component}
    for u,v,c in case.edges:
        if u in vertices and v in vertices:
            cap[u,v]=cap[v,u]=min(case.r[u],case.r[v]) if c is None else min(c,case.r[u],case.r[v])
    lo,hi=Z,case.r[0]
    cuts=masks(nodes)
    pairs=tuple(cuts)
    for I in pairs:
        for J in pairs:
            a=sum((case.r[v] for v in I if v),Z)-sum((case.r[v] for v in J if v),Z)
            rhs=sum((amount for (u,v),amount in cap.items() if u in I and v not in J),Z)-a
            coeff=int(0 in I)-int(0 in J)
            if coeff==0:
                if rhs<0:
                    return None
            elif coeff==1:
                hi=min(hi,rhs)
            else:
                lo=max(lo,-rhs)
            if lo>hi:
                return None
    return lo,hi

def intersect(left,right):
    if left is None or right is None:
        return None
    a,b=max(left[0],right[0]),min(left[1],right[1])
    return (a,b) if a<=b else None

def hull(parts):
    parts=[part for part in parts if part is not None]
    if not parts:
        return None
    common=max(a for a,b in parts),min(b for a,b in parts)
    assert intersect(common,common) is not None,parts
    return min(a for a,b in parts),max(b for a,b in parts)

def minkowski(left,right):
    if left is None or right is None:
        return None
    return left[0]+right[0],left[1]+right[1]

def original_fee(case,opens):
    return sum((case.p[i] for i in opens),Z)

def true_optimum(case):
    free=frozenset(i for i in case.b if not case.p[i])
    paid=[i for i in case.b if case.p[i]]
    candidates=[]
    for opt in masks(paid):
        opened=free|opt
        if transport(case,range(len(case.r)),opened) is not None:
            candidates.append(original_fee(case,opened))
    return min(candidates,default=None)

class Instance:
    def __init__(self,case):
        global cut_checks
        self.case=case
        self.groups=components(case)
        self.free=frozenset(i for i in case.b if not case.p[i])
        self.paid=frozenset(i for i in case.b if case.p[i])
        self.modes=[]
        self.interval_count=0
        self.minimal_cost_overlap=[]
        for comp in self.groups:
            opts=[]
            for mode in masks(sorted(self.paid.intersection(comp))):
                extent=bounds(case,comp,mode|self.free)
                if len(comp)<=3:
                    assert extent==cut_endpoints(case,comp,mode|self.free),(case,comp,mode,extent)
                    cut_checks+=1
                if extent is not None:
                    self.interval_count+=1
                    opts.append((mode,extent))
                    for mark in (*extent,sum(extent)/2):
                        assert transport(case,(0,*comp),mode|self.free,mark) is not None
            hull(extent for mode,extent in opts)
            for (a,u),(b,v) in combinations(opts,2):
                cross=intersect(u,v)
                assert cross is not None
                if u[0]<v[0] and u[1]<v[1] or v[0]<u[0] and v[1]<u[1]:
                    self.minimal_cost_overlap.append((a,u,b,v,cross))
            self.modes.append(opts)

    def budget(self,fees,limit,allowed):
        modes=[[(sum(fees[v] for v in mode),mode,extent) for mode,extent in group if mode<=allowed]
               for group in self.modes]
        local=[[hull(extent for cost,_,extent in group if cost<=k) for k in range(limit+1)] for group in modes]
        prefix=[[EMPTY]*(limit+1)]
        for table in local:
            prefix.append([hull(minkowski(prefix[-1][k-b],table[b]) for b in range(k+1))
                           for k in range(limit+1)])
        hub_modes=[(0,frozenset())]
        if 0 in allowed:
            hub_modes.append((fees[0],frozenset({0})))
        for cost in range(limit+1):
            for hub_fee,hub_mode in hub_modes:
                if hub_fee>cost:
                    continue
                case=self.case
                z=case.r[0]
                band=(z-diag(case,0,hub_mode|self.free),z)
                budget=cost-hub_fee
                shared=intersect(band,prefix[-1][budget])
                if shared is not None:
                    return self.reconstruct(budget,shared[0],hub_mode,modes,local,prefix)
        return None

    def reconstruct(self,budget,z,hub_mode,modes,local,prefix):
        case=self.case
        opened=set(hub_mode|self.free)
        loads={(0,0):case.r[0]-z}
        for i in reversed(range(len(self.groups))):
            b=next(b for b in range(budget+1) if intersect(minkowski(prefix[i][budget-b],local[i][b]),(z,z)) is not None)
            take=max(local[i][b][0],z-prefix[i][budget-b][1])
            assert take<=local[i][b][1] and prefix[i][budget-b][0]<=z-take<=prefix[i][budget-b][1]
            piece=next(mode for cost,mode,extent in modes[i] if cost<=b and extent[0]<=take<=extent[1])
            opened.update(piece)
            found=transport(case,(0,*self.groups[i]),piece|self.free,take)
            assert found is not None
            _,local_flow=found
            for a,c in local_flow:
                if a or c:
                    loads[a,c]=(local_flow[a,c]+local_flow[c,a])/2
            z-=take
            budget-=b
        assert z==0
        verify(case,opened,loads)
        return frozenset(opened),loads

    def integral(self):
        assert all(k.denominator==1 for k in self.case.p.values())
        fees={k:int(self.case.p[k]) for k in self.paid}
        sol=self.budget(fees,sum(fees.values()),self.paid)
        return None if sol is None else original_fee(self.case,sol[0])

    def approximate(self,eps):
        case=self.case
        if transport(case,range(len(case.r)),self.paid|self.free) is None:
            return None,False
        if transport(case,range(len(case.r)),self.free) is not None:
            witness=self.budget({},0,frozenset())
            assert witness is not None
            return original_fee(case,witness[0]),False
        thresholds=sorted({case.p[v] for v in self.paid})
        threshold=next(val for val in thresholds if transport(case,range(len(case.r)),self.free|{v for v in self.paid if case.p[v]<=val}) is not None)
        n=len(case.r)
        U=threshold
        candidates=[]
        rounded_to_zero=False
        while True:
            active=frozenset(v for v in self.paid if case.p[v]<=U)
            step=eps*U/(2*n)
            fees={v:int(case.p[v]//step) for v in active}
            rounded_to_zero |= any(v==0 for v in fees.values())
            opt=self.budget(fees,int((2*n)//eps),active)
            if opt is not None:
                candidates.append(original_fee(case,opt[0]))
            if U==n*threshold:
                break
            U=min(2*U,n*threshold)
        assert candidates
        return min(candidates),rounded_to_zero

def qr(*a):
    return tuple(map(Q,a))

def hand_cases():
    rows=qr(2,1,1,1,1)
    path=((0,1,None),(1,2,None),(0,3,Q(1)),(3,4,Q(1)))
    for rootprice,witness in ((1,1),(3,2),(2,2)):
        yield f'hub-own-fee-{rootprice}',Case(rows,path,{}, {0:Q(2),2:Q(1),4:Q(1)}, {0:Q(rootprice),2:Q(1),4:Q(1)}),Q(witness)
    rows=qr('3/2',1,1)
    yield 'tiny-true-cost',Case(rows,((0,1,None),(0,2,Q(1))),{}, {1:Q(1),2:Q(1)}, {1:Q(1,2**120),2:Q(3)}),Q(1,2**120)
    yield 'rational-off-hub-paid',Case(qr('1/2','3/2','1/2','3/4'),((0,1,None),(2,3,None)),
                                    {}, {1:Q(1),3:Q('1/4')}, {1:Q('1/8'),3:Q('4/7')}),Q('39/56')
    yield 'nonzero-isolated-infeasible',Case(qr(1,1,1),((0,1,None),),{},{},{}),None
    yield 'all-free-zero',Case(qr('3/2',1,1),((0,1,None),(0,2,Q(1))),{}, {1:Q(1)},{1:Z}),Z
    yield 'root-only',Case(qr('7/5'),(),{0:Q('2/5')},{0:Q(1)},{0:Q(2)}),Q(2)
    yield 'zero-root',Case(qr(0,'1/2','1/2'),((0,1,None),(1,2,None)),{},{},{}),Z
    yield 'touching-only-incomparable-modes',Case(qr('4/3',1,'3/2'),((0,2,None),(1,2,None)),{},
            {1:Q(1),2:Q('3/2')},{1:Q(1),2:Q(1)}),Q(1)
    n=24
    common=tuple((a,b,None) for a,b in combinations(range(3,8),2))
    append=tuple((i,i+1,None) for i in range(7,n-1))
    rows=qr(1,1,1,*([1]*(n-3)))
    offers=dict.fromkeys(range(2,n),Q(1))
    fees={i:Q('1/100003') if i==2 else Z for i in offers}
    yield 'K5-plus-chain-and-free-sites',Case(rows,((0,1,None),(0,2,None),(2,3,Q('1/2')))+common+append,{},offers,fees),Q('1/100003')

def random_case(rng,fee_style):
    n=rng.randrange(2,9)
    rows=tuple(Q(rng.randrange(5),rng.choice((1,2,3))) for _ in range(n))
    group=[rng.randrange(3) for _ in range(n)]
    edges=tuple((i,j,None if rng.random()<.6 else Q(rng.randrange(1,6),rng.choice((1,2,3,5))))
                for i,j in combinations(range(n),2) if (i==0 or group[i]==group[j]) and rng.random()<.72)
    c={i:v*rng.choice((Z,Z,Z,Q('1/2'),Q(1))) for i,v in enumerate(rows)}
    b={i:v-c[i] for i,v in enumerate(rows) if v>c[i] and rng.random()<.75}
    fee_list=[qr(1),qr(0,'1/73','3/5','1','4/3','7/4',3,10),qr(0,1,2,4,9)][fee_style]
    prices={i:(Q(1) if fee_style==0 else rng.choice(fee_list)) for i in b}
    return Case(rows,edges,c,b,prices)

if __name__=='__main__':
    for name,case,want in hand_cases():
        check=Instance(case)
        correct=true_optimum(case)
        got,scaled_zero=check.approximate(Q('1/2'))
        assert correct==want and got==want,(name,correct,got,want)
        if all(v.denominator==1 for v in case.p.values()):
            assert check.integral()==want
        if name.startswith('touching'):
            assert check.minimal_cost_overlap==[
                (frozenset({2}),(Z,Q('1/2')),frozenset({1}),(Q('1/2'),Q('4/3')),(Q('1/2'),Q('1/2')))]
        print('hand',name,correct,got,len(check.groups),check.interval_count,scaled_zero,flush=True)
    strict=Case(qr(2,1,1,1,1),((0,1,None),(1,2,None),(0,3,Q(1)),(3,4,Q(1))),{},
                {0:Q(2),2:Q(1),4:Q(1)},{0:Q('99/50'),2:Q(1),4:Q('99/100')})
    got,_=Instance(strict).approximate(Q(1))
    assert true_optimum(strict)==Q('99/50') and got==Q('199/100')
    print('hand strict approximation',true_optimum(strict),got,flush=True)
    rng=Random(257041)
    outcomes=defaultdict(int)
    first_example=None
    approx_gap=None
    for style in (0,1,2):
        for rep in range((150,150,100)[style]):
            case=random_case(rng,style)
            opt=true_optimum(case)
            check=Instance(case)
            outcomes['intersections']+=sum(len(list(combinations(v,2))) for v in check.modes)
            if check.minimal_cost_overlap and first_example is None:
                first_example=(case,check.minimal_cost_overlap[0])
            outcomes['cases']+=1
            outcomes['feasible']+=opt is not None
            outcomes['infeasible']+=opt is None
            outcomes['non_nested_intersections']+=len(check.minimal_cost_overlap)
            if style!=1:
                got=check.integral()
                assert got==opt,(opt,got,case)
            else:
                for eps in (Q('1/3'),Q(1)):
                    got,zero=check.approximate(eps)
                    assert (got is None)==(opt is None),(case,got,opt)
                    if opt is not None:
                        assert opt<=got<=(1+eps)*opt,(case,opt,got,eps)
                    outcomes['rounded_zero']+=zero
                    outcomes['strict_approx']+=opt is not None and got>opt
                    if opt is not None and got>opt and approx_gap is None:
                        approx_gap=(case,opt,got,eps)
    print('seeded',dict(outcomes),'independent mode cut checks',cut_checks,flush=True)
    print('first nonnested',first_example,flush=True)
    print('first strict approximation',approx_gap,flush=True)

