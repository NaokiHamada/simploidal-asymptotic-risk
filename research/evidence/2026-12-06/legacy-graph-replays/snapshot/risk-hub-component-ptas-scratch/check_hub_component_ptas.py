from fractions import Fraction as Q
from itertools import combinations
from random import Random

from band_oracle import equation_solve,lp_extreme,subsets,choose_columns
from bridge_oracle import direct,edge


def rank(vectors,n):
    a=[list(map(Q,row)) for row in vectors]
    r=0
    for j in range(n):
        pivot=next((i for i in range(r,len(a)) if a[i][j]),None)
        if pivot is None:
            continue
        a[r],a[pivot]=a[pivot],a[r]
        p=a[r][j]
        a[r]=[x/p for x in a[r]]
        for i in range(r+1,len(a)):
            q=a[i][j]
            a[i]=[x-q*y for x,y in zip(a[i],a[r])]
        r+=1
    return r


def modes(group,data,caps,fees,h):
    internal,links=group
    m=len(links)
    always={v for v in internal if fees[v]==0}
    eligible={v for v in internal if fees[v] is not None and fees[v]>0}
    base=[]
    for i,e in enumerate(links):
        for sign,cap in [(-1,0),(1,caps[e])]:
            row=tuple(sign if j==i else 0 for j in range(m))
            base.append((row,cap))
    by={}
    for open_paid in subsets(sorted(eligible)):
        rows=base.copy()
        selected=always|set(open_paid)
        for v in internal:
            r,c,b=data[v]
            deg=tuple(int(v in e) for e in links)
            rows.append((deg,r))
            rows.append((tuple(-x for x in deg),-r+c+(b if v in selected else 0)))
        cols={}
        for basis in combinations(rows,m):
            x=equation_solve([row for row,_ in basis],[b for _,b in basis])
            if x is None or not all(sum(v*t for v,t in zip(row,x))<=b for row,b in rows):
                continue
            port=tuple(sum(z for e,z in zip(links,x) if hub in e) for hub in range(h))
            cols[port]=(port,frozenset(open_paid),sum(fees[u] for u in open_paid),dict(zip(links,x)))
        if cols:
            by[frozenset(open_paid)]=list(cols.values())
    return by


def support_round(support,fees,h,band_limits):
    selected_by={}
    avg_by={}
    totals=[Q(0)]*h
    assignment={}
    columns={}
    for i,(port,S,cost,flow),weight in support:
        selected_by.setdefault(i,set()).update(S)
        avg_by[i]=avg_by.get(i,0)+cost*weight
        columns.setdefault(i,[]).append(port)
        for v,x in enumerate(port):
            totals[v]+=x*weight
        for e,x in flow.items():
            assignment[e]=assignment.get(e,0)+x*weight
    vectors=[tuple(p[v]-P[0][v] for v in range(h)) for P in columns.values() for p in P[1:]]
    active=[v for v,(low,high) in enumerate(band_limits) if totals[v] in (low,high)]
    assert len(vectors)==rank([[d[v] for v in active] for d in vectors],len(active))
    # Subsets of mixed components satisfy the corresponding incident-hub bound.
    mixed=[i for i,P in columns.items() if len(P)>1]
    for K in subsets(mixed):
        incident={v for i in K for v in active if any(p[v]!=columns[i][0][v] for p in columns[i][1:])}
        assert sum(len(columns[i])-1 for i in K)<=len(incident)
    actual=sum(sum(fees[v] for v in T) for T in selected_by.values())
    over=sum((1-weight)*cost for _,(_,_,cost,_),weight in support)
    assert actual-sum(avg_by.values())<=over
    chosen=set().union(*selected_by.values())
    return chosen,assignment,actual,over,len(vectors)


def relaxation(data,fees,h,local,fixed=None,tau=None):
    groups=choose_columns(local,fixed or {},tau)
    candidates=[]
    for hubs in subsets([u for u in range(h) if fees[u] is not None and fees[u]>0]):
        limits=[(r-c-(b if u in hubs or fees[u]==0 else 0),r)
                 for u,(r,c,b) in enumerate(data[:h])]
        if any(not G for G in groups) or any(
            sum(max(C[0][v] for C in G) for G in groups)<lo or
            sum(min(C[0][v] for C in G) for G in groups)>hi
            for v,(lo,hi) in enumerate(limits)):
            continue
        lp=lp_extreme(groups,limits)
        if lp is None:
            continue
        _,support=lp
        opens,flow,actual,over,extra=support_round(support,fees,h,limits)
        selected=opens|set(hubs)|{u for u,p in enumerate(fees) if p==0}
        cost=actual+sum(fees[v] for v in hubs)
        candidates.append((cost,selected,flow,support,over,extra))
    return min(candidates,key=lambda x:x[0],default=None)


def check_witness(instance,fees,answer):
    data,caps=instance
    cost,opened,loads,*_=answer
    assert cost==sum(fees[u] for u in opened)
    assert set(loads)==set(caps)
    assert all(0<=x<=caps[e] for e,x in loads.items())
    for v,(r,c,b) in enumerate(data):
        d=r-sum(x for e,x in loads.items() if v in e)
        assert 0<=d<=c+(b if v in opened else 0)


def optimum(data,caps,fees):
    return min(((sum(fees[v] for v in S),S)
                for S in subsets(v for v,p in enumerate(fees) if p is not None)
                if direct(data,caps,S,0)),default=None)


def weighted(data,fees,h,local,eps):
    mode_costs={0}|{V[0][2] for lookup in local for V in lookup.values()}
    best=None
    for tau in sorted(mode_costs):
        for indices in subsets(range(len(local)),h//eps):
            def explore(j,fixed):
                if j==len(indices):
                    yield relaxation(data,fees,h,local,fixed,tau)
                    return
                i=indices[j]
                for S in local[i]:
                    yield from explore(j+1,fixed|{i:S})
            for sol in explore(0,{}):
                if sol is not None and (best is None or sol[0]<best[0]):
                    best=sol
    return best


def test():
    for h in (1,2,3):
        q=7
        data=[(q-1,0,0)]*h+[(q,0,q)]*h
        fees=[None]*h+[Q(1)]*h
        groups=[([h+u],[(u,h+u)]) for u in range(h)]
        caps={links[0]:q for internal,links in groups}
        local=[modes(group,data,caps,fees,h) for group in groups]
        rounded=relaxation(data,fees,h,local)
        assert rounded[0]==h and rounded[-1]==h
        assert sum(w*c for _,(_,_,c,_),w in rounded[3])==Q(h,q)
        check_witness((data,caps),fees,rounded)

    # Connected incidence has no rank loss when opening can vary total port load.
    data=[(1,0,0)]*3+[(1,0,1)]
    fees=[None,None,None,Q(1)]
    group=([3],[(0,3),(1,3),(2,3)])
    caps={e:1 for e in group[1]}
    local=modes(group,data,caps,fees,3)
    vectors={p for C in local.values() for p,_,_,_ in C}
    assert rank(vectors,3)==3 and (0,0,0) in vectors

    # A hard local cap of one permits a feasible LP whose union exceeds the cap.
    data=[(1,0,0),(1,0,0),(4,0,4),(2,0,0),(4,0,4)]
    fees=[None,None,Q(1),None,Q(1)]
    linked=[(0,2),(2,3),(3,4),(1,4)]
    caps={e:2 for e in linked}
    local=modes(([2,3,4],linked),data,caps,fees,2)
    rounded=relaxation(data,fees,2,[{S:C for S,C in local.items() if len(S)<=1}])
    assert rounded is not None and rounded[0]==2
    assert all(not direct(data,caps,S,0) for S in ((),(2,),(4,)))
    check_witness((data,caps),fees,rounded)

    data=[(Q(1,2),0,0),(1,0,1),(1,0,1)]
    fees=[None,Q(1),Q(100)]
    caps={(0,1):1,(0,2):0}
    local=[modes(([1],[(0,1)]),data,caps,fees,1),
           modes(([2],[(0,2)]),data,caps,fees,1)]
    exact=optimum(data,caps,fees)
    rounded=weighted(data,fees,1,local,Q(1,2))
    assert exact[0]==101 and rounded[0]==101
    check_witness((data,caps),fees,rounded)
    rng=Random(233)
    checked=weighted_checked=0
    for i in range(14):
        h=2
        groups=[([2,3],[(0,2),(1,2),(2,3),(1,3)]),
                ([4],[(0,4),(1,4)])]
        caps={e:Q(rng.randrange(1,3),rng.randrange(1,3)) for _,E in groups for e in E}
        data=[]
        fees=[]
        for u in range(5):
            r=rng.randrange(1,4)
            c=rng.randrange(r+1)
            b=rng.randrange(r-c+1)
            d=rng.randrange(1,4)
            data.append((Q(r,d),Q(c,d),Q(b,d)))
            fees.append(None if rng.randrange(4)==0 else Q(rng.randrange(7),rng.randrange(1,8)))
        local=[modes(G,data,caps,fees,h) for G in groups]
        exact=optimum(data,caps,fees)
        rounded=relaxation(data,fees,h,local)
        assert (exact is None)==(rounded is None)
        if rounded is not None:
            assert exact[0]<=rounded[0]
            check_witness((data,caps),fees,rounded)
        checked+=1
        if i<4:
            rounded=weighted(data,fees,h,local,Q(1,2))
            assert (exact is None)==(rounded is None)
            if rounded is not None:
                assert exact[0]<=rounded[0]<=Q(3,2)*exact[0]
                check_witness((data,caps),fees,rounded)
            weighted_checked+=1
    print(f"{checked} exact branching-component feasibility/rounding checks, {weighted_checked} weighted checks, rank-tight singleton and hard-cap cases passed")


if __name__=="__main__":
    test()
