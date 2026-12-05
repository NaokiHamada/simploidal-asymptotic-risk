from fractions import Fraction as Q
from itertools import combinations,product
from random import Random

from bridge_oracle import direct,edge


def subsets(vertices,limit=None):
    items=list(vertices)
    end=len(items) if limit is None else min(limit,len(items))
    for k in range(end+1):
        yield from combinations(items,k)


def equation_solve(rows,rhs):
    n=len(rows)
    a=[[Q(v) for v in row]+[Q(b)] for row,b in zip(rows,rhs)]
    for j in range(n):
        pivot=next((i for i in range(j,n) if a[i][j]),None)
        if pivot is None:
            return None
        a[j],a[pivot]=a[pivot],a[j]
        p=a[j][j]
        a[j]=[v/p for v in a[j]]
        for i in range(n):
            if i!=j and a[i][j]:
                t=a[i][j]
                a[i]=[x-t*y for x,y in zip(a[i],a[j])]
    return tuple(row[-1] for row in a)


def local_columns(path,data,caps,fees,hubs):
    links=[edge(u,v) for u,v in zip(path,path[1:])]
    p=len(links)
    internal=path[1:-1]
    allowed=[v for v in internal if fees[v] is not None]
    constraint_base=[]
    for i,e in enumerate(links):
        for sign,rhs in [(-1,0),(1,caps[e])]:
            row=tuple(sign if j==i else 0 for j in range(p))
            constraint_base.append((row,rhs))
    by_mode={}
    for S in subsets(allowed):
        rows=constraint_base.copy()
        for i,v in enumerate(internal):
            r,c,b=data[v]
            L=r-c-(b if v in S else 0)
            band=tuple(1 if j in (i,i+1) else 0 for j in range(p))
            rows.extend([(band,r),(tuple(-a for a in band),-L)])
        ports={}
        for basis in combinations(rows,p):
            value=equation_solve([a for a,_ in basis],[b for _,b in basis])
            if value is None or not all(sum(x*y for x,y in zip(a,value))<=b for a,b in rows):
                continue
            coordinates=[Q(0)]*hubs
            coordinates[path[0]]+=value[0]
            coordinates[path[-1]]+=value[-1]
            ports.setdefault(tuple(coordinates),(frozenset(S),sum(fees[v] for v in S),
                                                  dict(zip(links,value))))
        if ports:
            by_mode[frozenset(S)]=[(coordinates,S,cost,loads)
                                  for coordinates,(S,cost,loads) in ports.items()]
    return by_mode


def lp_extreme(columns,hub_bands):
    m,h=len(columns),len(hub_bands)
    if any(not C for C in columns) or any(a>b for a,b in hub_bands):
        return None

    def supports(i,remain,total):
        if i==m:
            yield total
            return
        for k in range(1,min(len(columns[i]),remain+1)+1):
            for found in combinations(columns[i],k):
                yield from supports(i+1,remain-k+1,total+[found])

    best=None
    for support in supports(0,h,[]):
        flat=[(i,column) for i,found in enumerate(support) for column in found]
        extra=len(flat)-m
        base=[tuple(1 if i==j else 0 for i,_ in flat) for j in range(m)]
        for coords in combinations(range(h),extra):
            for values in product(*(set(hub_bands[j]) for j in coords)):
                equations=base+[tuple(col[0][j] for _,col in flat) for j in coords]
                weights=equation_solve(equations,[1]*m+list(values))
                if weights is None or any(w<=0 for w in weights):
                    continue
                if any(not low<=sum(w*col[0][j] for w,(_,col) in zip(weights,flat))<=high
                       for j,(low,high) in enumerate(hub_bands)):
                    continue
                cost=sum(w*col[2] for w,(_,col) in zip(weights,flat))
                if best is None or cost<best[0]:
                    best=cost,[(i,col,w) for (i,col),w in zip(flat,weights)]
    return best


def choose_columns(modes,restrictions,threshold):
    groups=[]
    for i,lookup in enumerate(modes):
        best={}
        for S,cols in lookup.items():
            if i in restrictions:
                if S!=restrictions[i]:
                    continue
            elif threshold is not None and cols[0][2]>threshold:
                continue
            for col in cols:
                if col[0] not in best or col[2]<best[col[0]][2]:
                    best[col[0]]=col
        groups.append(list(best.values()))
    return groups


def round_solution(data,paths,caps,fees,h,modes,restrictions=None,threshold=None):
    columns=choose_columns(modes,restrictions or {},threshold)
    eligible=[u for u in range(h) if fees[u] is not None]
    optimum=None
    min_relaxed=None
    for open_hubs in subsets(eligible):
        bands=[]
        for v,(r,c,b) in enumerate(data[:h]):
            bands.append((r-c-(b if v in open_hubs else 0),r))
        optimum_lp=lp_extreme(columns,bands)
        if optimum_lp is None:
            continue
        cost,support=optimum_lp
        cost+=sum(fees[v] for v in open_hubs)
        min_relaxed=cost if min_relaxed is None else min(min_relaxed,cost)
        selected=set(open_hubs)
        counts=[0]*len(paths)
        loads={e:Q(0) for e in caps}
        for i,col,w in support:
            _,chosen,_,flow=col
            counts[i]+=1
            selected |= chosen
            for e,x in flow.items():
                loads[e]+=w*x
        assert sum(n>1 for n in counts)<=h
        value=sum(fees[v] for v in selected)
        if optimum is None or (value,cost)<(optimum[0],optimum[1]):
            optimum=value,cost,selected,loads,counts
    return None if optimum is None else (optimum[0],min_relaxed,*optimum[2:])


def brute(data,caps,fees,limit=None):
    available=[v for v,p in enumerate(fees) if p is not None]
    return min(((sum(fees[v] for v in opened),opened)
                for opened in subsets(available,limit)
                if direct(data,caps,opened,0)),default=None)


def check_flow(data,caps,answer):
    _,_,selected,loads,_=answer
    assert set(loads)==set(caps)
    for e,x in loads.items():
        assert 0<=x<=caps[e]
    for v,(r,c,b) in enumerate(data):
        d=r-sum(x for e,x in loads.items() if v in e)
        assert 0<=d<=c+(b if v in selected else 0)


def uniform(data,paths,caps,h,eps,modes):
    L=max(len(path)-2 for path in paths)
    fees=[1 if b else None for r,c,b in data]
    tiny=brute(data,caps,fees,h*L//eps)
    if tiny is not None:
        return tiny[0]
    answer=round_solution(data,paths,caps,fees,h,modes)
    if answer is None:
        return None
    check_flow(data,caps,answer)
    return answer[0]


def weighted(data,paths,caps,fees,h,eps,modes):
    L=max(len(path)-2 for path in paths)
    A=h*L
    if not A:
        best=round_solution(data,paths,caps,fees,h,modes)
        return None if best is None else best[0]

    def guesses(indices,depth,record):
        if depth==len(indices):
            yield record.copy()
        else:
            i=indices[depth]
            for S in modes[i]:
                record[i]=S
                yield from guesses(indices,depth+1,record)
                del record[i]

    values={0}|{col[2] for options in modes for cols in options.values() for col in cols}
    best=None
    for threshold in values:
        for indices in subsets(range(len(paths)),A//eps):
            for fixed in guesses(indices,0,{}):
                witness=round_solution(data,paths,caps,fees,h,modes,fixed,threshold)
                if witness is not None:
                    check_flow(data,caps,witness)
                    if best is None or witness[0]<best:
                        best=witness[0]
    return best


def make_caps(paths,c):
    return {edge(u,v):c for P in paths for u,v in zip(P,P[1:])}


def run():
    paths=[(0,2,3,4,1),(0,5,6,7,1)]
    data=[(1,0,0),(3,0,0)]+[(4,0,4),(2,0,0),(4,0,4)]*2
    fees=[None if b==0 else 1 for r,c,b in data]
    caps=make_caps(paths,2)
    modes=[local_columns(P,data,caps,fees,2) for P in paths]
    answer=round_solution(data,paths,caps,fees,2,modes)
    assert answer[1]==2 and answer[0]>=3 and any(c>=2 for c in answer[-1])
    assert brute(data,caps,fees)[0]==3
    assert uniform(data,paths,caps,2,Q(1,2),modes)==3
    check_flow(data,caps,answer)

    # More costly path than the exact small-opening threshold.
    paths=[(0,i,1) for i in range(2,8)]
    data=[(0,0,0),(0,0,0)]+[(1,0,1)]*6
    fees=[None,None]+[1]*6
    caps=make_caps(paths,0)
    modes=[local_columns(P,data,caps,fees,2) for P in paths]
    assert uniform(data,paths,caps,2,Q(1),modes)==6

    # Optional modes and asymmetric rational prices, including a mandatory heavy mode.
    paths=[(0,2,1),(0,3,1),(0,4,1)]
    data=[(1,0,1),(0,0,0),(Q(3,4),0,Q(3,4)),(Q(3,4),0,Q(3,4)),(1,0,1)]
    fees=[Q(13,2),None,Q(1,3),Q(5,7),Q(100,1)]
    caps=make_caps(paths,1)
    caps[0,4]=caps[1,4]=0
    modes=[local_columns(P,data,caps,fees,2) for P in paths]
    exact=brute(data,caps,fees)[0]
    result=weighted(data,paths,caps,fees,2,Q(1,2),modes)
    assert exact<=result<=Q(3,2)*exact

    # Loop counts each incident port at the same hub.
    paths=[(0,1,2,0)]
    data=[(1,0,0),(1,0,0),(1,0,0)]
    fees=[None]*3
    caps=make_caps(paths,Q(3,4))
    modes=[local_columns(P,data,caps,fees,1) for P in paths]
    ans=round_solution(data,paths,caps,fees,1,modes)
    assert ans[0]==0 and set(ans[3].values())=={Q(1,2)}
    assert brute(data,caps,fees)[0]==0 and weighted(data,paths,caps,fees,1,Q(1),modes)==0

    # A heavy fixed opening can still mix load vertices without extra fee.
    paths=[(0,2,1)]
    data=[(Q(1,2),0,0),(Q(1,2),0,0),(3,0,3)]
    caps=make_caps(paths,1)
    fees=[None,None,Q(2**190+7,3)]
    modes=[local_columns(P,data,caps,fees,2) for P in paths]
    fixed=round_solution(data,paths,caps,fees,2,modes,{0:frozenset({2})},0)
    assert fixed[0]==fees[2] and fixed[-1][0]>1
    assert weighted(data,paths,caps,fees,2,Q(1,2),modes)==fees[2]
    fees=[None,None,Q(0)]
    modes=[local_columns(P,data,caps,fees,2) for P in paths]
    assert weighted(data,paths,caps,fees,2,Q(1,2),modes)==0

    paths=[(0,1)]
    data=[(1,0,0),(1,0,0)]
    fees=[None,None]
    caps=make_caps(paths,1)
    modes=[local_columns(P,data,caps,fees,2) for P in paths]
    assert weighted(data,paths,caps,fees,2,Q(1),modes)==0
    rng=Random(232)
    feasible=mixed=0
    for k in range(28):
        h=2
        paths=[(0,2,1),(0,3,1)]
        if k%3==0:
            paths.append((0,4,1))
        n=len(paths)+2
        data,fees=[],[]
        for v in range(n):
            d=rng.randrange(1,4)
            r=rng.randrange(1,4)
            c=rng.randrange(r+1)
            b=rng.randrange(r-c+1)
            data.append((Q(r,d),Q(c,d),Q(b,d)))
            fees.append(None if rng.randrange(4)==0 else 1)
        caps={e:Q(rng.randrange(1,4),rng.randrange(1,4)) for e in make_caps(paths,1)}
        modes=[local_columns(P,data,caps,fees,h) for P in paths]
        exact=brute(data,caps,fees)
        witness=round_solution(data,paths,caps,fees,h,modes)
        assert (witness is not None)==(exact is not None)
        if witness is not None:
            feasible+=1
            mixed+=sum(n>1 for n in witness[-1])
            assert witness[1]<=exact[0]<=witness[0]<=exact[0]+h
            check_flow(data,caps,witness)

    weighted_checks=0
    for _ in range(16):
        paths=[(0,2,1),(0,3,1)]
        data,fees=[],[]
        for v in range(4):
            r=rng.randrange(1,4)
            c=rng.randrange(r+1)
            b=rng.randrange(r-c+1)
            data.append((Q(r,2),Q(c,2),Q(b,2)))
            fees.append(None if rng.randrange(5)==0 else Q(rng.randrange(4),rng.randrange(1,6)))
        caps=make_caps(paths,Q(1))
        modes=[local_columns(P,data,caps,fees,2) for P in paths]
        optimal=brute(data,caps,fees)
        result=weighted(data,paths,caps,fees,2,Q(1,2),modes)
        assert (result is not None)==(optimal is not None)
        if result is not None:
            assert optimal[0]<=result<=Q(3,2)*optimal[0]
        weighted_checks+=1
    print(f"28 independent rational additive-rounding instances ({feasible} feasible, {mixed} mixed path modes), "
          f"{weighted_checks} exact nonuniform PTAS comparisons, plus gap/large-optimum/heavy/loop replays passed")


if __name__=="__main__":
    run()
