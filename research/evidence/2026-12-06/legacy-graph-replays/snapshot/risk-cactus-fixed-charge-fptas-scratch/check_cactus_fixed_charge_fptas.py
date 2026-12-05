from collections import deque
from fractions import Fraction as Q
from itertools import combinations
from math import lcm
from random import Random


def edge(v,w):
    return min(v,w),max(v,w)


def interval(a,b):
    return (a,b) if a<=b else None


def contains(bounds,x):
    return bounds is not None and bounds[0]<=x<=bounds[1]


def hull(candidates):
    valid=[p for p in candidates if p is not None]
    return (min(p[0] for p in valid),max(p[1] for p in valid)) if valid else None


def merge(groups,table):
    return [hull((groups[a][0]+table[k-a][0],groups[a][1]+table[k-a][1])
                 for a in range(k+1) if groups[a] is not None and table[k-a] is not None)
            for k in range(len(groups))]


def possible(output_cap,left,right):
    if left is None or right is None:
        return None
    return interval(max(0,left[0]-right[1]),min(output_cap,left[1]-right[0]))


def split_sum(groups,table,k,target):
    for a in range(k+1):
        prior,current=groups[a],table[k-a]
        if prior is None or current is None:
            continue
        part=interval(max(current[0],target-prior[1]),min(current[1],target-prior[0]))
        if part is not None:
            return a,k-a,part[0]
    raise AssertionError("sum split")


def transfer(local,children,cap):
    return [hull(possible(cap,local[b],children[k-b]) for b in range(k+1))
            for k in range(len(local))]


def split_transfer(local,groups,cap,k,target):
    for b in range(k+1):
        if contains(possible(cap,local[b],groups[k-b]),target):
            need=interval(max(groups[k-b][0],local[b][0]-target),
                          min(groups[k-b][1],local[b][1]-target))
            return b,k-b,need[0]
    raise AssertionError("transfer split")


class PathForest:
    def __init__(self,path,bands,caps,H,input_cap):
        self.path,self.bands,self.caps=path,bands,caps
        self.tables={}
        downstream=[(0,0)]*(H+1)
        for i in range(len(path)-1,-1,-1):
            v=path[i]
            use=input_cap if i==0 else caps[edge(path[i-1],v)]
            local=bands[v]
            current=transfer(local,downstream,use)
            self.tables[v]=(current,downstream,use)
            downstream=current
        self.root_table=downstream

    def recover(self,k,load):
        picked,loads={},{}
        for i,v in enumerate(self.path):
            current,downstream,cap=self.tables[v]
            b,k,x=split_transfer(self.bands[v],downstream,cap,k,load)
            picked[v]=b
            if i+1<len(self.path):
                loads[edge(v,self.path[i+1])]=x
            load=x
        assert load==0
        return picked,loads


def cycle(path,bands,caps,H):
    cut=edge(path[0],path[-1])
    cap=caps[cut]
    points={0,cap}
    transitions=[]
    for i,v in enumerate(path):
        C=cap if i+1==len(path) else caps[edge(v,path[i+1])]
        all_k={}
        cache={}
        for b,local in enumerate(bands[v]):
            if local is None:
                continue
            L,U=local
            reduced=(max(0,L-C),U)
            if reduced not in cache:
                new=bands.copy()
                new[v]=[reduced]*(H+1)
                cache[reduced]=PathForest(path[:i+1],new,caps,H,cap).root_table
            for a,domain in enumerate(cache[reduced][:H-b+1]):
                if domain is not None:
                    points.update(domain)
                    all_k.setdefault(a+b,[]).append((a,local,C,domain))
        transitions.append(all_k)
    points=sorted(points)

    def output(q):
        before=[(q,q)]*(H+1)
        for row in transitions:
            before=[hull(possible(C,local,before[a])
                         for a,local,C,dom in row.get(k,[]) if contains(dom,q))
                    for k in range(H+1)]
        return before[H]

    denom=lcm(*(Q(x).denominator for table in bands.values() for pair in table
                if pair is not None for x in pair),
              *(Q(x).denominator for x in caps.values()))
    div=denom*(2 if len(path)%2 else 1)

    def search():
        for q in points:
            if Q(q*div).denominator==1 and contains(output(q),q):
                return q
        for a,b in zip(points,points[1:]):
            lo,hi=(a*div)//1+1,-((-b*div)//1)-1
            if lo>hi or output(Q(lo,div)) is None:
                continue
            left,right=lo,hi+1
            while left<right:
                mid=(left+right)//2
                q=Q(mid,div)
                if q>=output(q)[0]:
                    right=mid
                else:
                    left=mid+1
            if left<=hi:
                q=Q(left,div)
                if contains(output(q),q):
                    return q
        return None

    q=search()
    if q is None:
        return None
    shifted=bands.copy()
    for v in cut:
        shifted[v]=[None if p is None else interval(max(0,p[0]-q),p[1]-q) for p in bands[v]]
    local=PathForest(path,shifted,caps,H,0)
    assert contains(local.root_table[H],0)
    budgets,loads=local.recover(H,0)
    loads[cut]=q
    return budgets,loads


def block_solve(path,bands,caps,H,y):
    root=path[0]
    root_upper=bands[root][0][1]
    if len(path)==2:
        child=path[1]
        window=bands[child][H]
        low=0 if y is None else y
        value=low if window is None else max(low,window[0])
        if (window is None or value>min(root_upper,window[1],caps[edge(*path)])
                or y is not None and y!=value):
            return None
        return {root:0,child:H},{edge(*path):value}
    patched=bands.copy()
    patched[root]=[(0,root_upper) if y is None else (y,y)]*(H+1)
    return cycle(path,patched,caps,H)


class Cactus:
    def __init__(self,data,blocks,caps,H,fees):
        self.data,self.blocks,self.caps,self.H,self.fees=data,blocks,caps,H,fees
        self.vertex_table,self.group_table,self.local,self.block_table,self.bands={},{},{},{},{}

    def vertex(self,u):
        r,c,b=self.data[u]
        fee=self.fees[u]
        local=self.local[u]=[(r-c-b,r) if fee is not None and k>=fee else (r-c,r) for k in range(self.H+1)]
        group=self.group_table[u]=[[(0,0)]*(self.H+1)]
        for path in self.blocks.get(u,[]):
            group.append(merge(group[-1],self.block(path)))
        result=self.vertex_table[u]=transfer(local,group[-1],r)
        return result

    def block(self,path):
        root=path[0]
        bands=self.bands[path]={u:self.vertex(u) for u in path[1:]}
        bands[root]=[(0,self.data[root][0])]*(self.H+1)
        if len(path)==2:
            result=self.block_table[path]=[
                None if j is None else interval(j[0],min(j[1],self.data[root][0],self.caps[edge(*path)]))
                for j in bands[path[1]]
            ]
            return result
        result=[]
        for k in range(self.H+1):
            sub={u:table[:k+1] for u,table in bands.items()}
            probe=block_solve(path,sub,self.caps,k,None)
            if probe is None:
                result.append(None)
                continue
            z=int(sum(x for e,x in probe[1].items() if root in e))
            assert block_solve(path,sub,self.caps,k,z) is not None
            a,b=0,z
            while a<b:
                mid=(a+b)//2
                if block_solve(path,sub,self.caps,k,mid) is None:
                    a=mid+1
                else:
                    b=mid
            low=a
            a,b=z,self.data[root][0]
            while a<b:
                mid=(a+b+1)//2
                if block_solve(path,sub,self.caps,k,mid) is None:
                    b=mid-1
                else:
                    a=mid
            result.append((low,a))
        self.block_table[path]=result
        return result

    def recover(self,u,k,q):
        groups=self.group_table[u]
        b,rem,target=split_transfer(self.local[u],groups[-1],self.data[u][0],k,q)
        opened={u} if self.data[u][0]-q-target>self.data[u][1] else set()
        loads={}
        paths=self.blocks.get(u,[])
        for j in range(len(paths)-1,-1,-1):
            path=paths[j]
            rem,part,y=split_sum(groups[j],self.block_table[path],rem,target)
            local={v:table[:part+1] for v,table in self.bands[path].items()}
            witness=block_solve(path,local,self.caps,part,y)
            assert witness is not None
            budgets,arcs=witness
            loads.update(arcs)
            for v in path[1:]:
                total=sum(x for e,x in arcs.items() if v in e)
                added,subflow=self.recover(v,budgets[v],total)
                opened.update(added)
                loads.update(subflow)
            target-=y
        assert target==0
        return opened,loads


def direct(data,edges,opened,q):
    n=len(data)
    s,t=2*n,2*n+1
    res=[dict() for _ in range(2*n+2)]

    def add(i,j,capacity):
        res[i][j],res[j][i]=capacity,0

    total=sum(r for r,_,_ in data)-q
    for u,(r,c,b) in enumerate(data):
        m=r-(q if u==0 else 0)
        add(s,u,m)
        add(n+u,t,m)
        add(u,n+u,c+(b if u in opened else 0))
    for (u,v),c in edges.items():
        add(u,n+v,c)
        add(v,n+u,c)
    while total:
        pred={s:s}
        queue=deque([s])
        while queue and t not in pred:
            u=queue.popleft()
            for v,c in res[u].items():
                if c and v not in pred:
                    pred[v]=u
                    queue.append(v)
        if t not in pred:
            return False
        route,v=[],t
        while v!=s:
            u=pred[v]
            route.append((u,v))
            v=u
        step=min(res[u][v] for u,v in route)
        for u,v in route:
            res[u][v]-=step
            res[v][u]+=step
        total-=step
    return True


def solve_weighted(data,blocks,caps,roots,fees,H):
    solver=Cactus(data,blocks,caps,H,fees)
    selected,flows=set(),{}
    budget=0
    for u in roots:
        options=solver.vertex(u)
        k=next((k for k,p in enumerate(options) if contains(p,0)),None)
        if k is None or budget+k>H:
            return None
        budget+=k
        chosen,witness=solver.recover(u,k,0)
        selected.update(chosen)
        flows.update(witness)
    assert sum(fees[u] for u in selected)==budget
    return selected,flows


def optimum(data,caps,fees):
    eligible=[v for v,fee in enumerate(fees) if fee is not None]
    return min((sum(fees[v] for v in opened) for k in range(len(eligible)+1)
                for opened in combinations(eligible,k) if direct(data,caps,opened,0)),default=None)


def approx(data,blocks,caps,roots,fees,eps):
    def threshold(M):
        return solve_weighted(data,blocks,caps,roots,[0 if f is not None and f<=M else None for f in fees],0)

    costs=sorted({f for f in fees if f is not None and f>0})
    if threshold(costs[-1] if costs else 0) is None:
        return None
    zero=threshold(0)
    if zero is not None:
        return zero
    lo,hi=0,len(costs)-1
    while lo<hi:
        mid=(lo+hi)//2
        if threshold(costs[mid]) is None:
            lo=mid+1
        else:
            hi=mid
    U=costs[lo]
    n=len(data)
    last=n*U
    H=(2*n)//eps
    best=None
    while True:
        delta=eps*U/(2*n)
        rounded=[None if f is None or f>U else f//delta for f in fees]
        candidate=solve_weighted(data,blocks,caps,roots,rounded,H)
        if candidate is not None:
            p=sum(fees[v] for v in candidate[0])
            if best is None or p<sum(fees[v] for v in best[0]):
                best=candidate
        if U==last:
            return best
        U=min(2*U,last)


def instance(block_rows,data,real_caps,roots,fees,tolerances):
    normalized=lcm(*(Q(t).denominator for row in data for t in row),
                   *(Q(t).denominator for t in real_caps.values()))
    ints=[tuple(int(x*normalized) for x in row) for row in data]
    caps={e:int(c*normalized) for e,c in real_caps.items()}
    blocks={}
    for path in block_rows:
        blocks.setdefault(path[0],[]).append(path)

    def valid(witness):
        selected,flows=witness
        assert set(flows)==set(caps)
        assert all(0<=x<=caps[e] for e,x in flows.items())
        assert all(fees[v] is not None for v in selected)
        for v,(r,c,b) in enumerate(ints):
            total=sum(x for e,x in flows.items() if v in e)
            assert 0<=r-total<=c+(b if v in selected else 0)

    integer_fees=[None if f is None else int(f) for f in fees]
    exact=optimum(data,real_caps,integer_fees)
    witness=solve_weighted(ints,blocks,caps,roots,integer_fees,8)
    if exact is None or exact>8:
        assert witness is None
    else:
        assert witness is not None
        valid(witness)
        assert sum(integer_fees[v] for v in witness[0])==exact

    exact=optimum(data,real_caps,fees)
    for eps in tolerances:
        witness=approx(ints,blocks,caps,roots,fees,eps)
        if exact is None:
            assert witness is None
        else:
            assert witness is not None
            valid(witness)
            assert exact<=sum(fees[v] for v in witness[0])<=(1+eps)*exact
    return exact


def run():
    rng=Random(224)
    tested,approx_tests=0,0
    def edges(paths):
        caps={}
        for seq in paths:
            for u,v in zip(seq,seq[1:]):
                caps[edge(u,v)]=Q(rng.randrange(1,5),rng.randrange(1,4))
            if len(seq)>2:
                caps[edge(seq[0],seq[-1])]=Q(rng.randrange(1,5),rng.randrange(1,4))
        return caps
    cases=[
        ([(0,1,2),(2,3,4)],[(Q(2),Q(0),Q(2))]*5,[0],
         [Q(3),Q(1),Q(2),None,Q(4,3)]),
        ([(0,1,2),(0,3,4)],[(Q(2),Q(0),Q(2))]*5,[0],
         [None,Q(0),Q(0),Q(0),Q(0)]),
        ([(0,1,2),(2,3,4)],[(Q(3),Q(0),Q(3))]*5,[0],[None]*5),
        ([(0,1,2),(3,4)],[(Q(2),Q(0),Q(2))]*5,[0,3],
         [Q(1),Q(2),None,Q(1,2**510+1),Q(2**512+1,2**65+1)]),
        ([],[(Q(1),Q(0),Q(1))]*2,[0,1],[Q(1,2**510+1),Q(2**512+1,2**65+1)]),
    ]
    shared=[(0,1,2),(0,3,4)]
    shared_caps={(0,1):Q(1),(0,2):Q(1),(1,2):Q(1),(0,3):Q(1),(0,4):Q(1),(3,4):Q(1)}
    shared_data=[(Q(1),Q(0),Q(0))]+[(Q(2),Q(0),Q(2))]*4
    assert instance(shared,shared_data,shared_caps,[0],[None,Q(1),Q(2),Q(5),Q(7)],(Q(1,2),Q(1)))==8
    tested+=1
    approx_tests+=2
    for paths,data,roots,fees in cases:
        instance(paths,data,edges(paths),roots,fees,(Q(1,2),Q(1)))
        tested+=1
        approx_tests+=2
    for k in range(54):
        paths=[(0,1,2)]
        n=3
        if k%3==0:
            root=rng.randrange(n)
            paths.append((root,3,4))
            n=5
        elif k%3==1:
            root=rng.randrange(n)
            paths.append((root,3,4,5))
            n=6
        else:
            paths.append((2,3))
            n=4
        roots=[0]
        if k%7==0:
            roots.append(n)
            n+=1
        data=[]
        for v in range(n):
            r=rng.randrange(1,5)
            c=rng.randrange(r+1)
            b=rng.randrange(r-c+1)
            d=rng.randrange(1,5)
            data.append((Q(r,d),Q(c,d),Q(b,d)))
        fees=[None if rng.randrange(4)==0 else Q(rng.randrange(8),rng.randrange(1,6)) for v in range(n)]
        tolerances=(Q(1),) if k<35 else ()
        instance(paths,data,edges(paths),roots,fees,tolerances)
        tested+=1
        approx_tests+=len(tolerances)
    print(f"{tested} independent exact cactus kernels and {approx_tests} FPTAS replays passed")


if __name__=="__main__":
    run()