from collections import deque
from fractions import Fraction as Q
from itertools import combinations
from math import lcm
from random import Random


def hull(intervals):
    active = [x for x in intervals if x is not None]
    return (min(a for a, _ in active), max(b for _, b in active)) if active else None


def band(lo, hi):
    return (lo, hi) if lo <= hi else None


def has(window, x):
    return window is not None and window[0] <= x <= window[1]


def split(window, lo, hi):
    return band(max(window[0], lo), min(window[1], hi)) if window else None


def merge(left, right):
    result = []
    for k in range(len(left)):
        result.append(hull((left[a][0]+right[k-a][0], left[a][1]+right[k-a][1])
                           for a in range(k+1)
                           if left[a] is not None and right[k-a] is not None))
    return result


def edge(u,v):
    return min(u,v),max(u,v)


def adjacency(nodes, edges):
    return {u:sorted(v for v in nodes if edge(u,v) in edges) for u in nodes}


class Forest:
    def __init__(self, data, fees, edges, nodes, root, parent_cap, limit):
        self.data,self.fees,self.edges = data,fees,edges
        self.adj = adjacency(nodes,edges)
        self.roots,self.tables,self.groups,self.children,self.caps = root,{},{},{},{}

        def visit(u,parent,cap):
            self.caps[u] = cap
            self.children[u] = [v for v in self.adj[u] if v!=parent]
            groups = self.groups[u] = [[(0,0)]*(limit+1)]
            for v in self.children[u]:
                visit(v,u,edges[edge(u,v)])
                groups.append(merge(groups[-1],self.tables[v]))
            self.tables[u] = [hull([self.mode(u,k,False),self.mode(u,k,True)]) for k in range(limit+1)]
        visit(root,None,parent_cap)

    def mode(self,u,k,opened):
        fee = self.fees[u] if opened else 0
        upper,closed,open_lower = self.data[u]
        lower = open_lower if opened else closed
        if lower is None or fee is None or fee>k:
            return None
        active = self.groups[u][-1][k-fee]
        if active is None:
            return None
        return band(max(0,lower-active[1]),min(self.caps[u],upper-active[0]))

    def recover(self,u,k,load):
        opened = next(z for z in (False,True) if has(self.mode(u,k,z),load))
        rem = k-(self.fees[u] if opened else 0)
        upper,closed,lower = self.data[u]
        target = split(self.groups[u][-1][rem],(lower if opened else closed)-load,upper-load)[0]
        chosen,flows = ({u} if opened else set()),{}
        for i in range(len(self.children[u])-1,-1,-1):
            v=self.children[u][i]
            for a in range(rem+1):
                former = self.groups[u][i][a]
                latter = self.tables[v][rem-a]
                if former is None:
                    continue
                pick=split(latter,target-former[1],target-former[0])
                if pick is None:
                    continue
                amount=pick[0]
                sub,arc=self.recover(v,rem-a,amount)
                chosen.update(sub)
                flows.update(arc)
                flows[edge(u,v)]=amount
                target-=amount
                rem=a
                break
            else:
                raise AssertionError("forest reconstruction")
        assert target==0
        return chosen,flows


class Cycle:
    def __init__(self,data,fees,edges,nodes,path,limit):
        self.path,self.limit = path,limit
        self.cut=edge(path[0],path[-1])
        self.cap=edges[self.cut]
        self.tree=edges.copy()
        del self.tree[self.cut]
        self.points={0,self.cap}
        self.rows=[]
        adj=adjacency(nodes,self.tree)

        def collect(u,parent):
            return {u}.union(*(collect(v,u) for v in adj[u] if v!=parent))

        prefix=set()
        for i,u in enumerate(path):
            pendants=[v for v in adj[u] if v not in path]
            group=[(0,0)]*(limit+1)
            extra=set()
            for v in pendants:
                branch=collect(v,u)
                extra |= branch
                f=Forest(data,fees,self.tree,branch,v,self.tree[edge(u,v)],limit)
                group=merge(group,f.tables[v])
            upper,closed,opened = data[u]
            cap=self.cap if i==len(path)-1 else self.tree[edge(u,path[i+1])]
            row={}
            cache={}
            for lower,fee in [(closed,0),(opened,fees[u])]:
                if lower is None or fee is None or fee>limit:
                    continue
                for b,window in enumerate(group[:limit-fee+1]):
                    if window is None:
                        continue
                    L,U=max(0,lower-window[1]),upper-window[0]
                    if L>U:
                        continue
                    if (L,U) not in cache:
                        temp=data.copy()
                        temp[u]=(U,max(0,L-cap),None)
                        f=Forest(temp,fees,self.tree,prefix|{u},path[0],self.cap,limit)
                        cache[L,U]=f.tables[path[0]]
                    for a,domain in enumerate(cache[L,U][:limit-b-fee+1]):
                        if domain is not None:
                            self.points.update(domain)
                            row.setdefault(a+b+fee,[]).append((a,L,U,cap,domain))
            self.rows.append(row)
            prefix |= extra|{u}
        self.points=sorted(self.points)

    def outputs(self,q):
        before=[(q,q)]*(self.limit+1)
        for row in self.rows:
            after=[]
            for k in range(self.limit+1):
                active=[]
                for a,L,U,cap,domain in row.get(k,[]):
                    if has(domain,q):
                        interval=band(max(0,L-before[a][1]),min(cap,U-before[a][0]))
                        assert interval is not None
                        active.append(interval)
                after.append(hull(active))
            before=after
        return before

    def load(self,k,div):
        for q in self.points:
            if (q*div).denominator==1 and has(self.outputs(q)[k],q):
                return q
        for a,b in zip(self.points,self.points[1:]):
            first,last=(a*div)//1+1,-((-b*div)//1)-1
            if first>last or self.outputs(Q(first,div))[k] is None:
                continue
            lo,hi=first,last+1
            while lo<hi:
                mid=(lo+hi)//2
                q=Q(mid,div)
                if q>=self.outputs(q)[k][0]:
                    hi=mid
                else:
                    lo=mid+1
            if lo<=last:
                q=Q(lo,div)
                if has(self.outputs(q)[k],q):
                    return q
        return None


def solve(data,edges,components,fees,limit):
    remaining=limit
    chosen,flows=set(),{}
    for nodes,path in components:
        root=min(nodes)
        if not path:
            f=Forest(data,fees,edges,nodes,root,0,remaining)
            k=next((j for j,v in enumerate(f.tables[root]) if has(v,0)),None)
            if k is None:
                return None
        else:
            cycle=Cycle(data,fees,edges,nodes,path,remaining)
            div=2 if len(path)%2 else 1
            lo,hi=0,remaining
            q=cycle.load(hi,div)
            if q is None:
                return None
            while lo<hi:
                mid=(lo+hi)//2
                candidate=cycle.load(mid,div)
                if candidate is None:
                    lo=mid+1
                else:
                    hi,q=mid,candidate
            k=lo
            temp=data.copy()
            for v in cycle.cut:
                upper,closed,opened=data[v]
                temp[v]=(upper-q,max(0,closed-q),None if opened is None else max(0,opened-q))
            f=Forest(temp,fees,cycle.tree,nodes,root,0,k)
            flows[cycle.cut]=q
        subset,assignment=f.recover(root,k,0)
        assert sum(fees[v] for v in subset)==k
        remaining-=k
        chosen.update(subset)
        flows.update(assignment)
    return chosen,flows


def direct(data,edges,opened):
    n=len(data)
    s,t=2*n,2*n+1
    residual=[dict() for _ in range(2*n+2)]

    def arc(i,j,cap):
        residual[i][j],residual[j][i]=cap,0

    total=sum(upper for upper,_,_ in data)
    for v,(upper,closed,op) in enumerate(data):
        arc(s,v,upper)
        arc(n+v,t,upper)
        arc(v,n+v,upper-(op if v in opened and op is not None else closed))
    for (i,j),cap in edges.items():
        arc(i,n+j,cap)
        arc(j,n+i,cap)
    while total:
        parent={s:s}
        work=deque([s])
        while work and t not in parent:
            i=work.popleft()
            for j,cap in residual[i].items():
                if cap and j not in parent:
                    parent[j]=i
                    work.append(j)
        if t not in parent:
            return False
        path,j=[],t
        while j!=s:
            path.append((parent[j],j))
            j=parent[j]
        delta=min(residual[i][j] for i,j in path)
        for i,j in path:
            residual[i][j]-=delta
            residual[j][i]+=delta
        total-=delta
    return True


def brute(data,edges,fees):
    people=[i for i,p in enumerate(fees) if p is not None]
    return min((sum(fees[i] for i in selected)
                for k in range(len(people)+1) for selected in combinations(people,k)
                if direct(data,edges,selected)),default=None)


def approx(data,edges,parts,fees,eps):
    fee_levels=sorted({p for p in fees if p is not None and p>0})

    def threshold(M):
        return solve(data,edges,parts,[0 if p is not None and p<=M else None for p in fees],0)

    if threshold(fee_levels[-1] if fee_levels else 0) is None:
        return None
    zero=threshold(0)
    if zero is not None:
        return zero
    lo,hi=0,len(fee_levels)-1
    while lo<hi:
        mid=(lo+hi)//2
        if threshold(fee_levels[mid]) is None:
            lo=mid+1
        else:
            hi=mid
    n=len(data)
    U=fee_levels[lo]
    stop=n*U
    H=(2*n)//eps
    best=None
    while True:
        delta=eps*U/(2*n)
        scaled=[None if p is None or p>U else p//delta for p in fees]
        answer=solve(data,edges,parts,scaled,H)
        if answer is not None:
            if best is None or sum(fees[v] for v in answer[0])<sum(fees[v] for v in best[0]):
                best=answer
        if U==stop:
            return best
        U=min(2*U,stop)


def verify(data,edges,parts,fees,tolerances):
    exact=brute(data,edges,fees)
    scale=lcm(*(v.denominator for row in data for v in row if v is not None),
              *(v.denominator for v in edges.values()))
    normal=[tuple(None if v is None else int(v*scale) for v in row) for row in data]
    arc_caps={e:int(v*scale) for e,v in edges.items()}
    for eps in tolerances:
        answer=approx(normal,arc_caps,parts,fees,eps)
        if exact is None:
            assert answer is None
            continue
        assert answer is not None
        subset,flows=answer
        assert exact<=sum(fees[x] for x in subset)<=(1+eps)*exact
        assert set(flows)==set(edges)
        assert all(0<=x<=arc_caps[e] for e,x in flows.items())
        for v,(r,closed,opened) in enumerate(normal):
            load=sum(t for e,t in flows.items() if v in e)
            assert (opened if v in subset else closed)<=load<=r
    integer_fees=[None if p is None else int(p) for p in fees]
    integer_exact=brute(data,edges,integer_fees)
    cap=9
    witness=solve(normal,arc_caps,parts,integer_fees,cap)
    if integer_exact is None or integer_exact>cap:
        assert witness is None
    else:
        assert witness is not None
        assert sum(integer_fees[v] for v in witness[0])==integer_exact
    return exact


def main():
    unit=(Q(1),Q(1),Q(0))
    basic=[unit]*4
    triangle={(0,1):Q(1),(1,2):Q(1),(0,2):Q(1)}
    disconnected=[(set(range(3)),[0,1,2]),({3},[])]
    wide=[None,None,Q(1,2**510+1),Q(2**512+1,2**65+1)]
    inputs=[([],{},[],[]),
            (basic,triangle,disconnected,[None,None,Q(0),Q(0)]),
            (basic,triangle,disconnected,[None,None,Q(1),None]),
            (basic,triangle,disconnected,wide)]
    isolates=[({0},[]),({1},[])]
    # Both local budgets of six fit a cap of nine, yet the sum does not.
    assert solve([unit]*2,{},isolates,[6,6],9) is None
    assert solve([unit]*2,{},isolates,[6,6],12)[0] == {0,1}
    # The first indispensable opening has a positive fee that rounds to zero.
    inputs.append(([unit]*2,{},isolates,[Q(1,2**510+1),Q(2**512+1,2**65+1)]))
    rng=Random(222)
    for _ in range(120):
        count=rng.choice([1,1,2])
        data,fees,edges,parts=[],[],{},[]
        for _ in range(count):
            size=rng.randrange(1,6) if count==1 else rng.randrange(1,5)
            a,z=len(data),len(data)+size
            cycle_size=rng.randrange(3,size+1) if size>=3 and rng.randrange(4) else 0
            cycle=list(range(a,a+cycle_size))
            if cycle:
                for i,j in zip(cycle,cycle[1:]+cycle[:1]):
                    edges[edge(i,j)]=Q(rng.randrange(1,5),rng.randrange(1,4))
            for v in range(a+max(1,cycle_size),z):
                edges[rng.randrange(a,v),v]=Q(rng.randrange(1,5),rng.randrange(1,4))
            for v in range(a,z):
                r=rng.randrange(5)
                c=rng.randrange(r+1)
                d=rng.randrange(c+1)
                den=rng.randrange(1,5)
                data.append((Q(r,den),Q(c,den),Q(d,den)))
                fees.append(None if rng.randrange(4)==0 else Q(rng.randrange(11),rng.randrange(1,6)))
            parts.append((set(range(a,z)),cycle))
        inputs.append((data,edges,parts,fees))
    outcomes=[0,0,0]
    for case in inputs:
        optimum=verify(*case,(Q(1,2),Q(1)))
        outcomes[0 if optimum is None else 1 if optimum==0 else 2]+=1
    print(f"{len(inputs)} exact pseudoforests, two FPTAS tolerances and integer budget kernel: infeasible/zero/positive {outcomes}")


if __name__=="__main__":
    main()
