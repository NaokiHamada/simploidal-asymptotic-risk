from fractions import Fraction as Q
from itertools import combinations, product
from random import Random
from runpy import run_path
from pathlib import Path

one=run_path(str(Path(__file__).with_name('one-way-cycle-check.py')))
Z=Q(0)
normalized_arcs,exact,local_fixed,witness_for,eval_at=(one[k] for k in ('normalized_arcs','exact','local_fixed','witness_for','eval_at'))

def decomposition(data,arcs,cycle,tree):
    rem=[a-b for a,b,*_ in data]
    if sum(rem):
        return
    children={i:[] for i in range(len(data))}
    fixed={}
    reciprocal={}
    # Fixtures list the attached tree from parent to child in topological order.
    for p,v in reversed(tree):
        children[p].append(v)
        net=rem[v]
        rem[p]+=net
        a,b=(v,p) if net>=0 else (p,v)
        if abs(net)>arcs.get((a,b),Z):
            return
        fixed[a,b]=(0,abs(net))
        reciprocal[p,v]=min(arcs.get((a,b),Z)-abs(net),arcs.get((b,a),Z))
    edges=tuple(zip(cycle,(*cycle[1:],cycle[0])))
    offset=Z
    net_intercepts={}
    for u,v in edges:
        if u!=cycle[0]:
            offset+=rem[u]
        net_intercepts[u,v]=offset
    lo=max(-arcs.get((v,u),Z)-net_intercepts[u,v] for u,v in edges)
    hi=min(arcs.get((u,v),Z)-net_intercepts[u,v] for u,v in edges)
    if lo>hi:
        return
    breaks=sorted({lo,hi}|{-b for b in net_intercepts.values() if lo<-b<hi})
    intervals=list(zip(breaks,breaks[1:])) or [(lo,hi)]
    supported=tuple((u,v) for u,v in edges if (u,v) in arcs and (v,u) in arcs)
    components=[]
    seen=set()
    for v in cycle:
        if v in seen:
            continue
        block={v}
        while True:
            nxt=set(block)
            for a,b in supported:
                if a in block or b in block:
                    nxt.update((a,b))
            if nxt==block:
                break
            block=nxt
        components.append((tuple(sorted(block)),tuple(e for e in supported if e[0] in block)))
        seen.update(block)
    for low,high in intervals:
        midpoint=(low+high)/2
        reserve=fixed.copy()
        cycle_caps={}
        for (u,v),b in net_intercepts.items():
            if midpoint+b>=0:
                reserve[u,v]=(1,b)
                cap1=(arcs.get((u,v),Z)-b,-1)
                cap2=(arcs.get((v,u),Z),0)
            else:
                reserve[v,u]=(-1,-b)
                cap1=(arcs.get((u,v),Z),0)
                cap2=(arcs.get((v,u),Z)+b,1)
            # (cap intercept, cap slope)
            cycle_caps[u,v]=(cap1,cap2)
        r=[(0,a) for a,b,*_ in data]
        c=[(0,b) for a,b,*_ in data]
        for (u,v),(a,b) in reserve.items():
            r[u]=(r[u][0]-a,r[u][1]-b)
            c[v]=(c[v][0]-a,c[v][1]-b)
        assert all(eval_at(a,t)==eval_at(b,t) for a,b in zip(r,c) for t in (low,high))
        for a,b in r:
            if a>0:
                low=max(low,-b/a)
            elif a<0:
                high=min(high,-b/a)
            elif b<0:
                high=low-1
        if low<=high:
            yield low,high,r,cycle_caps,reserve,reciprocal,children,components

def intersection(rows,dim):
    a=[list(map(Q,r)) for r in rows]
    for j in range(dim):
        p=next((i for i in range(j,dim) if a[i][j]),None)
        if p is None:
            return None
        a[j],a[p]=a[p],a[j]
        k=a[j][j]
        a[j]=[x/k for x in a[j]]
        for i in range(dim):
            if i!=j and a[i][j]:
                ratio=a[i][j]
                a[i]=[x-ratio*y for x,y in zip(a[i],a[j])]
    return tuple(row[-1] for row in a)

def project(low,high,r,M,edge_caps,edges,bands):
    dim=len(edges)+1
    rows=[]
    def ine(t,loads,cap):
        row=(t,*loads,cap)
        rows.append(row)
    size=len(edges)
    ine(1,[0]*size,high)
    ine(-1,[0]*size,-low)
    for j,e in enumerate(edges):
        unit=[int(i==j) for i in range(size)]
        ine(0,[-x for x in unit],0)
        for constant,slope in edge_caps[e]:
            ine(-slope,unit,constant)
    for v,(l,u) in bands.items():
        a,b=r[v]
        inc=[int(v in edge) for edge in edges]
        ine(-a,inc,u-M[v]+b)
        ine(a,[-i for i in inc],-l+M[v]-b)
    lo=hi=None
    for tight in combinations(rows,dim):
        x=intersection(tight,dim)
        if x is None or any(sum(a*b for a,b in zip(row,x))>row[-1] for row in rows):
            continue
        if lo is None or x[0]<lo[0]:
            lo=x
        if hi is None or x[0]>hi[0]:
            hi=x
    return None if lo is None else (lo,hi)

def solve(data,arcs,cycle,tree,fees,budget):
    arcs=normalized_arcs(data,arcs)
    champion=None
    for low,high,r,caps,reserve,treecaps,children,components in decomposition(data,arcs,cycle,tree):
        M=[max(eval_at(f,low),eval_at(f,high)) for f in r]
        fixed={}
        choices={}
        def subtree(v):
            return [v]+[w for u in children[v] for w in subtree(u)]
        for v in cycle:
            sites=[u for u in subtree(v) if fees[u] is not None]
            fixed[v]=[]
            choices[v]=[]
            for bits in product((0,1),repeat=len(sites)):
                opened={u for u,b in zip(sites,bits) if b}
                price=sum(fees[u] for u in opened)
                if price<=budget:
                    trace=local_fixed(v,opened,children,treecaps,M,data,M[v])
                    if trace is not None:
                        fixed[v].append((price,trace[v],opened,trace))
            emitted=set()
            for b in range(budget+1):
                compatible=sorted(interval for price,interval,*_ in fixed[v] if price<=b)
                if not compatible:
                    continue
                l,u=compatible[0]
                for x,y in compatible[1:]:
                    assert x<=u
                    u=max(u,y)
                if (l,u) not in emitted:
                    choices[v].append((b,(l,u)))
                    emitted.add((l,u))
        breaks={low,high}
        blocks=[]
        for vertices,edges in components:
            valid=[]
            for state in product(*(choices[v] for v in vertices)):
                price=sum(b for b,_ in state)
                if price>budget:
                    continue
                box={v:band for v,(_,band) in zip(vertices,state)}
                interval=project(low,high,r,M,caps,edges,box)
                if interval is not None:
                    lo,hi=interval
                    breaks.update((lo[0],hi[0]))
                    valid.append((price,lo,hi,tuple(b for b,_ in state)))
            if not valid:
                break
            blocks.append((vertices,edges,valid))
        else:
            for t in list(breaks)+[(a+b)/2 for a,b in zip(sorted(breaks),sorted(breaks)[1:])]:
                picks=[]
                for vertices,edges,valid in blocks:
                    admitted=[x for x in valid if x[1][0]<=t<=x[2][0]]
                    if not admitted:
                        break
                    picks.append((vertices,edges,min(admitted,key=lambda x:x[0])))
                else:
                    price=sum(x[2][0] for x in picks)
                    if price>budget or (champion is not None and price>=champion[0]):
                        continue
                    w={}
                    opened=set()
                    for vertices,edges,(_,lo,hi,state) in picks:
                        theta=(t-lo[0])/(hi[0]-lo[0]) if hi[0]!=lo[0] else Z
                        for e,l,u in zip(edges,lo[1:],hi[1:]):
                            w[e]=w[e[::-1]]=l+theta*(u-l)
                        for v,b in zip(vertices,state):
                            p=M[v]-eval_at(r[v],t)+sum(w[e] for e in edges if v in e)
                            _,_,sites,trace=next(x for x in fixed[v] if x[0]<=b and x[1][0]<=p<=x[1][1])
                            opened.update(sites)
                            witness_for(v,p,sites,children,trace,M,data,w)
                    for e,f in reserve.items():
                        w[e]=w.get(e,Z)+eval_at(f,t)
                    assert sum(fees[i] for i in opened)==price
                    for (a,b),x in w.items():
                        cap=data[a][2]+(data[a][3] if a in opened else 0) if a==b else arcs.get((a,b),Z)
                        assert 0<=x<=cap
                    for v,(a,b,*_) in enumerate(data):
                        assert sum(x for (i,j),x in w.items() if i==v)==a
                        assert sum(x for (i,j),x in w.items() if j==v)==b
                    champion=(price,t,max(len(vs) for vs,_,_ in blocks))
    return champion

def compare(data,arcs,cycle,tree,fees):
    budget=sum(f for f in fees if f is not None)
    baseline=exact(data,normalized_arcs(data,arcs),fees)
    answer=solve(data,arcs,cycle,tree,fees,budget)
    assert baseline==(None if answer is None else answer[0])
    if baseline:
        assert solve(data,arcs,cycle,tree,fees,baseline-1) is None
    return answer

def modes(q,patterns):
    order=tuple(range(q))
    arcs={(i,(i+1)%q):Q(1) for i in order}
    arcs.update({((i+1)%q,i):Q(1) for i in patterns})
    data=[(Q(1),Q(1),Z,Q(1)) for i in order]
    return compare(data,arcs,order,(),tuple(1 for i in order))

if __name__=='__main__':
    for q, reciprocal, width in ((3,(0,),2),(8,(0,2,4,6),2),(5,(0,1),3),(3,(0,1,2),3)):
        assert modes(q,reciprocal)[2]==width
    print('single reciprocal, four separated, run of two, wholly reciprocal triangle controls passed')
    rng=Random(178382)
    counts=[0,0,0,0]
    for cid in range(82):
        q=rng.randrange(3,6)
        n=q+rng.randrange(3)
        cycle=tuple(range(q))
        tree=tuple((rng.randrange(v),v) for v in range(q,n))
        arcs={}
        indices=rng.sample(range(q),rng.randrange(1,3))
        for i,e in enumerate(zip(cycle,(*cycle[1:],cycle[0]))):
            if i in indices:
                arcs[e]=Q(rng.randrange(1,6),rng.randrange(1,4))
                arcs[e[::-1]]=Q(rng.randrange(1,6),rng.randrange(1,4))
            else:
                arcs[e[::rng.choice((-1,1))]]=Q(rng.randrange(1,6),rng.randrange(1,4))
        for e in tree:
            for direction in (e,e[::-1]):
                arcs[direction]=Q(rng.randrange(1,6),rng.randrange(1,4))
        r=[Z]*n
        c=[Z]*n
        for (a,b),cap in arcs.items():
            x=Q(rng.randrange(4),3)*cap
            r[a]+=x
            c[b]+=x
        if cid%11==0:
            arcs[next(iter(arcs))]=None
        data=[]
        for a,b in zip(r,c):
            x=Q(rng.randrange(4),3)
            data.append((a+x,b+x,Q(rng.randrange(4),3),Q(rng.randrange(1,4),3)))
        if cid%19==0:
            a,b,free,paid=data[0]
            data[0]=(a+Q(1,7),b,free,paid)
        fees=tuple(rng.choice((0,1,2,None)) for i in range(n))
        answer=compare(data,arcs,cycle,tree,fees)
        counts[0]+=1
        counts[1]+=answer is not None
        counts[2]+=answer is not None and answer[0]==0
        counts[3]+=answer is not None and answer[0]>0
    print('rational reciprocal block cases / feasible / zero / positive',counts)

