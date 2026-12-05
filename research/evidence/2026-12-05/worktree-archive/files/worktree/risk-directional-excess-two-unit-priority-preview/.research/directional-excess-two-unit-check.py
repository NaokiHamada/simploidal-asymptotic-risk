from collections import Counter, defaultdict, deque
from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

counts = Counter()

def max_flow(size,arcs,s,t):
    cap=[defaultdict(int) for _ in range(size)]
    for (u,v),x in arcs.items():
        cap[u][v]+=x
        cap[v][u]+=0
    sent=0
    while True:
        start={s:None}
        queue=deque([s])
        while queue and t not in start:
            u=queue.popleft()
            for v,x in cap[u].items():
                if x and v not in start:
                    start[v]=u
                    queue.append(v)
        if t not in start:
            residual={(u,v):x for u,row in enumerate(cap) for v,x in row.items() if x}
            return sent,residual
        route=[]
        v=t
        while v!=s:
            u=start[v]; route.append((u,v)); v=u
        amount=min(cap[u][v] for u,v in route)
        for u,v in route:
            cap[u][v]-=amount
            cap[v][u]+=amount
        sent+=amount

def clone(rows, cols, caps, diagonal):
    n = len(rows)
    if sum(rows) != sum(cols): return None
    src, sink = 2*n, 2*n+1
    network = {(src,i):k for i,k in enumerate(rows)}
    network.update({(n+i,sink):k for i,k in enumerate(cols)})
    cells = caps | {(i,i):k for i,k in enumerate(diagonal)}
    network.update({(i,n+j):c for (i,j),c in cells.items()})
    sent, residual = max_flow(2*n+2,network,src,sink)
    if sent != sum(rows): return None
    return {(i,j):residual.get((n+j,i),0) for i,j in cells}

def shore(margins,caps,diagonal):
    n=len(margins)
    src,sink=2*n,2*n+1
    lowers=[max(0,r-c) for r,c in zip(margins,diagonal)]
    network={(src,i):x for i,x in enumerate(lowers)}
    network.update({(n+i,sink):r for i,r in enumerate(margins)})
    network.update({(i,n+j):c for (i,j),c in caps.items()})
    sent,_=max_flow(2*n+2,network,src,sink)
    return sent == sum(lowers)

def branches(rows, cols, caps):
    n=len(rows)
    pairs=[(i,j,min(caps.get((i,j),0), caps.get((j,i),0)))
           for i,j in combinations(range(n),2) if (i,j) in caps or (j,i) in caps]
    excess=[(i,j,max(0,caps.get((i,j),0)-c)) for u,v,c in pairs for i,j in ((u,v),(v,u))]
    ptr=list(range(n))
    tree=[[] for _ in rows]
    chords=[]
    def root(i):
        while ptr[i]!=i: i=ptr[i]
        return i
    for i,j,c in pairs:
        if not c: continue
        a,b=root(i),root(j)
        if a==b: chords.append((i,j,c))
        else:
            ptr[a]=b
            tree[i].append((j,c))
            tree[j].append((i,c))
    order=[]
    visited=set()
    for v in range(n):
        if v in visited: continue
        q=deque([(v,None,None)])
        visited.add(v)
        while q:
            i,p,c=q.popleft()
            order.append((i,p,c))
            for j,cap in tree[i]:
                if j not in visited:
                    visited.add(j); q.append((j,i,cap))
    for values in product(*(range(1+c) for _,_,c in excess)):
        fixed={(i,j):x for (i,j,_),x in zip(excess,values) if x}
        rr,ss=list(rows),list(cols)
        for (i,j),x in fixed.items():
            rr[i]-=x; ss[j]-=x
        if min(rr+ss)<0: continue
        delta=[a-b for a,b in zip(rr,ss)]
        k=sum(max(0,x) for x in delta)
        for params in product(*(range(-min(k,c),1+min(k,c)) for _,_,c in chords)):
            rem=delta.copy()
            net={(i,j):value for (i,j,c),value in zip(chords,params)}
            for (i,j),x in net.items():
                rem[i]-=x; rem[j]+=x
            for i,p,c in reversed(order):
                x=rem[i]
                if p is None:
                    if x: break
                else:
                    if abs(x)>c: break
                    net[min(i,p),max(i,p)]=x if i<p else -x
                    rem[p]+=x
            else:
                residual={}
                r,s=rr.copy(),ss.copy()
                restore=defaultdict(int,fixed)
                for i,j,c in pairs:
                    x=net.get((i,j),0)
                    u,v=(i,j) if x>=0 else (j,i)
                    d=abs(x)
                    r[u]-=d; s[v]-=d
                    restore[u,v]+=d
                    if c>d: residual[u,v]=residual[v,u]=c-d
                assert r==s
                if min(r)>=0: yield r,residual,restore

def verify(rows,cols,caps,offers,expected=...):
    modes=[(sum(f[v] for f,v in zip(offers,vec)),vec) for vec in product(*offers)]
    all_branches=list(branches(rows,cols,caps))
    true=[]
    got=[]
    for fee,mode in modes:
        reference=clone(rows,cols,caps,mode)
        if reference is not None: true.append(fee)
        feasible=False
        for margin,edges,restore in all_branches:
            diagonal=[min(x,r) for x,r in zip(mode,margin)]
            if not shore(margin,edges,diagonal): continue
            residual=clone(margin,margin,edges,diagonal)
            assert residual is not None
            flow={e:Q(residual.get(e,0)+residual.get(e[::-1],0),2)+restore.get(e,0)
                  for e in set(residual).union(restore)}
            for (i,j),x in flow.items():
                assert 0<=x<=(mode[i] if i==j else caps.get((i,j),0))
            assert [sum(x for (u,_),x in flow.items() if u==i) for i in range(len(mode))]==list(rows)
            assert [sum(x for (_,v),x in flow.items() if v==i) for i in range(len(mode))]==list(cols)
            if any(x.denominator>1 for x in flow.values()): counts["fractional valid lift"]+=1
            feasible=True
        assert feasible==(reference is not None),(rows,cols,caps,mode,all_branches)
        if feasible: got.append(fee)
    assert min(got,default=None)==min(true,default=None)
    if expected is not ...: assert min(got,default=None)==expected
    counts["instances"]+=1
    counts["mode choices"]+=len(modes)
    counts["branch-mode choices"]+=len(modes)*len(all_branches)

triangle = {(0,1):2,(1,0):1,(1,2):1,(2,1):1,(0,2):1,(2,0):1}
verify((2,1,1),(1,2,1),triangle,({0:0},)*3,0)
assert counts["fractional valid lift"]>0
wide = (1<<160)+7
verify((wide,0),(0,wide),{(0,1):wide,(1,0):wide},({0:0},)*2,0)
verify((2,1),(1,2),{(0,1):1,(1,0):1},({0:0,1:Q(1,3),2:Q(2,3)},{0:0,1:Q(1,4)}),Q(7,12))
verify((1,),(0,),{},({0:0,1:0},),None)
rng=Random(120416)
for _ in range(500):
    n=rng.choice((2,3,4))
    caps={}
    for e in combinations(range(n),2):
        c=rng.randrange(3)
        caps[e]=c
        caps[e[::-1]]=c
        if rng.randrange(3)==0: caps[e]+=1
    vals={(i,j):rng.randrange(c+1) for (i,j),c in caps.items()}
    vals.update({(i,i):rng.randrange(4) for i in range(n)})
    rows=tuple(sum(x for (u,_),x in vals.items() if u==i) for i in range(n))
    cols=tuple(sum(x for (_,v),x in vals.items() if v==i) for i in range(n))
    offers=[]
    for i in range(n):
        free=rng.randrange(3)
        p=Q(rng.randrange(8),rng.randrange(1,6))
        levels={free:0,free+2:p}
        if rng.randrange(2): levels[free+1]=p*Q(rng.randrange(5),4)
        offers.append(levels)
    verify(rows,cols,caps,offers)
print(counts)
