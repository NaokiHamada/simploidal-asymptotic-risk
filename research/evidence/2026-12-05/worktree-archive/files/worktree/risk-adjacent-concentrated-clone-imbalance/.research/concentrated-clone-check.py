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

def mode_compare(rows, cols, cap, offers, *, expected=None, bypass=False, K=1):
    size=len(rows)
    assert tuple(r-c for r,c in zip(rows,cols))==(K,0,-K)+(0,)*(size-3)
    s,t=0,2
    fixed_rows=tuple(r-K*(i==s) for i,r in enumerate(rows))
    fixed_cols=tuple(c-K*(i==t) for i,c in enumerate(cols))
    reduced=cap|{(s,t):cap[s,t]-K,(t,s):cap[t,s]-K}
    assert fixed_rows==fixed_cols
    minima = [[],[]]
    for mode in product(*offers):
        compares=[clone(rows,cols,cap,mode),clone(fixed_rows,fixed_cols,reduced,mode) if cap[s,t]>=K else None]
        if not bypass:
            assert (compares[0] is None)==(compares[1] is None)
        fee=sum(f[v] for f,v in zip(offers,mode))
        for k,flow in enumerate(compares):
            if flow is None: continue
            minima[k].append(fee)
            if k:
                lifted=flow|{(s,t):flow[s,t]+K}
                assert all(0<=x<=(mode[i] if i==j else cap[i,j]) for (i,j),x in lifted.items())
                assert [sum(x for (u,_),x in lifted.items() if u==i) for i in range(size)]==list(rows)
                assert [sum(x for (_,v),x in lifted.items() if v==i) for i in range(size)]==list(cols)
        counts["mode comparisons"]+=1
        if compares[0] is not None: counts["feasible original modes"]+=1
    if expected is not None:
        assert tuple(min(fees,default=None) for fees in minima)==expected
    counts["attachments"]+=1

def calculate_clone(directed, size):
    return (tuple(sum(v for (a,_),v in directed.items() if a==i) for i in range(size)),
            tuple(sum(v for (_,b),v in directed.items() if b==i) for i in range(size)))

def reciprocal(edges):
    return {(u,v):x for (a,b),x in edges.items() for u,v in ((a,b),(b,a))}

def relocate(cap, seed, paths, buffer, size):
    s,t=0,2
    before=calculate_clone(seed,size)
    mean={e:Q(seed.get(e,0)+seed.get(e[::-1],0),2) for e in cap}
    net={e:seed.get(e,0)-seed.get(e[::-1],0) for e in cap}
    diagonal=[seed[v,v] for v in range(size)]
    old_p=net[s,t]
    for path,q in paths:
        for _ in range(q):
            p=net[s,t]
            net[s,t]+=1
            net[t,s]-=1
            new_bound=Q(p+1,2)
            direct_mean=mean[s,t]
            change=(1 if direct_mean<new_bound else -1 if direct_mean>cap[s,t]-new_bound else 0)
            counts[("movement",len(path)%2,change,p>0)]+=1
            mean[s,t]=mean[t,s]=direct_mean+Q(change,2)
            for i,e in enumerate(zip(path,path[1:])):
                net[e]-=1
                net[e[::-1]]+=1
                mean[e]-=Q(change*(-1)**i,2)
                mean[e[::-1]]=mean[e]
            if len(path)%2:
                assert buffer
                diagonal[t]-=change
            flow={e:mean[e]+Q(net[e],2) for e in cap}|{(i,i):d for i,d in enumerate(diagonal)}
            assert calculate_clone(flow,size)==before
            assert all(0<=flow[e]<=c for e,c in cap.items())
            assert all(0<=x<=min(before[0][i],before[1][i]) for i,x in enumerate(diagonal))
    assert net[s,t] == before[0][s]-before[1][s]
    assert net[s,t] == old_p+sum(q for _,q in paths)
    assert all(not x for e,x in net.items() if e not in ((s,t),(t,s)))

square=reciprocal({(0,1):1,(1,3):1,(2,3):1,(0,2):1})
mode_compare((3,2,1,2),(1,2,3,2),square,({1:0},)*4,expected=(0,None),bypass=True,K=2)
wide=(1<<160)+1
mode_compare((wide+1,wide,1,wide),(1,wide,wide+1,wide),
             reciprocal({(0,2):wide,(0,1):wide,(1,3):wide,(2,3):wide}),
             ({1:0},{0:0},{1:0},{0:0}),expected=(0,0),K=wide)

rng=Random(120418)
for i in range(360):
    buffered=bool(i%2)
    size=6
    paths=[(0,1,2),(0,3,2),(0,4,5,2)] if buffered else [(0,1,3,2),(0,4,5,2)]
    uses=[rng.randrange(1,4) for _ in paths]
    p=rng.randrange(3)
    K=sum(uses)+p
    capacity=K+rng.randrange(3)
    caps={(0,2):capacity}
    seeded={(0,2):p}
    for path,use in zip(paths,uses):
        for a,b in zip(path,path[1:]):
            caps[min(a,b),max(a,b)]=use+rng.randrange(3)
            seeded[a,b]=use
    caps=reciprocal(caps)
    low_or_high=(i//2)%3
    direct_base=(0 if low_or_high==0 else capacity-p if low_or_high==1 else rng.randrange(capacity-p+1))
    seed={(0,2):p+direct_base,(2,0):direct_base}
    for a,b in caps:
        if a>=b or (a,b)==(0,2): continue
        net=seeded.get((a,b),0)-seeded.get((b,a),0)
        shared=rng.randrange(caps[a,b]-abs(net)+1)
        seed[a,b],seed[b,a] = shared+max(0,net),shared+max(0,-net)
    seed.update({(v,v):rng.randrange(3) for v in range(size)})
    rows,cols=calculate_clone(seed,size)
    if buffered:
        incidence=sum(c for (a,b),c in caps.items() if b==2 and a!=0)
        seed[2,2]+=max(0,incidence-min(rows[2],cols[2]))
        rows,cols=calculate_clone(seed,size)
    relocate(caps,seed,list(zip(paths,uses)),buffered,size)
    offers=[]
    priced=set(rng.sample([0,1,3,4,5],3))
    for v in range(size):
        if buffered and v==2:
            offers.append({min(rows[2],cols[2]):0})
        elif v in priced:
            p=Q(rng.randrange(8),rng.randrange(1,5))
            cap=seed[v,v]
            offers.append({cap:0,cap+1:p/2,cap+2:p} if i%3 else {cap:0,cap+2:p})
        else:
            offers.append({rng.randrange(3):0})
    mode_compare(rows,cols,caps,offers,K=K)
print(counts)
