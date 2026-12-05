from collections import defaultdict,deque
from itertools import combinations,product
from pathlib import Path
from random import Random
from runpy import run_path
api=run_path(str(Path(__file__).with_name('two-binary-attachments-check.py')))
witness,setlist=(api[k] for k in ('witness','setlist'))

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

def network(edges,margin,closed,upper):
    n=len(closed)
    s,t=(0,n) if upper else (n,0)
    arcs=defaultdict(int)
    for (a,b),c in edges.items():
        arcs[a,n+b]+=c; arcs[b,n+a]+=c
    lower=0
    for i,r in enumerate(margin,1):
        x=max(0,r-closed[i])
        arcs[s,i]+=x
        arcs[n+i,t]+=r
        lower+=x
    f0,res=max_flow(2*n,arcs,s,t)
    return 2*n,s,t,lower,f0,res

def linkability(net,copies):
    n,s,t,_,_,res=net
    D=len(copies)
    old=[(u,v) for (u,v),x in res.items() if u!=t for _ in range(min(x,D))]
    slots=[(n+i,s) for i in range(D)]
    exits=[(i,t) for i in copies]
    expanded=(*old,*slots,*exits)
    tail=defaultdict(list)
    for i,(a,b) in enumerate(expanded): tail[a].append(i)
    graph={}
    for i,(a,b) in enumerate(expanded):
        graph[2*i,2*i+1]=1
        for j in tail[b]:
            graph[2*i+1,2*j]=1
    sp,tp=2*len(expanded),2*len(expanded)+1
    for i in range(len(old),len(old)+len(slots)): graph[sp,2*i]=1
    def rank(J):
        finish={(2*(len(old)+len(slots)+j)+1,tp):1 for j in J}
        return max_flow(tp+1,graph|finish,sp,tp)[0]
    return rank

def effective(margin,closed,extra):
    counts=[max(0,min(r,closed[i]+extra[i])-min(r,closed[i])) for i,r in enumerate(margin,1)]
    return tuple(i for i,k in enumerate(counts,1) for _ in range(k))

def check(edges,margin,closed,extra,port_values=None):
    units=effective(margin,closed,extra)
    subsets=setlist(len(units))
    capsum=sum(c for e,c in edges.items() if 0 in e)
    ports=range(capsum+1) if port_values is None else port_values
    directions=[network(edges,margin,closed,s) for s in (True,False)]
    links=[linkability(net,units) for net in directions]
    base=None
    ranks=[{},{}]
    for J in subsets:
        caps=list(closed)
        for j in J: caps[units[j]]+=1
        values=[t for t in ports if witness(edges,(t,*margin),caps) is not None]
        assert values and values==list(range(values[0],values[-1]+1))
        actual=values[-1],-values[0]
        if base is None:
            base=actual
        for i,(net,link) in enumerate(zip(directions,links)):
            n,s,t,offset,f0,res=net
            assert f0-offset==base[i]
            G=defaultdict(int,res)
            for j in J: G[units[j],t]+=1
            gain=max_flow(n,G,s,t)[0]
            got=link(J)
            assert gain==actual[i]-base[i]==got
            ranks[i][J]=got
    for table in ranks:
        good={J for J,r in table.items() if r==len(J)}
        assert all(any((I|{j}) in good for j in J-I) for I,J in product(good,repeat=2) if len(I)<len(J))
    return len(subsets),sum(ranks[0].values()),sum(ranks[1].values())

def controls():
    H=2**160
    edges={(0,1):H,(1,2):2,(1,3):2}
    # Effective paid units four, although the root bridge capacity is binary-large;
    # the adjacent margin bounds the feasible port by four.
    assert check(edges,(4,2,2),(0,0,0,0),(0,0,2,2),range(6))==(16,32,0)
    # With bridge capacity three, the all-enabled set has rank three and every
    # three-element subset is independent, so this is a genuine circuit of size four.
    edges[0,1]=3
    assert check(edges,(4,2,2),(0,0,0,0),(0,0,2,2))==(16,31,0)
    down={(0,4):3,(1,4):3,(1,2):2,(1,3):2}
    assert check(down,(4,2,2,3),(0,0,0,0,0),(0,0,2,2,0))==(16,0,31)
    print('160-bit arc, rank-three circuit, and negative-lower mirror passed')

if __name__=='__main__':
    controls()
    rng=Random(67319438)
    counts=[0,0,0,0,0]
    for j in range(136):
        n=rng.randrange(3,6)
        edges={e:rng.randrange(1,5) for e in combinations(range(n),2) if rng.randrange(4)}
        private=[0]*n
        for (u,v),c in edges.items():
            x=rng.randrange(c+1)
            private[u]+=x; private[v]+=x
        closed=[0]*n; paid=[0]*n
        for i in range(1,n):
            diag=rng.randrange(3)
            private[i]+=diag
            closed[i]=diag+rng.randrange(2)
        for i in rng.sample(range(1,n),rng.choice((2,min(n-1,3)))):
            paid[i]=rng.randrange(1,3)
        subsets,upper,lower=check(edges,tuple(private[1:]),tuple(closed),tuple(paid))
        counts[0]+=1; counts[1]+=subsets; counts[2]+=bool(upper); counts[3]+=bool(lower); counts[4]+=bool(upper and lower)
    print('attachments / unit subsets / nontrivial upper / nontrivial lower / both',counts)

