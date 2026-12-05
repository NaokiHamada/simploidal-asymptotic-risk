from collections import deque
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path
from directed_oracle import direct

net_oracle=run_path(str(Path(__file__).with_name('hub-cycle-rank-check.py')))
chord_nets=net_oracle['chord_nets']
Z=Q(0)

def clone_witness(arcs,row,col,diag):
    n=len(row)
    source,sink=2*n,2*n+1
    g=[{} for _ in range(2*n+2)]
    originals={}
    if sum(row)!=sum(col):
        return None
    def add(u,v,c):
        assert c>=0 and v not in g[u]
        g[u][v]=c
        g[v][u]=0
    for i in range(n):
        add(source,i,row[i])
        add(n+i,sink,col[i])
    for (a,b),c in (*arcs.items(),*(((i,i),c) for i,c in enumerate(diag))):
        add(a,n+b,c)
        originals[a,b]=c
    while any(g[source].values()):
        prev={source:None}
        queue=deque([source])
        while queue and sink not in prev:
            a=queue.popleft()
            for b,v in g[a].items():
                if b not in prev and v>0:
                    prev[b]=a
                    queue.append(b)
        if sink not in prev:
            return None
        route=[]
        v=sink
        while v!=source:
            u=prev[v]
            route.append((u,v))
            v=u
        offset=min(g[u][v] for u,v in route)
        for u,v in route:
            g[u][v]-=offset
            g[v][u]+=offset
    return {(a,b):c-g[a][n+b] for (a,b),c in originals.items()}

def verify(w,arcs,row,col,caps):
    for (a,b),x in w.items():
        limit=caps[a] if a==b else arcs.get((a,b),Z)
        assert 0<=x<=limit
    for v,(a,b) in enumerate(zip(row,col)):
        assert sum(x for (i,j),x in w.items() if i==v)==a
        assert sum(x for (i,j),x in w.items() if j==v)==b

def block_paths(edges,n):
    adj=[set() for _ in range(n)]
    for a,b in edges:
        adj[a].add(b)
        adj[b].add(a)
    disc={}
    low={}
    stack=[]
    blocks=[]
    def visit(v,p):
        disc[v]=low[v]=len(disc)
        for u in sorted(adj[v]):
            e=tuple(sorted((u,v)))
            if u not in disc:
                stack.append(e)
                visit(u,v)
                low[v]=min(low[v],low[u])
                if low[u]>=disc[v]:
                    block=set()
                    while e not in block:
                        block.add(stack.pop())
                    blocks.append(block)
            elif u!=p and disc[u]<disc[v]:
                low[v]=min(low[v],disc[u])
                stack.append(e)
    components=0
    for v in range(n):
        if v not in disc:
            visit(v,None)
            components+=1
            assert not stack
    beta=len(edges)-n+components
    widest=0
    for block in blocks:
        vertices={v for e in block for v in e}
        rank=len(block)-len(vertices)+1
        assert rank<=beta
        if rank<2:
            continue
        local={v:{b if a==v else a for a,b in block if v in (a,b)} for v in vertices}
        assert min(map(len,local.values()))>=2
        branched={v for v in vertices if len(local[v])>=3}
        used=set()
        inside=set()
        paths=0
        for v in branched:
            for u in local[v]:
                path=(v,u)
                e=tuple(sorted(path))
                if e in used:
                    continue
                used.add(e)
                while path[-1] not in branched:
                    a,b=path[-2:]
                    c,=local[b]-{a}
                    e=tuple(sorted((b,c)))
                    assert b not in inside and e not in used
                    inside.add(b)
                    used.add(e)
                    path=(*path,c)
                paths+=1
        assert used==block
        assert paths<=3*rank-3
        widest=max(widest,paths)
    return beta,widest

def candidates(arcs,row,col):
    pair={tuple(sorted(e)) for e in arcs}
    reciprocal={}
    surplus={}
    for a,b in sorted(pair):
        ca=arcs.get((a,b),0)
        cb=arcs.get((b,a),0)
        cap=min(ca,cb)
        if cap>0:
            reciprocal[a,b]=cap
        if ca!=cb:
            surplus[(a,b) if ca>cb else (b,a)]=abs(ca-cb)
    D=sum(surplus.values())
    K=sum(max(0,r-c) for r,c in zip(row,col))
    beta,_=block_paths(reciprocal,len(row))
    count=0
    if sum(row)!=sum(col):
        return
    for vals in product(*(range(x+1) for x in surplus.values())):
        forward=dict(zip(surplus,vals))
        r=list(row)
        c=list(col)
        for (a,b),x in forward.items():
            r[a]-=x
            c[b]-=x
        if min(r+c)<0:
            continue
        delta=tuple(a-b for a,b in zip(r,c))
        assert sum(max(0,x) for x in delta)<=K+D
        for net in chord_nets(reciprocal,delta):
            count+=1
            fixed=forward.copy()
            red_row=r.copy()
            red_col=c.copy()
            res={}
            for (a,b),z in net.items():
                u,v=(a,b) if z>=0 else (b,a)
                red_row[u]-=abs(z)
                red_col[v]-=abs(z)
                fixed[u,v]=fixed.get((u,v),0)+abs(z)
                avail=reciprocal[a,b]-abs(z)
                if avail:
                    res[a,b]=res[b,a]=avail
            assert red_row==red_col
            if min(red_row)<0:
                continue
            subrank,_=block_paths({e for e in res if e[0]<e[1]},len(row))
            assert subrank<=beta
            yield res,red_row,fixed
    assert count<=2**D*(2*(K+D)+1)**beta

def audit(arcs,row,col,free,add,fees):
    candidates_list=tuple(candidates(arcs,row,col))
    opt=[None,None]
    counts=[0,0,0]
    eligible=[v for v,p in enumerate(fees) if p is not None]
    for bits in product((0,1),repeat=len(eligible)):
        open_set={v for v,b in zip(eligible,bits) if b}
        caps=[a+(b if i in open_set else 0) for i,(a,b) in enumerate(zip(free,add))]
        baseline=direct(list(zip(row,col,caps,(0,)*len(row))),arcs,())
        returned=False
        for symmetric,margin,fixed in candidates_list:
            clipped=[min(a,b) for a,b in zip(caps,margin)]
            shares=clone_witness(symmetric,margin,margin,clipped)
            if shares is None:
                continue
            z={(a,b):Q(x+shares[b,a],2) for (a,b),x in shares.items()}
            for e,x in fixed.items():
                z[e]=z.get(e,0)+x
            verify(z,arcs,row,col,caps)
            witness=clone_witness(arcs,row,col,caps)
            assert witness is not None and all(isinstance(x,int) for x in witness.values())
            verify(witness,arcs,row,col,caps)
            counts[2]+=any(Q(x).denominator>1 for x in z.values())
            returned=True
            break
        assert returned==baseline
        counts[0]+=1
        counts[1]+=baseline
        price=sum(fees[i] for i in open_set)
        for j,allowed in enumerate((baseline,returned)):
            if allowed:
                opt[j]=price if opt[j] is None else min(opt[j],price)
    assert opt[0]==opt[1]
    return opt[0],counts,len(candidates_list)

def controls():
    triangle={(0,1):1,(1,2):1,(2,0):1}
    triangle.update({e[::-1]:v for e,v in tuple(triangle.items())})
    cost,seen,size=audit(triangle,(1,1,1),(1,1,1),(0,)*3,(0,)*3,(None,)*3)
    assert (cost,seen,size)==(0,[1,1,1],1)
    grand=2**90
    directed={(0,1):grand+3,(1,0):grand+3}
    assert audit(directed,(grand+2,5),(2,grand+5),(2,0),(0,grand),(None,Q(7,3)))[0]==Q(7,3)
    separate=triangle|{(3,4):1,(4,3):1}
    assert audit(separate,(5,1,1,2,0),(5,1,1,2,0),(0,)*5,(5,0,0,3,0),(Q(7,3),None,None,Q(1,2),None))[0]==Q(17,6)
    assert audit(separate,(2,1,1,1,1),(1,1,1,2,1),(1,)*5,(5,)*5,(1,)*5)[0] is None
    theta={(0,1),(0,2),(1,2),(0,3),(1,3)}
    assert block_paths(theta,4)==(2,3)
    K4=set(combinations(range(4),2))
    assert block_paths(K4,4)==(3,6)
    print('half-integral triangle, binary forest, disconnected positive/infeasible, theta and K4 controls passed')

if __name__=='__main__':
    from itertools import combinations
    controls()
    rng=Random(733491)
    tally=[0,0,0,0]
    for rep in range(192):
        n=rng.randrange(2,6)
        support=list(combinations(range(n),2))
        rng.shuffle(support)
        support=support[:rng.randrange(min(len(support),n+1)+1)]
        arcs={}
        for a,b in support:
            m=rng.randrange(1,3)
            if rep%3==0 and rng.randrange(3)==0:
                arcs[a,b]=m
                arcs[b,a]=m-1
            else:
                arcs[a,b]=arcs[b,a]=m
        row=[0]*n
        col=[0]*n
        for (a,b),cap in arcs.items():
            units=rng.randrange(cap+1)
            row[a]+=units
            col[b]+=units
        for v in range(n):
            z=rng.randrange(5)
            row[v]+=z
            col[v]+=z
        if rep%13==0:
            row[0]+=1
        free=tuple(rng.randrange(4) for _ in row)
        add=tuple(rng.randrange(3,8) for _ in row)
        fees=tuple(Q(rng.randrange(5),rng.randrange(1,5)) if rng.randrange(5) else None for _ in row)
        opt,counts,size=audit(arcs,row,col,free,add,fees)
        tally[0]+=1
        for i,c in enumerate(counts,1):
            tally[i]+=c
    print('instances / opening modes / feasible modes / half-integral lifts',tally)

