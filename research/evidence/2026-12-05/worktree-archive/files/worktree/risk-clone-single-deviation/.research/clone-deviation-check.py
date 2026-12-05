from fractions import Fraction as Q
from itertools import product
from random import Random

def clone_min_cost(row,col,capacity,breaks):
    n=len(row)
    source,sink=2*n,2*n+1
    g=[[] for _ in range(2*n+2)]
    arcs={}
    if sum(row)!=sum(col):
        return None
    def add(a,b,c,w):
        assert c>=0
        at=len(g[a])
        g[a].append([b,len(g[b]),c,w])
        g[b].append([a,at,0,-w])
        return at
    for a in range(n):
        add(source,a,row[a],0)
        add(n+a,sink,col[a],0)
    for (a,b),cap in capacity.items():
        z=min(cap,breaks.get((a,b),cap))
        arcs[a,b]=[(z,add(a,n+b,z,0)),(cap-z,add(a,n+b,cap-z,1))]
    left=sum(row)
    while left:
        prev={}
        distance={source:0}
        for stage in range(len(g)-1):
            changed=False
            for a in range(len(g)):
                if a not in distance:
                    continue
                for i,(b,j,c,w) in enumerate(g[a]):
                    if c>0 and (b not in distance or distance[a]+w<distance[b]):
                        distance[b]=distance[a]+w
                        prev[b]=(a,i)
                        changed=True
            if not changed:
                break
        if sink not in prev:
            return None
        route=[]
        v=sink
        seen=set()
        while v!=source:
            assert v not in seen
            seen.add(v)
            a,i=prev[v]
            route.append((a,i))
            v=a
        amount=min(g[a][i][2] for a,i in route)
        for a,i in route:
            b,j,c,w=g[a][i]
            g[a][i][2]-=amount
            g[b][j][2]+=amount
        left-=amount
    return {(a,b):sum(c-g[a][i][2] for c,i in refs) for (a,b),refs in arcs.items()}

def all_caps(arcs,modes,fn):
    return arcs|{(i,i):fn(cap for cap,fee in choices) for i,choices in enumerate(modes)}

def reconstruct_verify(row,col,arcs,chosen,witness):
    for (a,b),x in witness.items():
        cap=chosen[a][0] if a==b else arcs.get((a,b),0)
        assert 0<=x<=cap
    for v,(a,b) in enumerate(zip(row,col)):
        assert sum(x for (i,j),x in witness.items() if i==v)==a
        assert sum(x for (i,j),x in witness.items() if j==v)==b

def charge_cycles(delta,witness,bounds,n,S0):
    graph={}
    blocked=set()
    for (a,b),z in delta.items():
        if z>0:
            graph[a,n+b]=z
        elif z<0:
            graph[n+b,a]=-z
            if a==b and witness[a,b]==bounds[a,b]:
                blocked.add((n+b,a))
    paid={}
    while graph:
        start=next(iter(graph))[0]
        path=[start]
        while True:
            v=path[-1]
            u=next(b for a,b in graph if a==v)
            if u in path:
                cycle=path[path.index(u):]+[u]
                break
            path.append(u)
        edges=tuple(zip(cycle,cycle[1:]))
        prevent=next(e for e in edges if e in blocked)
        multiplicity=min(graph[e] for e in edges)
        paid[prevent]=paid.get(prevent,0)+multiplicity
        for e in edges:
            graph[e]-=multiplicity
            if not graph[e]:
                del graph[e]
    assert sum(paid.values())<=S0
    assert all(amount <= -delta[a,a] for (b,a),amount in paid.items())


def nearest_audit(row,col,arcs,F0,modes,S0):
    best=None
    count=0
    for chosen in product(*modes):
        bounds=arcs|{(i,i):item[0] for i,item in enumerate(chosen)}
        witness=clone_min_cost(row,col,bounds,F0)
        if witness is None:
            continue
        reconstruct_verify(row,col,arcs,chosen,witness)
        count+=1
        delta={e:witness[e]-F0[e] for e in witness}
        charge_cycles(delta,witness,bounds,len(row),S0)
        for v in range(len(row)):
            for idx in (0,1):
                signed=[z for e,z in delta.items() if e[idx]==v]
                assert sum(max(0,z) for z in signed)<=S0
                assert sum(max(0,-z) for z in signed)<=S0
        fee=sum(item[1] for item in chosen)
        best=fee if best is None else min(best,fee)
    return best,count

def solve(row,col,arcs,modes,F0,S0,bags,bagtree):
    n=len(row)
    N=len(bags)
    owners=[[] for bag in bags]
    for a,b in sorted({tuple(sorted(e)) for e in arcs}):
        owner=next(i for i,bag in enumerate(bags) if a in bag and b in bag)
        owners[owner].append((a,b))
    adj=[[] for _ in bags]
    for i,j in bagtree:
        adj[i].append(j)
        adj[j].append(i)
    for v in range(n):
        containing={i for i in range(N) if v in bags[i]}
        seen=set()
        queue=[min(containing)]
        for i in queue:
            if i not in seen:
                seen.add(i)
                queue.extend(j for j in adj[i] if j in containing and j not in seen)
        assert seen==containing
    def update(table,state,cost,dev,chosen):
        if state not in table or cost<table[state][0]:
            table[state]=(cost,dev,chosen)
    def forget_extend(child,parent,table):
        ret={}
        inds={v:i for i,v in enumerate(child)}
        for state,(cost,dev,modes_chosen) in table.items():
            fees=cost
            delta=dev.copy()
            chosen=modes_chosen.copy()
            for v,(out,inc) in zip(child,state):
                if v in parent:
                    continue
                if out!=inc:
                    break
                d=F0[v,v]-out
                allowed=[p for p in modes[v] if 0<=d<=p[0]]
                if not allowed:
                    break
                item=min(allowed,key=lambda x:x[1])
                fees+=item[1]
                delta[v,v]=-out
                chosen[v]=item
            else:
                key=tuple(state[inds[v]] if v in inds else (0,0) for v in parent)
                update(ret,key,fees,delta,chosen)
        return ret
    join_count=0
    def dfs(i,parent):
        nonlocal join_count
        bag=bags[i]
        table={((0,0),)*len(bag):(0,{},{})}
        for j in adj[i]:
            if j==parent:
                continue
            right=forget_extend(bags[j],bag,dfs(j,i))
            joint={}
            for tx,(cx,dx,mx) in table.items():
                for ty,(cy,dy,my) in right.items():
                    key=tuple((a+c,b+d) for (a,b),(c,d) in zip(tx,ty))
                    if all(abs(z)<=S0 for pair in key for z in pair):
                        assert not dx.keys()&dy.keys()
                        assert not mx.keys()&my.keys()
                        update(joint,key,cx+cy,dx|dy,mx|my)
            table=joint
            join_count+=1
        for a,b in owners[i]:
            ia,ib=bag.index(a),bag.index(b)
            offered=[]
            for u,v in ((a,b),(b,a)):
                y=F0.get((u,v),0)
                cap=arcs.get((u,v),0)
                offered.append(tuple(range(max(-S0,-y),min(S0,cap-y)+1)))
            new={}
            for old,(fee,dev,chosen) in table.items():
                for za,zb in product(*offered):
                    ns=list(old)
                    out,inc=ns[ia]
                    ns[ia]=out+za,inc+zb
                    out,inc=ns[ib]
                    ns[ib]=out+zb,inc+za
                    if all(abs(z)<=S0 for pair in ns for z in pair):
                        update(new,tuple(ns),fee,dev|{(a,b):za,(b,a):zb},chosen)
            table=new
        return table
    root=forget_extend(bags[0],(),dfs(0,None))
    if () not in root:
        return None
    fee,diff,chosen=root[()]
    w={e:F0.get(e,0)+diff.get(e,0) for e in F0.keys()|diff.keys()}
    reconstruct_verify(row,col,arcs,chosen,w)
    assert fee==sum(p[1] for p in chosen.values())
    return fee,w,join_count

def check(row,col,arcs,modes,bags,links):
    maximum=all_caps(arcs,modes,max)
    minimum={(i,i):min(c for c,p in choices) for i,choices in enumerate(modes)}
    F0=clone_min_cost(row,col,maximum,minimum)
    if F0 is None:
        assert nearest_audit(row,col,arcs,{e:0 for e in maximum},modes,0)==(None,0)
        return None,0,0,False
    S0=sum(max(0,F0[e]-c) for e,c in minimum.items())
    assert S0<=sum(max(c for c,p in m)-min(c for c,p in m) for m in modes)
    opt,checked=nearest_audit(row,col,arcs,F0,modes,S0)
    result=solve(row,col,arcs,modes,F0,S0,bags,links)
    assert result is not None and result[0]==opt
    if not S0:
        assert result[0]==sum(min(p for c,p in choices) for choices in modes)
    fee0=sum(min(cost for cap,cost in choices if cap>=F0[i,i]) for i,choices in enumerate(modes))
    return result[0],S0,checked,result[0]<fee0

def controls():
    H=2**160
    arcs={(0,1):2,(1,0):H}
    row=(H+1,H)
    col=(H,H+1)
    modes=(((H-1,0),(H,Q(7,5))),((H-2,0),(H,Q(1,3))))
    assert check(row,col,arcs,modes,((0,1),),())[0:2]==(Q(1,3),1)
    data={
        (0,1):1,(1,0):1,(1,2):1,(2,1):1,(2,0):1,(0,2):1,
        (2,3):1,(3,2):1,(3,4):1,(4,3):1,(4,2):1,(2,4):1,
    }
    modes=(((0,0),(2,1)),)*5
    assert check((1,)*5,(1,)*5,data,modes,((2,), (0,1,2),(2,3,4)),((0,1),(0,2)))[0]==0
    # A baseline tie in S0 can still force a nonzero cheapest-mode correction.
    arcs={(0,1):1,(1,0):1,(0,2):1,(2,0):1}
    size=(1,1,1)
    modes=(((0,0),),((0,0),(1,1)),((0,0),(1,1)))
    baseline=clone_min_cost(size,size,all_caps(arcs,modes,max),{(i,i):0 for i in range(3)})
    costly=next(v for v in (1,2) if baseline[v,v])
    modes=list(modes)
    modes[costly]=((0,0),(1,7))
    assert check(size,size,arcs,modes,((0,), (0,1),(0,2)),((0,1),(0,2)))==(1,1,3,True)
    # Upper-bound-only edge introduction would allow -1 on edge (1,2)
    # and miss the required two-unit diagonal at vertex 0.
    arcs={(i,j):2 for i in range(3) for j in range(3) if i!=j}
    size=(4,1,1)
    modes=(((0,0),(2,Q(5,2))),((0,0),),((0,0),))
    assert check(size,size,arcs,modes,((0,1,2),),())[:2]==(Q(5,2),2)
    print('160-bit asymmetric, nonbipartite width-two join, necessary deviation, and negative-load obstruction controls passed')

if __name__=='__main__':
    controls()
    rng=Random(531873)
    total=[0,0,0,0,0,0]
    topologies=[
        (3,((0,1),(1,2)),((1,), (0,1),(1,2)),((0,1),(0,2))),
        (4,((0,1),(1,2),(2,0),(2,3)),((2,), (0,1,2),(2,3)),((0,1),(0,2))),
        (5,((0,1),(1,2),(2,0),(2,3),(3,4),(4,2)),((2,), (0,1,2),(2,3,4)),((0,1),(0,2))),
        (3,((0,1),), ((),(0,1),(2,)),((0,1),(0,2))),
    ]
    for case in range(160):
        n,support,bags,links=topologies[case%4]
        arcs={}
        row=[0]*n
        col=[0]*n
        for u,v in support:
            for a,b in ((u,v),(v,u)):
                cap=rng.randrange(3)
                if cap:
                    arcs[a,b]=cap
                    x=rng.randrange(cap+1)
                    row[a]+=x
                    col[b]+=x
        modes=[]
        for v in range(n):
            d=rng.randrange(3)
            row[v]+=d
            col[v]+=d
            base=rng.randrange(3)
            options={base,base+1,base+2}
            modes.append(tuple((k,Q(rng.randrange(6),rng.randrange(1,6))) for k in options if rng.randrange(4)) or ((base,Q(1)),))
        if case%19==0:
            col[0]+=1
        fee,radius,modes_count,cheaper=check(row,col,arcs,modes,bags,links)
        total[0]+=1
        total[1]+=fee is not None
        total[2]+=fee is not None and radius>0
        total[3]+=modes_count
        total[4]=max(total[4],radius)
        total[5]+=cheaper
    print('random cases / feasible / positive radius / feasible modes / maximum radius / beats baseline fee',total)

