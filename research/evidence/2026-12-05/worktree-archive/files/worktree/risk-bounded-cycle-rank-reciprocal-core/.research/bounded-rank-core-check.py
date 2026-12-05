from fractions import Fraction as Q
from itertools import combinations,product
from pathlib import Path
from random import Random
from runpy import run_path

base=run_path(str(Path(__file__).with_name('reciprocal-blocks-check.py')))
normalized_arcs,exact,local_fixed,witness_for,intersection=(base[k] for k in ('normalized_arcs','exact','local_fixed','witness_for','intersection'))
Z=Q(0)

def plus(x,y):
    return tuple(a+b for a,b in zip(x,y))

def times(x,c):
    return tuple(c*a for a in x)

def value(f,t):
    return f[-1]+sum(a*b for a,b in zip(f,t))

def simplify(rows):
    tight={}
    for row in rows:
        scale=next((abs(x) for x in row[:-1] if x),None)
        if scale is None:
            if row[-1]<0:
                return None
            continue
        key=tuple(Q(x)/scale for x in row[:-1])
        bound=Q(row[-1])/scale
        tight[key]=min(bound,tight.get(key,bound))
    return tuple((*row,bound) for row,bound in tight.items())

def fmap(rows,count):
    rows=simplify(rows)
    snapshots=[]
    for _ in range(count):
        if rows is None:
            return None
        snapshots.append(rows)
        p=[times(row,1/row[-2]) for row in rows if row[-2]>0]
        n=[times(row,-1/row[-2]) for row in rows if row[-2]<0]
        zero=[(*r[:-2],r[-1]) for r in rows if r[-2]==0]
        linked=(plus(a,b) for a,b in product(p,n))
        rows=simplify((*zero,*((*(r[:-2]),r[-1]) for r in linked)))
    if rows is None:
        return None
    return rows,tuple(snapshots)

def restore(point,snapshots):
    coords=tuple(point)
    for rows in reversed(snapshots):
        bounds={True:[],False:[]}
        for row in rows:
            slope=row[-2]
            rhs=row[-1]-sum(a*b for a,b in zip(row,coords))
            if slope:
                bounds[slope>0].append(rhs/slope)
            else:
                assert rhs>=0
        lower=max(bounds[False])
        upper=min(bounds[True])
        assert lower<=upper
        coords=(*coords,lower)
    return coords[len(point):]

def graph_plan(arcs,n):
    und=tuple(sorted({tuple(sorted(e)) for e in arcs}))
    adj=[set() for _ in range(n)]
    for a,b in und:
        adj[a].add(b)
        adj[b].add(a)
    alive=set(range(n))
    deg=[len(row) for row in adj]
    pending=[a for a in alive if deg[a]<2]
    while pending:
        v=pending.pop()
        if v not in alive:
            continue
        alive.remove(v)
        for u in adj[v]&alive:
            deg[u]-=1
            if deg[u]==1:
                pending.append(u)
    core=tuple(e for e in und if set(e)<=alive)
    parent={}
    forest=set()
    order=[]
    roots=[]
    for v in range(n):
        if v in parent:
            continue
        roots.append(v)
        parent[v]=None
        layer=[v]
        for u in layer:
            order.append(u)
            for a in sorted(adj[u]):
                if a not in parent:
                    parent[a]=u
                    forest.add(tuple(sorted((u,a))))
                    layer.append(a)
    chords=[e for e in und if e not in forest]
    attach={v:[] for v in range(n)}
    anchored={v:None for v in alive}
    for v in (*sorted(alive),*roots):
        if v not in anchored:
            anchored[v]=None
        ptr=[v]
        for a in ptr:
            for b in sorted(adj[a]):
                if b in alive or b in anchored:
                    continue
                anchored[b]=a
                attach[a].append(b)
                ptr.append(b)
    for v in rooted_trees(roots,alive,anchored):
        assert anchored[v] is None
    return und,alive,core,parent,order,tuple(chords),attach,anchored

def rooted_trees(roots,core,anchored):
    return [v for v in anchored if v not in core and anchored[v] is None]

def signed_affine(data,arcs,und,parent,order,chords):
    beta=len(chords)
    balance=[(Z,)*beta+(a-b,) for a,b,*_ in data]
    nets={}
    for i,(a,b) in enumerate(chords):
        f=tuple(Q(j==i) for j in range(beta))+(Z,)
        nets[a,b]=f
        balance[a]=plus(balance[a],times(f,-1))
        balance[b]=plus(balance[b],f)
    for v in reversed(order):
        p=parent[v]
        f=balance[v]
        if p is None:
            if any(f):
                return None
            continue
        a,b=sorted((v,p))
        nets[a,b]=f if v==a else times(f,-1)
        balance[p]=plus(balance[p],f)
    constraints=[]
    for (a,b),f in nets.items():
        constraints.append((*f[:-1],arcs.get((a,b),Z)-f[-1]))
        constraints.append((*times(f[:-1],-1),arcs.get((b,a),Z)+f[-1]))
    return nets,simplify(constraints)

def prep(data,arcs):
    und,roots,core,parent,order,chords,children,attached=graph_plan(arcs,len(data))
    out=signed_affine(data,arcs,und,parent,order,chords)
    if out is None or out[1] is None:
        return None
    net,P=out
    row=[a for a,b,*_ in data]
    col=[b for a,b,*_ in data]
    reserve={}
    treecaps={}
    one={}
    for a,b in und:
        f=net[a,b]
        if (a,b) not in core:
            assert not any(f[:-1])
            if f[-1]<0:
                u,v,amt=b,a,-f[-1]
            else:
                u,v,amt=a,b,f[-1]
            reserve[u,v]=amt
            row[u]-=amt
            col[v]-=amt
            available=min(arcs.get((u,v),Z)-amt,arcs.get((v,u),Z))
            if available<0:
                return None
            treecaps[(a,b) if attached[b]==a else (b,a)]=available
        elif (a,b) not in arcs or (b,a) not in arcs:
            one[a,b]=times(f,Q(1,2) if (a,b) in arcs else Q(-1,2))
    if min(row+col,default=0)<0:
        return None
    assert all(row[v]==col[v] for v in range(len(data)) if v not in roots)
    margins=[(Q(a)+b)/2 for a,b in zip(row,col)]
    reciprocal=set(core)-one.keys()
    blocks=[]
    unassigned=set(roots)
    while unassigned:
        seq=[min(unassigned)]
        unassigned.remove(seq[0])
        for a in seq:
            for x,y in reciprocal:
                b=y if x==a else x if y==a else None
                if b in unassigned:
                    unassigned.remove(b)
                    seq.append(b)
        blocks.append((tuple(seq),tuple(sorted(e for e in reciprocal if e[0] in seq))))
    blocks.extend(((v,),()) for v in rooted_trees((),roots,attached))
    return len(chords),P,margins,net,reserve,treecaps,one,children,blocks

def mode_records(v,children,margins,treecaps,data,fees,budget,root_cap):
    def subtree(x):
        yield x
        for y in children[x]:
            yield from subtree(y)
    eligible=[x for x in subtree(v) if fees[x] is not None]
    records=[]
    for bits in product((0,1),repeat=len(eligible)):
        chosen={x for x,b in zip(eligible,bits) if b}
        fee=sum(fees[x] for x in chosen)
        if fee<=budget:
            trace=local_fixed(v,chosen,children,treecaps,margins,data,root_cap)
            if trace is not None:
                records.append((fee,trace[v],chosen,trace))
    states=[]
    seen=set()
    for b in range(budget+1):
        intervals=sorted(interval for fee,interval,*_ in records if fee<=b)
        if not intervals:
            continue
        l,h=intervals[0]
        for a,z in intervals[1:]:
            assert a<=h
            h=max(h,z)
        if (l,h) not in seen:
            seen.add((l,h))
            states.append((b,(l,h)))
    return records,states

def block_rows(beta,vs,es,arcs,one,net,states):
    count=len(es)
    rows=[]
    for j,(a,b) in enumerate(es):
        half=times(net[a,b],Q(1,2))
        unit=tuple(Q(i==j) for i in range(count))
        for direction,cap in ((half,arcs[a,b]),(times(half,-1),arcs[b,a])):
            rows.append((*direction[:-1],*unit,cap-direction[-1]))
            rows.append((*times(direction[:-1],-1),*times(unit,-1),direction[-1]))
    for v,(_,band) in zip(vs,states):
        f=(Z,)*(beta+1)
        for e,load in one.items():
            if v in e:
                f=plus(f,load)
        adj=tuple(Q(v in e) for e in es)
        rows.append((*f[:-1],*adj,band[1]-f[-1]))
        rows.append((*times(f[:-1],-1),*times(adj,-1),f[-1]-band[0]))
    return rows

def has(rows,t):
    return all(sum(x*y for x,y in zip(t,row))<=row[-1] for row in rows)

def solve(data,arcs,fees,budget):
    arcs=normalized_arcs(data,arcs)
    ready=prep(data,arcs)
    if ready is None:
        return None
    beta,P,M,net,reserve,treecaps,one,children,blocks=ready
    all_records={}
    tables=[]
    faces=set(P)
    core=set(u for e in net for u in e if e in one)
    for vs,es in blocks:
        for e in es:
            core.update(e)
        states=[]
        for v in vs:
            record,branch=mode_records(v,children,M,treecaps,data,fees,budget,M[v] if v in core else Z)
            all_records[v]=record
            states.append(branch)
        valid=[]
        for choice in product(*states):
            fee=sum(x for x,_ in choice)
            if fee>budget:
                continue
            fm=fmap(block_rows(beta,vs,es,arcs,one,net,choice),len(es))
            if fm is not None:
                faces.update(fm[0])
                valid.append((fee,*fm,choice))
        if not valid:
            return None
        tables.append((vs,es,valid))
    champion=None
    points=set()
    for rows in combinations(faces,beta):
        t=intersection(rows,beta)
        if t is not None and t not in points and has(P,t):
            points.add(t)
            picks=[]
            for vs,es,records in tables:
                feasible=[x for x in records if has(x[1],t)]
                if not feasible:
                    break
                picks.append((vs,es,min(feasible,key=lambda x:x[0])))
            else:
                fee=sum(item[2][0] for item in picks)
                if fee>budget or (champion is not None and fee>=champion[0]):
                    continue
                w=reserve.copy()
                q_core={}
                opened=set()
                for vs,es,(_,_,snap,choice) in picks:
                    q_core.update(zip(es,restore(t,snap)))
                    for v,(b,band) in zip(vs,choice):
                        p=sum(x for e,x in q_core.items() if v in e)
                        p+=sum(value(f,t) for e,f in one.items() if v in e)
                        _,_,sites,trace=next(x for x in all_records[v] if x[0]<=b and x[1][0]<=p<=x[1][1])
                        opened.update(sites)
                        augmented={}
                        witness_for(v,p,sites,children,trace,M,data,augmented)
                        for e,x in augmented.items():
                            w[e]=w.get(e,Z)+x
                q_core.update((e,value(f,t)) for e,f in one.items())
                for (a,b),q in q_core.items():
                    d=value(net[a,b],t)/2
                    w[a,b]=q+d
                    w[b,a]=q-d
                assert fee==sum(fees[v] for v in opened)
                for (a,b),x in w.items():
                    cap=data[a][2]+(data[a][3] if a in opened else 0) if a==b else arcs.get((a,b),Z)
                    assert 0<=x<=cap
                for v,(a,b,*_) in enumerate(data):
                    assert sum(x for (i,j),x in w.items() if i==v)==a
                    assert sum(x for (i,j),x in w.items() if j==v)==b
                champion=fee,t,beta,len(faces)
    return champion

def audit(data,arcs,fees):
    expected=exact(data,normalized_arcs(data,arcs),fees)
    budget=sum(x for x in fees if x is not None)
    got=solve(data,arcs,fees,budget)
    assert expected==(None if got is None else got[0])
    if expected:
        assert solve(data,arcs,fees,expected-1) is None
    return got

def controls():
    # Figure-eight, exact singleton in ambient dimension two.
    arcs={(0,1):Q(3),(1,2):Q(3),(2,0):Q(3),(0,3):Q(3),(3,4):Q(3),(4,0):Q(3)}
    r=(Q(5,2),Q(3,2),Q(3,2),Q(1),Q(1))
    data=[(z,z,0,0) for z in r]
    answer=audit(data,arcs,(None,)*5)
    assert answer[:3]==(0,(Q(3,2),Q(1)),2),answer
    # Two triangles joined by a bridge in the actual 2-core; outside attachments are independent.
    arcs={(0,1):Q(3),(1,2):Q(3),(2,0):Q(3),(3,4):Q(3),(4,5):Q(3),(5,3):Q(3),
          (2,3):Q(1),(3,2):Q(2),(2,6):Q(2),(6,2):Q(1),(4,7):Q(1)}
    data=[(Q(1),Q(1),Q(1),Q(1)) for _ in range(8)]
    seen=graph_plan(arcs,8)
    assert seen[1]==set(range(6)) and (2,3) in seen[2]
    assert audit(data,arcs,(1,)*8)[2]==2
    arcs={(0,1):Q(1),(1,2):Q(1),(2,0):Q(1)}
    data=[(Q(r),Q(r),0,paid) for r,paid in ((2,2),(2,2),(1,0))]
    fees=(1,1,None)
    assert audit(data,arcs,fees)[0]==2
    assert solve(data,arcs,fees,1) is None
    detached_tree=[*data,(Q(1),Q(1),0,1)]
    assert audit(detached_tree,arcs,(*fees,1))[0]==3
    assert solve(detached_tree,arcs,(*fees,1),2) is None
    # Three one-way cycles sharing a root, with a single feasible point in dimension three.
    arcs={(0,1):Q(3),(1,2):Q(3),(2,0):Q(3),(0,3):Q(3),(3,4):Q(3),(4,0):Q(3),
          (0,5):Q(3),(5,6):Q(3),(6,0):Q(3)}
    r=tuple(map(Q,('11/4','3/2','3/2','1','1','1/4','1/4')))
    answer=audit([(z,z,0,0) for z in r],arcs,(None,)*7)
    assert answer[:3]==(0,(Q(3,2),Q(1),Q(1,4)),3),answer
    print('ambient-two/three singletons, barbell bridge, and combined one-short budget controls passed')

if __name__=='__main__':
    controls()
    templates=[
        ((0,1),(1,2),(2,0),(0,3),(3,4),(4,0),(2,5)),
        ((0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(2,3),(3,6)),
        ((0,1),(0,2),(2,1),(0,3),(3,1),(2,4)),
        ((0,1),(1,2),(2,3),(3,4)),
    ]
    rng=Random(362614)
    stats=[0,0,0,0]
    for cid in range(78):
        edges=templates[cid%len(templates)]
        n=1+max(max(e) for e in edges)
        raw={}
        for j,e in enumerate(edges):
            seq=(e,e[::-1]) if j==cid%len(edges) or j==len(edges)-1 else (e[::rng.choice((-1,1))],)
            for d in seq:
                raw[d]=Q(rng.randrange(1,9),rng.randrange(1,5))
        row=[Z]*n
        col=[Z]*n
        for (u,v),cap in raw.items():
            x=Q(rng.randrange(3),2)*cap
            row[u]+=x
            col[v]+=x
        data=[(a+d,b+d,Q(rng.randrange(4),3),Q(rng.randrange(4),3))
              for a,b in zip(row,col) for d in (Q(rng.randrange(4),3),)]
        if cid%19==0:
            a,b,c,d=data[0]
            data[0]=(a+Q(1,5),b,c,d)
        if cid%11==0:
            raw[next(iter(raw))]=None
        fees=tuple(rng.choice((0,1,None)) for _ in data)
        got=audit(data,raw,fees)
        stats[0]+=1
        stats[1]+=got is not None
        stats[2]+=got is not None and got[0]==0
        stats[3]+=got is not None and got[0]>0
    print('directed reciprocal core cases / feasible / zero / positive',stats)

