from fractions import Fraction as Q
from itertools import combinations,product
from pathlib import Path
from runpy import run_path
from random import Random
from directed_oracle import direct

prior=run_path(str(Path(__file__).with_name('bounded-rank-core-check.py')))
Z=Q(0)
graph_plan,signed_affine,normalized_arcs,fmap,simplify,intersection,value,times,plus,has=(
    prior[n] for n in ('graph_plan','signed_affine','normalized_arcs','fmap','simplify','intersection','value','times','plus','has'))

def vertices(rows,beta):
    return {p for sel in combinations(rows,beta) if (p:=intersection(sel,beta)) is not None and has(rows,p)}

def extrema(rows,beta):
    return sorted(p[0] for p in vertices(rows,beta))

def cells(P,net,arcs,beta):
    initial=vertices(P,beta)
    if not initial:
        return
    active=[(P,initial)]
    for (u,v),f in net.items():
        offsets=(Z,arcs.get((u,v),Z)-arcs.get((v,u),Z))
        for k in offsets:
            cut=(*f[:-1],f[-1]-k)
            pool=[]
            for poly,points in active:
                vals=[value(cut,t) for t in points]
                if min(vals)<0<max(vals):
                    for sign in (1,-1):
                        row=(*times(cut[:-1],sign),-sign*cut[-1])
                        region=simplify((*poly,row))
                        new=vertices(region,beta)
                        assert new
                        pool.append((region,new))
                else:
                    pool.append((poly,points))
            active=pool
    yield from active

def core_data(data,arcs):
    und,_,_,parent,order,chords,*_=graph_plan(arcs,len(data))
    answer=signed_affine(data,arcs,und,parent,order,chords)
    if answer is None or answer[1] is None:
        return None
    net,P=answer
    return net,P,len(chords)

def intervals(t,net,arcs):
    for (a,b),f in net.items():
        y=value(f,t)/2
        yield (a,b),(abs(y),min(arcs.get((a,b),Z)-y,arcs.get((b,a),Z)+y))

def read_modes(t,data,arcs,net,modes):
    means=dict(intervals(t,net,arcs))
    q={e:span[0] for e,span in means.items()}
    fee=0
    actual={}
    for v,choices in modes.items():
        lo=sum(bound[0] for e,bound in means.items() if v in e)
        hi=sum(bound[1] for e,bound in means.items() if v in e)
        mu=(data[v][0]+data[v][1])/2
        admitted=[(price,cap) for cap,price in choices if lo<=mu and hi>=mu-cap]
        if not admitted:
            return None
        cost,cap=min(admitted)
        actual[v]=cap
        fee+=cost
        extra=max(Z,mu-cap-lo)
        for e,(a,b) in means.items():
            if v in e:
                jump=min(b-a,extra)
                q[e]=a+jump
                extra-=jump
        assert not extra
    out={}
    for (a,b),x in q.items():
        d=value(net[a,b],t)/2
        out[a,b]=x+d
        out[b,a]=x-d
    for v,(a,b,free,_) in enumerate(data):
        out[v,v]=(a+b)/2-sum(z for e,z in q.items() if v in e)
        assert 0<=out[v,v]<=actual.get(v,free)
    for v,(r,c,*_) in enumerate(data):
        assert sum(x for (a,b),x in out.items() if a==v)==r
        assert sum(x for (a,b),x in out.items() if b==v)==c
    assert all(0<=x<=arcs.get(e,Z) for e,x in out.items() if e[0]!=e[1])
    return fee

def optimizer(data,arcs,modes):
    ready=core_data(data,arcs)
    if ready is None:
        return None,None
    net,P,beta=ready
    best=None
    for cell,points in cells(P,net,arcs,beta):
        pool=set(cell)
        interior=tuple(sum(t[i] for t in points)/len(points) for i in range(beta))
        low_forms={}
        upper_forms={}
        for (a,b),f in net.items():
            low_forms[a,b]=times(f,Q(1,2) if value(f,interior)>=0 else Q(-1,2))
            cap_f=arcs.get((a,b),Z)
            cap_r=arcs.get((b,a),Z)
            left=times(f,Q(-1,2))
            right=times(f,Q(1,2))
            lhs=(*left[:-1],left[-1]+cap_f)
            rhs=(*right[:-1],right[-1]+cap_r)
            upper_forms[a,b]=lhs if value(lhs,interior)<=value(rhs,interior) else rhs
        for v,choices in modes.items():
            lo=(Z,)*(beta+1)
            hi=(Z,)*(beta+1)
            for e in net:
                if v in e:
                    lo=plus(lo,low_forms[e])
                    hi=plus(hi,upper_forms[e])
            mu=(data[v][0]+data[v][1])/2
            pool.add((*lo[:-1],mu-lo[-1]))
            for cap,price in choices:
                pool.add((*times(hi[:-1],-1),hi[-1]+cap-mu))
        for sel in combinations(pool,beta):
            t=intersection(sel,beta)
            if t is None or not has(cell,t):
                continue
            result=read_modes(t,data,arcs,net,modes)
            if result is not None and (best is None or result<best[0]):
                best=result,t
    return best,beta

def unicycle(data,arcs,modes):
    net,P,beta=core_data(data,arcs)
    assert beta==1
    bounds=extrema(P,1)
    if not bounds:
        return None
    breaks={bounds[0],bounds[-1]}
    ranges={}
    for v,options in modes.items():
        incident=[e for e in net if v in e]
        count=len(incident)
        common=[(row[0],*([Z]*count),row[-1]) for row in P]
        mu=(data[v][0]+data[v][1])/2
        for i,(a,b) in enumerate(incident):
            f=times(net[a,b],Q(1,2))
            s=tuple(Q(i==j) for j in range(count))
            for direction,cap in ((f,arcs.get((a,b),Z)),(times(f,-1),arcs.get((b,a),Z))):
                common.append((direction[0],*s,cap-direction[-1]))
                common.append((-direction[0],*times(s,-1),direction[-1]))
        positive=(Q(1),)*count
        local=[]
        for d,fee in options:
            band=((Z,*positive,mu),(Z,*times(positive,-1),d-mu))
            res=fmap((*common,*band),count)
            if res is not None:
                t=extrema(res[0],1)
                if t:
                    local.append((t[0],t[-1],fee))
                    breaks.update((t[0],t[-1]))
        ranges[v]=local
    best=None
    for t in sorted(breaks):
        fees=[min((fee for a,b,fee in local if a<=t<=b),default=None) for local in ranges.values()]
        ans=read_modes((t,),data,arcs,net,modes)
        if any(f is None for f in fees):
            assert ans is None
        else:
            assert ans==sum(fees)
            best=ans if best is None else min(best,ans)
    assert len(breaks)<=2*sum(len(opts) for opts in modes.values())+2
    return best

def compare(data,arcs,modes):
    cap=normalized_arcs(data,arcs)
    assert all(not ({a,b}<=modes.keys()) for a,b in cap)
    for v,(a,b,free,_) in enumerate(data):
        if v not in modes:
            assert free>=min(a,b) and a+b>=sum(x for e,x in cap.items() if v in e)
    expected=None
    for selector in product(*modes.values()):
        fee=sum(c for cap,c in selector)
        instance=list(data)
        for v,(lim,_) in zip(modes,selector):
            a,b,_,_=data[v]
            instance[v]=(a,b,lim,0)
        if direct(instance,cap,()) and (expected is None or fee<expected):
            expected=fee
    best,beta=optimizer(data,cap,modes)
    found=None if best is None else best[0]
    assert found==expected
    netplan=core_data(data,cap)
    if netplan is not None and beta==1:
        assert unicycle(data,cap,modes)==expected
    return best,beta

def controls():
    n=10
    arcs={(i,(i+1)%n):Q(1) for i in range(n)}
    arcs.update({(b,a):v for (a,b),v in tuple(arcs.items())})
    data=[(Q(3),Q(3),Z,Z) if i in (0,4) else (Q(2),Q(2),Q(2),Z) for i in range(n)]
    modes={0:((Z,Z),(Q(1),Q(7,5)),(Q(3),Q(9,5))),4:((Z,Z),(Q(1),Q(2,7)),(Q(3),Q(2,5)))}
    assert compare(data,arcs,modes)==((Q(59,35),(Z,)),1)
    support=((0,1),(1,2),(2,0),(0,3),(3,4),(4,0))
    arcs={e:Q(1) for b in support for e in (b,b[::-1])}
    data=[(Q(4),Q(4),Z,Z)]+[(Q(2),Q(2),Q(2),Z)]*4
    assert compare(data,arcs,{0:((Z,Q(1)),(Q(4),Q(3)))})==((Q(1),(Z,Z)),2)
    arcs={(0,1):Q(1),(1,0):Q(1),(0,2):Q(1),(2,0):Q(1)}
    data=[(Q(1),Q(1),Q(1),Z),(Q(1),Q(1),Z,Z),(Q(1),Q(1),Z,Z)]
    assert not direct(data,arcs,())
    print('long reciprocal run, rank-two singleton optimum, and missing-buffer-bound obstruction passed')

if __name__=='__main__':
    controls()
    templates=[
        ((0,1),(1,2),(2,3),(3,4),(4,0)),
        ((0,1),(1,2),(2,0),(0,3),(3,4),(4,0),(2,5)),
        ((0,1),(1,2),(2,0),(3,4),(4,5),(5,3),(2,3),(3,6)),
        ((0,1),(1,2),(2,3),(3,4)),
    ]
    rng=Random(442128)
    stats=[0,0,0,0]
    for cid in range(84):
        support=templates[cid%len(templates)]
        n=1+max(max(e) for e in support)
        neighbors=[set() for i in range(n)]
        arcs={}
        for a,b in support:
            neighbors[a].add(b)
            neighbors[b].add(a)
            pair=((a,b),(b,a)) if rng.randrange(3) else ((a,b)[::rng.choice((-1,1))],)
            for e in pair:
                arcs[e]=Q(rng.randrange(1,7),rng.randrange(1,5))
        ranked=list(range(n))
        rng.shuffle(ranked)
        S=set()
        for v in ranked:
            if not (neighbors[v]&S) and rng.randrange(4):
                S.add(v)
        row=[Z]*n
        col=[Z]*n
        for (a,b),cap in arcs.items():
            x=Q(rng.randrange(4),3)*cap
            row[a]+=x
            col[b]+=x
        data=[]
        choices={}
        for v,(a,b) in enumerate(zip(row,col)):
            if v not in S:
                free=Q(1)+sum(cap for e,cap in arcs.items() if v in e)
                data.append((a+free,b+free,min(a,b)+free,Z))
            else:
                pad=Q(rng.randrange(5),3)
                choices[v]=tuple((Q(rng.randrange(6),3),Q(rng.randrange(9),rng.randrange(1,7))) for _ in range(3))
                data.append((a+pad,b+pad,Z,Z))
        if cid%19==0:
            v=next(iter(S),0)
            a,b,c,d=data[v]
            data[v]=(a,b+Q(1,9),c,d)
        answer,beta=compare(data,arcs,choices)
        stats[0]+=1
        stats[1]+=answer is not None
        stats[2]+=answer is not None and answer[0]==0
        stats[3]+=answer is not None and answer[0]>0
    print('rational independent-priced cases / feasible / zero / positive',stats)

