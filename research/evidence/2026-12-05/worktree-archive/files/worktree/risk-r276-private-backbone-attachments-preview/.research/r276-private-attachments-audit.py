from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path

root=Path(__file__).resolve().parents[2]
old=run_path(str(root/"risk-bipartite-backbone-two-binary-attachments/.research/two-binary-attachments-check.py"))
flow=old["witness"]
stats=Counter()

def g5(cost):
    E=((0,1),(0,2),(1,2),(1,3),(2,3))
    got={}
    for bits in product((0,1),repeat=5):
        d=[sum(x for e,x in zip(E,bits) if v in e) for v in range(4)]
        if d[1]!=1 or d[2]!=1 or d[3]>1: continue
        value=sum(p*x for p,x in zip(cost,bits))
        got[d[0]]=min(value,got.get(d[0],value))
    return tuple(got[i] for i in range(3))

def verify_gadget(lower,upper):
    if len(lower)==2:
        p1,p2=lower
        assert 0<=p1<=p2 and g5((0,0,p2,p1,p1))==(p2,p1,0)
    if len(upper)==2:
        q1,q2=upper
        assert 0<=q1<=q2
        if q2<2*q1:
            q1,q2=Q(q1),Q(q2)
            assert g5((q2/2,q2/2,0,q1-q2/2,q1-q2/2))==(0,q1,q2)
            stats["discounted convexity gadget"]+=1
        else:
            values={}
            for a,b in product((0,1),repeat=2):
                x=a*q1+b*(q2-q1)
                values[a+b]=min(values.get(a+b,x),x)
            assert tuple(values[i] for i in range(3))==(0,q1,q2)
            stats["separate edge convexity gadget"]+=1

def attachment(edges,local_r,options):
    L=sum(c for e,c in edges.items() if 0 in e)
    bands={}
    best={}
    for assignment in product(*(range(len(m)) for m in options)):
        caps=tuple(m[i][0] for m,i in zip(options,assignment))
        fee=sum(m[i][1] for m,i in zip(options,assignment))
        support=[]
        for t in range(L+1):
            w=flow(edges,(t,*local_r),(0,*caps))
            if w is not None:
                support.append(t)
                if t not in best or fee<best[t][0]:
                    best[t]=fee,w,caps
        if support:
            assert support==list(range(support[0],support[-1]+1))
            bands[assignment]=(fee,support[0],support[-1])
    if not best:
        stats["ineligible attachment"]+=1
        return {}
    baseline=min(bands,key=lambda e:(bands[e][0],sum(e)))
    p,a,b=bands[baseline]
    a0,b0=min(best),max(best)
    assert set(best)==set(range(a0,b0+1))
    lower=[best[t][0]-p for t in range(a-1,a0-1,-1)]
    upper=[best[t][0]-p for t in range(b+1,b0+1)]
    assert len(lower)<=2 and len(upper)<=2
    assert not any(x<0 for x in (*lower,*upper))
    verify_gadget(lower,upper)
    if all(baseline): stats["forced paid or ineligible baseline"]+=1
    if sum(baseline)==1 and sum(len(t)>1 for t in options)==2:
        stats["positive forced singleton"]+=1
    signatures={}
    for x,y,z in product(range(len(lower)+1),range(b-a+1),range(len(upper)+1)):
        t=a0+x+y+z
        fee=p+([0]+lower)[len(lower)-x]+([0]+upper)[z]
        signatures[t]=min(fee,signatures.get(t,fee))
    assert signatures=={t:fee for t,(fee,*_) in best.items()}
    return best

def compose(c,r,attachments,root_modes):
    # Bipartite backbone is a single edge; any number of attachments may share a root.
    full_edges={(0,1):c}
    all_r=list(r)
    caps_by_site=list(root_modes)
    initial=[]
    for root,edges,local_r,opts in attachments:
        begin=len(all_r)
        names=(root,*range(begin,begin+len(local_r)))
        for (i,j),mass in edges.items():
            full_edges[tuple(sorted((names[i],names[j])))]=mass
        all_r.extend(local_r)
        caps_by_site.extend(opts)
        initial.append((root,names,attachment(edges,local_r,opts)))
    original=[]
    for choices in product(*caps_by_site):
        cos=tuple(c for c,p in choices)
        if flow(full_edges,tuple(all_r),cos) is not None:
            original.append(sum(p for c,p in choices))
    reconstructed=[]
    for t,root_choices,ports in product(range(c+1),product(*root_modes),
                                        product(*(tuple(band) for _,_,band in initial))):
        used=[t,t]
        matched={(0,1):t,(1,0):t}
        price=sum(p for _,p in root_choices)
        allowed=[cap for cap,p in root_choices]+[0]*(len(all_r)-2)
        for tloc,(root,names,band) in zip(ports,initial):
            used[root]+=tloc
            f,w,ds=band[tloc]
            price+=f
            for (i,j),value in w.items():
                if i or j: matched[names[i],names[j]]=value
            for v,cap in zip(names[1:],ds):
                allowed[v]=cap
        if any(not 0<=target-k<=cap for target,k,(cap,p) in zip(r,used,root_choices)):
            continue
        matched.update({(v,v):r[v]-used[v] for v in range(2)})
        assert all(0<=x<=(allowed[u] if u==v else full_edges[tuple(sorted((u,v)))])
                   for (u,v),x in matched.items())
        assert [sum(x for (a,b),x in matched.items() if a==v) for v in range(len(all_r))]==all_r
        assert [sum(x for (a,b),x in matched.items() if b==v) for v in range(len(all_r))]==all_r
        reconstructed.append(price)
    assert min(original,default=None)==min(reconstructed,default=None)
    stats["global composition instances"]+=1
    stats["global composition feasible"]+=bool(original)
    return min(original,default=None)

tri={(0,1):1,(0,2):1,(1,2):1}
closed=((0,0),)
assert compose(1,(2,1),((0,tri,(1,1),(closed,closed)),),(closed,closed))==0
assert compose(1,(2,1),((0,{(0,1):1},(2,),(((0,0),(1,Q(5,3))),)),),(closed,closed))==Q(5,3)
assert compose(1,(2,1),((0,{(0,1):1},(2,),(closed,)),),(closed,closed)) is None
tri2={e:2 for e in tri}
bands=attachment(tri2,(4,2),(((0,0),(2,Q(5,2))),closed))
assert [bands[t][0] for t in range(5)]==[Q(5,2),Q(5,2),0,Q(5,2),Q(5,2)]
verify_gadget([Q(1,3),Q(7,8)],[Q(1,3),Q(7,8)])
verify_gadget([Q(1,3),Q(1,2)],[Q(1,3),Q(1,2)])

# Exact countercontrol for ambiguity about integral free diagonal caps.
star={(0,1):1,(0,2):1}
w=flow(star,(1,1,1),(0,Q(1,2),Q(1,2)))
assert w is not None and w[0,1]==w[0,2]==Q(1,2)
assert flow(star,(1,1,1),(0,0,0)) is None

rng=Random(120504)
for no in range(170):
    attachments=[]
    for j in range(2+(no%5==0)):
        edges={e:rng.randrange(1,3) for e in tri if rng.randrange(5)}
        if not any(0 in e for e in edges): edges[0,1]=1
        local_r=tuple(rng.randrange(4) for _ in range(2))
        frees=[rng.randrange(2),rng.randrange(2)]
        bumps=rng.choice(((0,0),(0,1),(1,1),(2,0),(0,2)))
        opts=tuple(((d,0),(d+inc,Q(rng.randrange(6),rng.randrange(1,5))))
                   if inc else ((d,0),) for d,inc in zip(frees,bumps))
        attachments.append((j%2,edges,local_r,opts))
    root_modes=tuple(((rng.randrange(2),0),(2,Q(rng.randrange(5),rng.randrange(1,5)))) for _ in range(2))
    compose(rng.randrange(1,3),tuple(rng.randrange(5) for _ in range(2)),attachments,root_modes)
print(stats)
