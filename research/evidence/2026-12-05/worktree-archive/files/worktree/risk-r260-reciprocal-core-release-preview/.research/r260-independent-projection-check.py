from fractions import Fraction as Q
from itertools import combinations, product
from pathlib import Path
from random import Random
from runpy import run_path
import sys

reference=Path(__file__).resolve().parents[2]/"risk-bounded-cycle-rank-reciprocal-core/.research"
sys.path.insert(0,str(reference))
old=run_path(str(reference/"bounded-rank-core-check.py"))
direct=run_path(str(reference/"directed_oracle.py"))["direct"]
fmap,restore,intersection,graph_plan,signed_affine,block_rows,has,times,value = (
    old[name] for name in ("fmap","restore","intersection","graph_plan","signed_affine","block_rows","has","times","value")
)

def literal_min(R,S,caps,modes):
    good=[]
    for choice in product(*modes):
        data=tuple((r,s,c,0) for r,s,(c,p) in zip(R,S,choice))
        if direct(data,caps,()):
            good.append(sum(p for c,p in choice))
    return min(good,default=None)

def project_min(R,S,caps,modes):
    n=len(R)
    data=tuple((a,b,0,0) for a,b in zip(R,S))
    support,roots,core,parent,order,chords,children,attached=graph_plan(caps,n)
    dim=len(chords)
    ans=signed_affine(data,caps,support,parent,order,chords)
    if ans is None or ans[1] is None: return None
    net,P=ans
    one={e:times(net[e],Q(1,2) if e in caps else Q(-1,2))
         for e in support if e not in caps or e[::-1] not in caps}
    reciprocal=set(support)-one.keys()
    blocks=[]
    left=set(range(n))
    while left:
        seq=[min(left)]
        left.remove(seq[0])
        for v in seq:
            for a,b in reciprocal:
                u=b if v==a else a if v==b else None
                if u in left:
                    seq.append(u)
                    left.remove(u)
        blocks.append((tuple(seq),tuple(e for e in reciprocal if e[0] in seq)))
    faces=set(P)
    tables=[]
    M=tuple((r+s)/2 for r,s in zip(R,S))
    for vs,es in blocks:
        viable=[]
        for modes_here in product(*(modes[v] for v in vs)):
            states=tuple((p,(M[v]-c,M[v])) for v,(c,p) in zip(vs,modes_here))
            fm=fmap(block_rows(dim,vs,es,caps,one,net,states),len(es))
            if fm is None: continue
            faces.update(fm[0])
            viable.append((sum(p for c,p in modes_here),*fm,modes_here))
        if not viable: return None
        tables.append((vs,es,viable))
    optimum=None
    for rows in combinations(faces,dim):
        t=intersection(rows,dim)
        if t is None or not has(P,t): continue
        accepted=[]
        for vs,es,viable in tables:
            choices=[entry for entry in viable if has(entry[1],t)]
            if not choices: break
            accepted.append((vs,es,min(choices,key=lambda entry:entry[0])))
        else:
            p=sum(choice[0] for vs,es,choice in accepted)
            if optimum is not None and p>=optimum: continue
            loads={e:value(f,t) for e,f in one.items()}
            z={}
            paid_modes={}
            for vs,es,(_,_,trace,chosen) in accepted:
                loads.update(zip(es,restore(t,trace)))
                for v,(c,price) in zip(vs,chosen):
                    paid_modes[v]=(c,price)
            for v,(c,price) in paid_modes.items():
                z[v]=M[v]-sum(q for e,q in loads.items() if v in e)
                assert 0<=z[v]<=c
            witness={(v,v):d for v,d in z.items()}
            for (a,b),q in loads.items():
                y=value(net[a,b],t)
                witness[a,b]=q+y/2
                witness[b,a]=q-y/2
                assert 0<=witness[a,b]<=caps.get((a,b),0)
                assert 0<=witness[b,a]<=caps.get((b,a),0)
            assert tuple(sum(x for (u,v),x in witness.items() if u==i) for i in range(n))==R
            assert tuple(sum(x for (u,v),x in witness.items() if v==i) for i in range(n))==S
            assert sum(price for c,price in paid_modes.values())==p
            optimum=p
    return optimum

def eq(r,s,arcs,modes):
    assert project_min(r,s,arcs,modes)==literal_min(r,s,arcs,modes)

# Rank two with an optimum feasible only at a singleton point.
arcs={(0,1):Q(1,3),(1,2):Q(1,3),(2,0):Q(1,3),
      (0,3):Q(2,5),(3,4):Q(2,5),(4,0):Q(2,5)}
r=(Q(11,15),Q(1,3),Q(1,3),Q(2,5),Q(2,5))
eq(r,r,arcs,(((Q(0),Q(0)),),)*5)
assert project_min(r,r,arcs,(((Q(0),Q(0)),),)*5)==0
# Three cyclic modes with a rational negative fee allowed by the finite-list result.
odd={(u,v):Q(2,3) for u,v in ((0,1),(1,0),(1,2),(2,1),(0,2),(2,0))}
r=(Q(1),Q(1),Q(1))
eq(r,r,odd,(((Q(0),Q(0)),(Q(1,3),Q(-2,7)),(Q(1),Q(1,5))),)*3)

rng=Random(120425)
for j in range(180):
    support=[(0,1),(1,2),(0,2),(0,3),(3,4),(0,4)]
    arcs={}
    for edge in support:
        u,v=edge if rng.randrange(2) else edge[::-1]
        arcs[u,v]=Q(rng.randrange(1,5),rng.randrange(1,5))
        if rng.randrange(2): arcs[v,u]=Q(rng.randrange(1,5),rng.randrange(1,5))
    flow={e:c*rng.choice((Q(0),Q(1,3),Q(1,2),Q(1))) for e,c in arcs.items()}
    flow.update({(v,v):Q(rng.randrange(3),3) for v in range(5)})
    R=tuple(sum(x for (u,v),x in flow.items() if u==i) for i in range(5))
    S=tuple(sum(x for (u,v),x in flow.items() if v==i) for i in range(5))
    modes=[]
    active=set(rng.sample(list(range(5)),2))
    for v in range(5):
        free=Q(rng.randrange(2),3)
        offer=((free,Q(0)),(Q(1,3),Q(rng.randrange(-1,5),5)),(Q(1),Q(1,2)))
        modes.append(offer if v in active else ((free,Q(0)),))
    eq(R,S,arcs,modes)

small=Q(1,(1<<160)+7)
eq((small,small,small,0),(small,small,small,0),
   {(0,1):small,(1,2):small,(2,0):small},(((Q(0),Q(0)),),)*4)

# Finite attached edge forces a purchase. A free tree-only singleton and a
# directed cycle make the case exercise the composition as well as the cap.
arcs={(0,1):Q(1),(1,2):Q(1),(2,0):Q(1),(0,3):Q(1,3),(3,0):Q(1,3)}
data=[(Q(1),Q(1),Q(1),Q(0)) for _ in range(3)]+[(Q(1),Q(1),Q(0),Q(2,3)),(Q(1),Q(1),Q(1),Q(0))]
fees=[None,None,None,2,None]
assert old["audit"](data,arcs,fees)[0]==2
dim,P,margins,net,reserved,caps,one,children,blocks=old["prep"](data,arcs)
assert caps[0,3]==Q(1,3)
assert old["mode_records"](0,children,margins,caps,data,fees,0,Q(1))==( [], [] )
bad_caps=caps|{(0,3):Q(1)}
assert old["mode_records"](0,children,margins,bad_caps,data,fees,0,Q(1))[1]
print("183 rational finite-list exact projections, with rational lift checked; attached 1/3 cap forbids fee 0 and minimum is 2.")
old["controls"]()
