from collections import defaultdict
from fractions import Fraction as Q
from itertools import combinations, product
from math import prod
from pathlib import Path
from random import Random
from runpy import run_path

root=Path(__file__).resolve().parents[2]
oracle=root/"risk-bounded-cycle-rank-reciprocal-core/.research/directed_oracle.py"
direct=run_path(str(oracle))["direct"]
prior=(root/"risk-r264-cactus-net-components-preview/.research/arbitrary-block-grid-audit.py").read_text(encoding="utf-8-sig")
start=prior.index("source=")
end=prior.index("# A diamond")
body=prior[start:end]
body=body.replace("tree=forest(b,sorted(B,key=lambda e:(-factor[e],e)))",
                  "tree=forest(b,sorted(B,key=lambda e:(-C[e],e)))")
exec(body)

def reciprocal_forest(C,n):
    edges=[]
    for B in block_components(C,n):
        vertices=set().union(*map(set,B))
        if all(sum(v in e for e in B)==2 for v in vertices):
            # Follow the same coherent normalization as on_block.
            u=min(vertices)
            adj={v:sorted(w for e in B if v in e for w in e if w!=v) for v in vertices}
            path=[u,adj[u][0]]
            while True:
                w=next(w for w in adj[path[-1]] if w!=path[-2])
                if w==u: break
                path.append(w)
            edges.extend(tuple(sorted(e)) for e in zip(path,path[1:]))
        else:
            edges.extend(forest(vertices,sorted(B,key=lambda e:(-C[e],e))))
    return edges

def balanced(C,rows,cols):
    seen=set()
    adj=defaultdict(list)
    for u,v in C:
        adj[u].append(v); adj[v].append(u)
    for v in range(len(rows)):
        if v in seen: continue
        q=[v]; seen.add(v)
        for u in q:
            for w in adj[u]:
                if w not in seen:
                    q.append(w); seen.add(w)
        if sum(rows[u]-cols[u] for u in q):
            return False
    return True

def representative_records(cap,R,S):
    pairs=sorted({tuple(sorted(e)) for e,c in cap.items() if c})
    rec={}
    excess={}
    for u,v in pairs:
        a,b=cap.get((u,v),0),cap.get((v,u),0)
        if min(a,b): rec[u,v]=min(a,b)
        if a!=b: excess[(u,v) if a>b else (v,u)]=abs(a-b)
    recforest=reciprocal_forest(rec,len(R))
    original_tree=set(forest(range(len(R)),(*recforest,*(e for e in pairs if e not in rec))))
    chords=tuple(e for e in pairs if e not in original_tree)
    rec_chords=tuple(e for e in chords if e in rec)
    assert set(rec_chords)==set(rec)-set(recforest)
    K=sum(max(0,r-s) for r,s in zip(R,S))
    D=sum(excess.values())
    global_box=prod(d+1 for d in excess.values())*(2*(K+D)+1)**len(rec_chords)
    summed_bound=0
    records=[]
    for branch in product(*(range(d+1) for d in excess.values())):
        r,s=list(R),list(S)
        signed={}
        for (u,v),e in zip(excess,branch):
            r[u]-=e; s[v]-=e
            signed[tuple(sorted((u,v)))]=e if u<v else -e
        Ke=sum(max(0,a-b) for a,b in zip(r,s))
        assert Ke<=K+sum(branch)
        if min(r+s)<0 or not balanced(rec,r,s): continue
        nets,bounds=grid(r,s,rec)
        G=prod(bounds)
        assert G<=(2*Ke+1)**len(rec_chords)
        summed_bound+=G
        for net in nets:
            rr,ss,c=reduce(r,s,rec,net)
            if min(rr)>=0:
                p=tuple(net.get(e,0)+signed.get(e,0) for e in chords)
                records.append((tuple(rr),tuple(ss),c,p))
    assert len(records)<=summed_bound<=global_box
    return records,chords,summed_bound,global_box

def check(cap,R,S,offers):
    records,chords,summed,coarse=representative_records(cap,R,S)
    success=0
    for option in product(*offers):
        old_feasible=direct(list(zip(R,S,option,[0]*len(R))),cap,())
        exists=any(direct(list(zip(r,s,option,[0]*len(R))),c,()) for r,s,c,p in records)
        assert exists==old_feasible,(cap,R,S,option)
        success+=old_feasible
    return success,chords,summed,coarse

# A mixed original basis: one reciprocal chord and one one-way chord.
rec={(0,1):1,(0,2):1,(1,2):1,(2,3):1}
cap=paired(rec)|{(2,0):2,(0,3):1}
R=(2,1,2,1); S=(2,1,1,2)
ordinary={(0,1):1,(1,2):1,(2,0):2,(0,3):1,(3,3):1}
cancelled={e:Q(1,2) for e in paired({(0,1):1,(0,2):1,(1,2):1})}
cancelled[2,0]+=1
cancelled[0,3]=1; cancelled[3,3]=1
for flow in ordinary,cancelled:
    assert tuple(sum(x for (u,v),x in flow.items() if u==i) for i in range(4))==R
    assert tuple(sum(x for (u,v),x in flow.items() if v==i) for i in range(4))==S
    assert all(0<=x<=(cap[u,v] if u!=v else 1) for (u,v),x in flow.items())
records,chords,_,_=representative_records(cap,R,S)
assert chords==((0,2),(0,3))
assert any(p==(-1,1) and direct(list(zip(r,s,(0,0,0,1),(0,)*4)),c,()) for r,s,c,p in records)
print("one-way and reciprocal shifted chords; integral and half-integral lifts exact:", check(cap,R,S,((0,1),)*4))

# Fixed-mode fractional original parameters need not be integer-branch points.
assert direct([(1,1,1,0)]*3,{(0,1):1,(1,2):1,(2,0):1},())
check({(0,1):1,(1,2):1,(2,0):1},(1,)*3,(1,)*3,((0,1),)*3)

rng=Random(120429)
nchecked=nfeas=sharpened=0
for i in range(45):
    rec={(0,1):rng.randrange(1,3),(0,2):rng.randrange(1,3),(1,2):rng.randrange(1,3),(2,3):rng.randrange(1,3)}
    if i%2: rec[0,3]=rng.randrange(1,3)
    cap=paired(rec)
    for u,v in rec:
        e=(u,v) if rng.randrange(2) else (v,u)
        cap[e]+=rng.randrange(2)
    cap[1,3]=rng.randrange(1,3)
    if (0,3) not in rec: cap[0,3]=1
    flow={e:rng.randrange(c+1) for e,c in cap.items()}
    flow.update({(v,v):rng.randrange(2) for v in range(4)})
    R=tuple(sum(x for (u,v),x in flow.items() if u==i) for i in range(4))
    S=tuple(sum(x for (u,v),x in flow.items() if v==i) for i in range(4))
    offers=tuple((0,rng.randrange(1,3)) for _ in range(4))
    good,chords,G,coarse=check(cap,R,S,offers)
    nchecked+=16; nfeas+=good
    sharpened+=G<coarse
print("asymmetric seeded mode checks / feasible / sharper branch-grid cases:",nchecked,nfeas,sharpened)
