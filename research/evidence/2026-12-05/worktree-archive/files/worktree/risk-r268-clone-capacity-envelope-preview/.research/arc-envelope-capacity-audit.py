from collections import Counter
from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random
from runpy import run_path

root=Path(__file__).resolve().parents[2]
old=run_path(str(root/"risk-private-port-linkability-rank/.research/private-port-rank-check.py"))
max_flow=old["max_flow"]
oracle=root/"risk-bounded-cycle-rank-reciprocal-core/.research/directed_oracle.py"
direct=run_path(str(oracle))["direct"]
stats=Counter()

def solve_envelope(R,S,arcs,diag):
    n=len(R)
    if sum(R)!=sum(S): return None
    cells={(i,i):v for i,v in enumerate(diag)}|arcs
    caps={(i,n+j):c for (i,j),c in cells.items()}
    caps.update({(2*n,i):r for i,r in enumerate(R)})
    caps.update({(n+i,2*n+1):s for i,s in enumerate(S)})
    amount,residual=max_flow(2*n+2,caps,2*n,2*n+1)
    if amount!=sum(R): return None
    return cells,{(i,j):residual.get((n+j,i),0) for i,j in cells}

def arc_max(cells,x,e,n,wrong=None):
    u,v=e
    residual={}
    for (i,j),c in cells.items():
        if (i,j)==e and wrong!="retain_target_reverse": continue
        if wrong=="remove_opposite_original" and (i,j)==(v,u): continue
        if (i,j)!=e:
            residual[i,n+j]=c-x[i,j]
        residual[n+j,i]=x[i,j]
    q,_=max_flow(2*n,residual,n+v,u)
    return x[e]+min(cells[e]-x[e],q)

def fixed_amount(R,S,arcs,diag,e,x):
    u,v=e
    if x>min(R[u],S[v],arcs.get(e,0)): return False
    r,s=list(R),list(S)
    r[u]-=x; s[v]-=x
    data=list(zip(r,s,diag,[0]*len(r)))
    return direct(data,arcs|{e:0},())

def delta(cap):
    return sum(abs(cap.get((u,v),0)-cap.get((v,u),0))
               for u,v in {tuple(sorted(e)) for e in cap})

def trim(R,S,arcs,tiers):
    diag=tuple(max(t) for t in tiers)
    outcome=solve_envelope(R,S,arcs,diag)
    if outcome is None: return None,None
    cells,flow=outcome
    maxima={}
    clipped=arcs.copy()
    for (i,j),c in arcs.items():
        m=arcs.get((j,i),0)
        if c<=m: continue
        exact=arc_max(cells,flow,(i,j),len(R))
        literal=max(x for x in range(min(c,R[i],S[j])+1) if fixed_amount(R,S,arcs,diag,(i,j),x))
        assert exact==literal,(R,S,arcs,diag,(i,j),exact,literal)
        maxima[i,j]=exact
        clipped[i,j]=max(m,exact)
        stats["maxima checked"]+=1
        stats["baseline not maximizing"]+=exact>flow[i,j]
        stats["reciprocal floor active"]+=exact<m
    assert delta(clipped)<=delta(arcs)
    assert {e for e,c in arcs.items() if c and arcs.get(e[::-1],0)}=={
        e for e,c in clipped.items() if c and clipped.get(e[::-1],0)}
    stats["D strictly reduced"]+=delta(clipped)<delta(arcs)
    return clipped,maxima

def check(R,S,arcs,tiers,restrict=None):
    clipped,M=trim(R,S,arcs,tiers)
    for d in product(*tiers):
        if restrict is not None and not restrict(d): continue
        data=list(zip(R,S,d,[0]*len(d)))
        orig=direct(data,arcs,())
        reduced=clipped is not None and direct(data,clipped,())
        assert orig==reduced
        stats["allowed mode comparisons"]+=1
        stats["feasible comparisons"]+=orig
        if clipped is not None:
            for e in M:
                for k in (Q(0),Q(1,2),Q(1),Q(3,2),Q(2)):
                    assert fixed_amount(R,S,arcs,d,e,k)==fixed_amount(R,S,clipped,d,e,k)
                    stats["pinned real arc comparisons"]+=1
    stats["instances"]+=1

# Keeping the target reverse edge yields an invalid increment.
arcs={(0,1):3}
R=(2,1); S=(1,2); diag=(1,1)
cells,x=solve_envelope(R,S,arcs,diag)
assert arc_max(cells,x,(0,1),2)==1
assert arc_max(cells,x,(0,1),2,"retain_target_reverse")==2
check(R,S,arcs,((0,1),)*2)

# An independent reciprocal-pair arc is one of two useful return paths.
arcs={(0,1):4,(1,0):1,(1,2):1,(2,0):1}
R=S=(2,2,1); diag=R
cells,x=solve_envelope(R,S,arcs,diag)
assert x[0,1]==0
assert arc_max(cells,x,(0,1),3)==2
assert arc_max(cells,x,(0,1),3,"remove_opposite_original")==1
check(R,S,arcs,((0,2),(0,2),(0,1)))

# Maximum zero at target, but the reciprocal floor is positive.
wide=(1<<160)+1
arcs={(0,1):wide,(1,0):1,(0,2):1,(2,1):1}
R=S=(1,1,1)
clipped,M=trim(R,S,arcs,((0,),)*3)
assert M[0,1]==0 and clipped[0,1]==clipped[1,0]==1
check(R,S,arcs,((0,),)*3)

# Envelope can maximize a direction even where all allowed joint modes cannot.
R=S=(1,1,1,1)
arcs={(0,1):3,(1,0):1,(0,2):1,(2,0):1,(1,3):1,(3,1):1}
tiers=((0,),(0,),(0,1),(0,1))
clipped,M=trim(R,S,arcs,tiers)
assert M[0,1]==1 and all(not fixed_amount(R,S,arcs,d,(0,1),1)
                         for d in product(*tiers) if sum(d)<=1)
check(R,S,arcs,tiers,lambda d:sum(d)<=1)

# A feasible cap envelope does not certify admissible-mode feasibility.
assert solve_envelope((1,1),(1,1),{},(1,1)) is not None
check((1,1),(1,1),{},((0,1),)*2,lambda d:sum(d)<=1)
check((2,1),(1,2),{},((0,1),)*2)

rng=Random(120501)
for j in range(180):
    n=4
    arcs={(u,v):rng.randrange(1,4) for u,v in product(range(n),repeat=2)
          if u!=v and rng.randrange(3)}
    seed={e:rng.randrange(c+1) for e,c in arcs.items()}
    seed.update({(v,v):rng.randrange(3) for v in range(n)})
    R=[sum(x for (u,v),x in seed.items() if u==t) for t in range(n)]
    S=[sum(x for (u,v),x in seed.items() if v==t) for t in range(n)]
    if j%3==0 and R[0]>0: R[0]-=1; R[3]+=1
    tiers=tuple((rng.randrange(2),rng.randrange(1,4)) for v in range(n))
    check(tuple(R),tuple(S),arcs,tiers,(lambda d:sum(d)<=4) if j%2 else None)
print(stats)
