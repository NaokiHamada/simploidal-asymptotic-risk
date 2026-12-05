from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from runpy import run_path
import sys

root=Path(__file__).resolve().parents[2]
snapshot = root.parent / "2026-12-06/legacy-graph-replays/snapshot"
lp = snapshot / "risk-fixed-path-block-scratch"
res=root/"risk-bounded-rank-arbitrary-diagonal-charges/scratch"
sys.path[:0]=[str(lp),str(res)]
kernel=run_path(str(lp/"check_fixed_path_block.py"))
old=run_path(str(res/"arbitrary-diagonal-check.py"))
best_direct=run_path(str(root/"risk-bounded-rank-diagonal-mode-lists/scratch/rank-tiered-check.py"))["direct_opt"]
kernel_bands,Relation=kernel["kernel_bands"],kernel["CachedRelation"]
validate=old["verify"]

def paired(edges):
    return {(u,v):c for e,c in edges.items() for u,v in (e,e[::-1])}

def c_at(levels,b):
    return max((c for c,p in levels if p<=b),default=None)

def theta_attached(first_cap,leaf_cap,wanted):
    r=(3,3,3,2,2,2)
    choices=(((3,0),),((3,0),),((0,0),(1,4),(3,8),(1,7)),
             ((2,0),),((2,0),),((0,0),(1,2),(4,5)))
    paths=((0,2,1),(0,3,1),(0,4,1))
    caps={(0,2):first_cap,(1,2):1,(0,3):1,(1,3):1,(0,4):1,(1,4):1}
    full=caps|{(3,5):leaf_cap}
    assert best_direct(paired(full),r,r,choices)==wanted
    for H in range(wanted+1):
        bands={}
        for i in range(5):
            bands[i]=[]
            for b in range(H+1):
                cap=c_at(choices[i],b)
                assert cap is not None
                if i==3:
                    leaf=c_at(choices[5],b)
                    lower=max(0,r[5]-leaf)
                    bands[i].append((0,r[i]-lower) if lower<=leaf_cap else None)
                else:
                    bands[i].append((max(0,r[i]-cap),r[i]))
        solved=kernel_bands(bands,paths,caps,H,True)
        if H<wanted:
            assert solved is None
            continue
        assert solved is not None
        budgets,loads=solved
        l=max(0,r[5]-c_at(choices[5],budgets[3]))
        loads[3,5]=l
        diagonal=tuple(r[v]-sum(x for e,x in loads.items() if v in e) for v in range(6))
        selected=tuple(min((fee,c) for c,fee in choices[v] if c>=d) for v,d in enumerate(diagonal))
        assert sum(p for p,c in selected)==wanted
        witness=paired(loads)|{(v,v):diag for v,diag in enumerate(diagonal)}
        validate(witness,paired(full),r,r,[c for p,c in selected])

for pc,lc,expected in ((1,1,6),(2,1,2),(1,2,4),(2,2,0)):
    theta_attached(pc,lc,expected)
# Internal path at budget four is feasible only at the cap-bound singleton.
rel=Relation([[None,None,None,None,(2,3)]],(1,1),4)
assert rel.pieces(4)==[(1,1,(0,1),(0,1))]
print("Theta exact + one-short under both cap changes: 6, 2, 4, 0; singleton activation verified.")

R=(3,2); S=(2,3)
arcs={(0,1):2,(1,0):2}
tiers=(((1,0),),((0,0),(1,2),(2,5)))
assert best_direct(arcs,R,S,tiers)==2
plan=tuple(old["candidates"](arcs,R,S))
assert len(plan)==1 and plan[0][0]=={(0,1):1,(1,0):1} and plan[0][1]==[2,2]
assert best_direct(plan[0][0],plan[0][1],plan[0][1],tiers)==2
assert best_direct(arcs,plan[0][1],plan[0][1],tiers)==0
print("Net reservation halves usable edge cap 2→1; ignoring it changes optimum 2→0.")
