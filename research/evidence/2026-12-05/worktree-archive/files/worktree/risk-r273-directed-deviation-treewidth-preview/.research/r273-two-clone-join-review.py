from fractions import Fraction as Q
from pathlib import Path
from random import Random
from runpy import run_path

root=Path(__file__).resolve().parents[2]
src=root/"risk-clone-deviation-treewidth/.research/clone-deviation-check.py"
o=run_path(str(src))
check,caps,baseline_for,solve = (o[n] for n in ("check","all_caps","clone_min_cost","solve"))
bags=((0,1),(0,1,2),(0,1,3))
links=((0,1),(0,2))
R=S=(1,1,1,1)
arcs={(0,2):1,(2,1):1,(0,3):1,(3,1):1,(1,0):1}
levels=(((0,0),),((0,0),),((0,0),(1,1)),((0,0),(1,1)))
base=baseline_for(R,S,caps(arcs,levels,max),{(v,v):0 for v in range(4)})
expensive=next(v for v in (2,3) if base[v,v])
fees=[list(m) for m in levels]
for v in (2,3):
    fees[v][1]=(1,Q(7,3) if v==expensive else Q(2,5))
ret=check(R,S,arcs,fees,bags,links)
assert ret[:2]==(Q(2,5),1) and ret[-1]
opt,witness,joins=solve(R,S,arcs,fees,base,1,bags,links)
assert opt==Q(2,5) and joins==2
lefts=[]
for v in (2,3):
    a=witness[0,v]-base[0,v]
    b=witness[v,1]-base[v,1]
    assert a==b and abs(a)==1
    # At vertex 0 the child's sums are (a,0); at vertex 1 they are (0,a).
    lefts.append(((a,0),(0,b)))
assert all(sum(lefts[j][i][k] for j in range(2))==0 for i in range(2) for k in range(2))
print("Two-vertex genuine join partial clone loads:",lefts,"baseline fee 7/3 → optimum 2/5")

L=2**160+1
R=(L+1,L); S=(L,L+1)
arcs={(0,1):L,(1,0):L}
p,q=Q(1,2**127-1),Q(1,2**127+1)
modes=(((0,0),(1,p)),((0,0),(1,q)))
assert check(R,S,arcs,modes,((0,1),),())[:2]==(p+q,2)
print("161-bit capacities and exact sum of coprime 127/128-bit fee denominators; radius 2.")

rng=Random(120503)
res=[0,0,0,0,0]
for j in range(96):
    arcs={}
    for a,b in ((0,1),(0,2),(1,2),(0,3),(1,3)):
        for e in ((a,b),(b,a)):
            C=rng.randrange(3)
            if C: arcs[e]=C
    flow={e:rng.randrange(c+1) for e,c in arcs.items()}
    flow.update({(v,v):rng.randrange(3) for v in range(4)})
    R=tuple(sum(x for (u,v),x in flow.items() if u==t) for t in range(4))
    S=tuple(sum(x for (u,v),x in flow.items() if v==t) for t in range(4))
    modes=tuple(tuple((rng.randrange(3),Q(rng.randrange(5),rng.randrange(1,5))) for _ in range(3))
                for v in range(4))
    fee,S0,checked,improved=check(R,S,arcs,modes,bags,links)
    res[0]+=1
    res[1]+=fee is not None
    res[2]+=S0>0
    res[3]+=checked
    res[4]+=improved
print("Two-vertex join: cases / feasible / positive radius / audited feasible modes / baseline fee improved:",res)
