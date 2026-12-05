from fractions import Fraction
from hashlib import sha256
from itertools import combinations,product
from random import Random
from sys import argv
from unittest.mock import patch
from torch_bsf import BezierSpace,SimploidalSet,sampling
from torch_bsf import _robust_bipartite_budget as b,_robust_two_terminal_cover as t

dense={2:(2,3),4:(4,5),6:(6,7),8:(8,9)}
crossing={2:(2,3),4:(4,5),6:(6,7),8:(19,20)}
def source(pairs,remove):
    edges=[(i,17+j) for i,j in product(range(17),repeat=2) if i!=j]
    edges=[e for e in edges if e not in remove]
    n=34
    for i in range(17):
        for width in (3,4):
            first,second=pairs.get(i,(i,17+i)) if width==3 else (i,17+i)
            ports=(first,second,first,second)[:width]
            if width==3 and i in (0,1):
                ports=((0,18)[i],)*3
            nodes=range(n,n+width)
            edges.extend(combinations(nodes,2))
            edges.extend(zip(ports,nodes,strict=True))
            n+=width
    return n,edges

def run(case,seed,limit):
    if case.startswith('dense'):
        omissions={(u,17+(u+2)%17) for u in range(1,16)}
        if case=='dense16':
            omissions.add((3,23))
        ports=dense
    else:
        ports=crossing
        omitted=int(case[5:])
        omissions={(i,17+(i+2)%17) for i in range(1,omitted+1)}
        if omitted==1: omissions={(2,21)}
    n,edges=source(ports,omissions)
    labels=list(range(n))
    if seed is not None: Random(seed).shuffle(labels)
    edges=[(labels[u],labels[v]) for u,v in edges]
    domain=SimploidalSet()
    blocks=[[domain.add_vertex() for _ in range(8)] for _ in range(n)]
    space=BezierSpace.on_set(domain,degree=1)
    charts=[dict.fromkeys(blocks[u]+blocks[v],1) for u,v in edges]
    goal=Fraction(29,32)
    meter=b._ProportionalCutWork(4*len(edges))
    try:
        plan=t._plan_two_terminal_cover(b._adjacency(edges),meter)
    except b._RobustSpecializationUnavailable:
        plan=None
    shared=[]
    original=b._try_two_terminal_tight_cover
    def trace(neighbors,E,spend):
        start=spend.remaining
        reserve=spend.reconstruction_work
        cover=original(neighbors,E,spend)
        shared.append((start,reserve,start-spend.remaining,None if cover is None else tuple(sorted(cover))))
        return cover
    with patch.object(b,'_try_two_terminal_tight_cover',side_effect=trace):
        try:
            result=sampling.minimum_robust_skeleton_risk_counts(space,goal,charts,max_additional_rows=limit)
        except ValueError as err:
            output=(str(err),)
        else:
            assert all(sum(Fraction(1,16*result[space.cell_id(v)]) for v in chart)<=goal for chart in charts)
            output=tuple(result.values())
    print(case,seed,limit,len(edges),4*len(edges)-meter.remaining,type(plan).__name__,sum(output) if isinstance(output[0],int) else output[0],[(*p[:3],len(p[3]) if p[3] else 0) for p in shared],sha256(repr((output,shared)).encode()).hexdigest(),flush=True)
for case in argv[1:]:
    cap=256 if case.startswith('dense') else 257
    for seed in (None,3):
        run(case,seed,cap)
        run(case,seed,cap-1)
