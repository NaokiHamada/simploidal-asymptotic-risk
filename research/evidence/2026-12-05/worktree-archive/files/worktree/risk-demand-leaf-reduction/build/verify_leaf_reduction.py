from itertools import permutations, combinations
from random import Random
from tools.risk_research.robust_bipartite_evaluation import (
    minimum_half_integral_row_cover,
    verify_half_integral_cover_budget,
)
from tools.risk_research.robust_bounded_cover import minimum_rounded_cover_increments

rng = Random(1203010)
peels = 0
for trial in range(720):
    n=rng.randrange(2,7)
    demands={(rng.randrange(i),i):rng.randrange(1,10)*rng.choice((1,17,10**80)) for i in range(1,n)}
    for e in combinations(range(max(2,n-1)),2):
        if rng.randrange(5)==0:
            demands[e]=rng.randrange(1,10)
    original=demands.copy()
    history=[]
    while True:
        leaf=next(((i,attached[0]) for i in range(n)
                   if len(attached:=[e for e in demands if i in e])==1),None)
        if leaf is None:
            break
        i,edge=leaf
        j=next(v for v in edge if v!=i)
        d=demands[edge]
        history.append((i,j,d,demands.copy()))
        del demands[edge]
        for e in tuple(demands):
            if j in e:
                demands[e]-=d
                if demands[e]<=0:
                    del demands[e]
    twice, matching = minimum_half_integral_row_cover(n,demands)
    for i,j,d,before in reversed(history):
        z=list(twice)
        z[j]+=2*d
        twice=tuple(z)
        matching=(
            *matching,
            *((j,i),) * (not any(u==j for u,v in matching)),
            *((i,j),) * (not any(v==j for u,v in matching)),
        )
        assert verify_half_integral_cover_budget(twice,before,matching)
        peels+=1
    direct, certified = minimum_half_integral_row_cover(n,original)
    assert sum(twice)==sum(direct)
    assert sum(minimum_rounded_cover_increments(twice,original,matching))==sum(minimum_rounded_cover_increments(direct,original,certified))
    optimum=max(sum(original.get((min(i,j),max(i,j)),0) for i,j in enumerate(a)) for a in permutations(range(n)))
    assert optimum==sum(twice)
print("720 exact demand graphs with", peels, "verified matching restorations")

