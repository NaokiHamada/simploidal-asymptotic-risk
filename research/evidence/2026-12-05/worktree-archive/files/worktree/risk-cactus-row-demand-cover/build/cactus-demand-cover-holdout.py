from itertools import combinations
from random import Random
from tools.risk_research.robust_bipartite_evaluation import minimum_cactus_cover_from_blocks,minimum_half_integral_row_cover

rng=Random(345773)
for _ in range(840):
    blocks=[]
    n=1
    while n<rng.randrange(4,9):
        size=rng.choice([2,2,3,4])
        block=(rng.randrange(n),*range(n,n+size-1))
        blocks.append(block)
        n+=size-1
    demands={}
    for block in blocks:
        pairs=list(zip(block,block[1:]))
        if len(block)>2:pairs.append((block[-1],block[0]))
        demands.update({tuple(sorted(e)):rng.randrange(8) for e in pairs})
    limits=[max((d for e,d in demands.items() if i in e),default=0) for i in range(n)]
    optimum=sum(limits)
    def visit(i,mins,total):
        global optimum
        if total+sum(mins[i:])>=optimum:return
        if i==n:
            optimum=total
            return
        for count in range(mins[i],min(limits[i],optimum-total-sum(mins[i+1:]))+1):
            updated=mins.copy()
            for k in range(i+1,n):
                updated[k]=max(updated[k],demands.get((i,k),0)-count)
            visit(i+1,updated,total+count)
    visit(0,[0]*n,0)
    actual=minimum_cactus_cover_from_blocks(n,demands,blocks)
    assert sum(actual)==optimum
    assert all(actual[i]+actual[j]>=d for (i,j),d in demands.items())
    scaled=minimum_cactus_cover_from_blocks(n,{e:2*d for e,d in demands.items()},blocks)
    assert sum(scaled)==sum(minimum_half_integral_row_cover(n,demands)[0])
print("840 exact cactus comparisons for both integer and half-integral optima")

