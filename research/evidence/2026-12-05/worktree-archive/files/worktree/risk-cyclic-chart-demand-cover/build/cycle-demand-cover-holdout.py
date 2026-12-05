from itertools import combinations
from random import Random
from tools.risk_research.robust_bipartite_evaluation import minimum_cycle_row_cover, minimum_half_integral_row_cover

rng=Random(121145)
for _ in range(640):
    n=rng.randrange(3,8)
    weights=tuple(rng.randrange(10) for i in range(n))
    demands={tuple(sorted((i,(i+1)%n))):d for i,d in enumerate(weights)}
    limits=[max(weights[i],weights[i-1]) for i in range(n)]
    best=sum(limits)
    def search(i, lows, total):
        global best
        if total + sum(lows[i:]) >= best:
            return
        if i==n:
            best=total
            return
        for x in range(lows[i],min(limits[i],best-total-sum(lows[i+1:]))+1):
            following=lows.copy()
            for j in range(i+1,n):
                following[j]=max(following[j],demands.get((i,j),0)-x)
            search(i+1,following,total+x)
    search(0,[0]*n,0)
    cover=minimum_cycle_row_cover(weights)
    assert sum(cover)==best
    assert all(cover[i]+cover[(i+1)%n]>=weight for i,weight in enumerate(weights))
    scaled=minimum_cycle_row_cover(tuple(2*d for d in weights))
    assert sum(scaled)==sum(minimum_half_integral_row_cover(n,demands)[0])
print("640 exact cycle comparisons for both integer and real optima")

