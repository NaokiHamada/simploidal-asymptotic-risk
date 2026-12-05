from itertools import combinations
from random import Random
from tools.risk_research.robust_bipartite_evaluation import minimum_half_integral_row_cover, verify_half_integral_cover_budget
rng=Random(11781)
for _ in range(600):
    n=rng.randrange(2,12)
    demands={(rng.randrange(i),i): rng.randrange(1,15)*rng.choice((1,17,10**80)) for i in range(1,n)}
    edges=list(demands)
    best=0
    for k in range(n//2+1):
        for matches in combinations(edges,k):
            if len(set(v for edge in matches for v in edge))==2*k:
                best=max(best,sum(demands[e] for e in matches))
    counts, certificate=minimum_half_integral_row_cover(n,demands)
    assert not any(x%2 for x in counts)
    assert sum(counts)==2*best
    assert verify_half_integral_cover_budget(counts, demands, certificate)
print("600 exact weighted tree matching optima")

