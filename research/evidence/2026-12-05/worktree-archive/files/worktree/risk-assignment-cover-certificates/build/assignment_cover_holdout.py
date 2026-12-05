from itertools import combinations, permutations
from random import Random

from tools.risk_research.robust_bipartite_evaluation import minimum_half_integral_row_cover, verify_half_integral_cover_budget
from tools.risk_research.robust_bounded_cover import minimum_rounded_cover_increments

rng = Random(1150819)
rounded_checks = 0
for trial in range(720):
    n = rng.randrange(1, 7)
    scale = rng.choice((1, 1, 1, 2, 10**25, 10**80))
    demands = {e: scale*rng.randrange(8)+rng.randrange(3) for e in combinations(range(n),2) if rng.randrange(4)}
    twice, matching = minimum_half_integral_row_cover(n, demands)
    assert verify_half_integral_cover_budget(twice, demands, matching)
    best = max(sum(demands.get((min(i, j),max(i, j)),0) for i,j in enumerate(columns)) for columns in permutations(range(n)))
    assert sum(twice) == best
    if n<=5 and scale<=2:
        limits = tuple(max((d for e,d in demands.items() if i in e),default=0) for i in range(n))
        best_integer = sum(limits)
        def visit(i, lows, total):
            global best_integer
            if total + sum(lows[i:]) >= best_integer:
                return
            if i == n:
                best_integer = total
                return
            for d in range(lows[i],min(limits[i],best_integer-total-sum(lows[i+1:]))+1):
                next_lows = lows.copy()
                for j in range(i+1,n):
                    next_lows[j] = max(next_lows[j], demands.get((i,j),0)-d)
                visit(i+1,next_lows,total+d)
        visit(0,[0]*n,0)
        counts = minimum_rounded_cover_increments(twice, demands, matching)
        assert sum(counts)==best_integer
        assert all(counts[i]+counts[j]>=d for (i,j),d in demands.items())
        rounded_checks += 1
print("720 doubled assignments and",rounded_checks,"integer cover checks")

