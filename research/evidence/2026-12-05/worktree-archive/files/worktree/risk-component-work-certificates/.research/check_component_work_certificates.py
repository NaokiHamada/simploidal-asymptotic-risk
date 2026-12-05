from functools import cache
from itertools import combinations, product
from tools.risk_research.robust_bipartite_evaluation import minimum_half_integral_row_cover, verify_half_integral_cover_budget
from tools.risk_research.robust_bounded_cover import minimum_rounded_cover_increments

@cache
def enumerate_schedules(remaining, fallback_bounds):
    total = sum(fallback_bounds)
    assert remaining >= total >= 0
    if not fallback_bounds:
        return 1
    first, *rest = fallback_bounds
    tail = tuple(rest)
    paths = 0
    for cap in range(min(first, remaining-total)+1):
        for spent in range(cap+1):
            paths += enumerate_schedules(remaining-spent, tail)  # success
            for fallback in range(first+1):
                paths += enumerate_schedules(remaining-spent-fallback, tail)
    return paths

starts = 0
for count in range(4):
    for costs in product(range(6), repeat=count):
        for after_required in range(sum(costs), 25):
            assert enumerate_schedules(after_required, costs)
            starts += 1

unit_demands = dict.fromkeys(combinations(range(3), 2), 1)
unit_cover, unit_matching = minimum_half_integral_row_cover(3, unit_demands)
assert unit_cover == (1, 1, 1)
graphs = 0
for a,b in product(range(1,6), repeat=2):
    demands = {(i,j):a for i,j in unit_demands}
    demands.update({(i+3,j+3):b for i,j in unit_demands})
    demands[0,3] = 0
    cover = tuple(a*x for x in unit_cover) + tuple(b*x for x in unit_cover) + (0,)
    matching = unit_matching + tuple((i+3,j+3) for i,j in unit_matching)
    assert verify_half_integral_cover_budget(cover, demands, matching)
    rounded = minimum_rounded_cover_increments(cover, demands, matching)
    def triangle_budget(demand):
        return min(sum(x) for x in product(range(demand+1), repeat=3) if all(x[i]+x[j]>=demand for i,j in unit_demands))
    assert sum(rounded) == triangle_budget(a) + triangle_budget(b)
    tight = [(i,j) for (i,j),d in demands.items() if cover[i]%2 and cover[j]%2 and cover[i]+cover[j]==2*d]
    assert len(tight) == 3*((a%2)+(b%2))
    assert rounded[-1] == 0
    graphs += 1
print(f"{starts} initial work states exhaustively checked; {graphs} separately scaled graph certificates agree with exact integer enumeration")
