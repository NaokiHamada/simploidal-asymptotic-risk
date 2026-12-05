from itertools import combinations, product
from random import Random

from tools.risk_research.robust_bipartite_evaluation import minimum_half_integral_row_cover

def optimum(size, demands):
    caps = [max([0, *(d for edge, d in demands.items() if i in edge)]) for i in range(size)]
    return min(sum(x) for x in product(*(range(c + 1) for c in caps)) if all(x[i] + x[j] >= d for (i, j), d in demands.items()))

def restore(size, demands, factor):
    normalized = {edge: d // factor for edge, d in demands.items()}
    double_counts, matching = minimum_half_integral_row_cover(size, normalized, work_limit=1_000_000)
    restored = tuple((factor // 2) * count for count in double_counts)
    assert all(restored[i] + restored[j] >= d for (i, j), d in demands.items())
    certificate = (factor // 2) * sum(normalized[tuple(sorted(edge))] for edge in matching)
    assert sum(restored) == certificate
    return certificate

r = Random(911086)
for _ in range(180):
    n = r.randrange(3, 6)
    edges = [(i, j) for i, j in combinations(range(n), 2) if (j < 3 or r.getrandbits(1))]
    factor = r.choice((2, 4))
    demands = {edge: factor * r.randrange(1, 3) for edge in edges}
    assert restore(n, demands, factor) == optimum(n, demands)

for n in (5, 7, 11, 31, 61):
    demands = {tuple(sorted((i, (i + 1) % n))): 4 for i in range(n)}
    demands[0, 2] = 2
    assert restore(n, demands, 2) == 2 * n
    assert 4 * n + restore(n, demands, 2) == 6 * n
assert (12 * 61 + 2) * (4 * 61 + 3) == 181_298
print("180 exhaustive nonbipartite allocations and five exact weighted cycle certificates")
