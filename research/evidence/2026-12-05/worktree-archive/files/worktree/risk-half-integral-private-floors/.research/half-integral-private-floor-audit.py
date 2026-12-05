from fractions import Fraction
from itertools import combinations
from random import Random

from tools.risk_research.robust_bipartite_evaluation import minimum_half_integral_row_cover
from tools.risk_research.robust_bounded_cover import minimum_rounded_cover_increments

def costs(edges, floors):
    reduced = {edge: max(0, d - sum(floors[i] for i in edge)) for edge, d in edges.items()}
    twice, matching = minimum_half_integral_row_cover(len(floors), reduced, work_limit=1_000_000)
    integer = minimum_rounded_cover_increments(twice, reduced, matching)
    return Fraction(sum(twice), 2) + sum(floors), sum(integer) + sum(floors)

def conditional(private, floors, root_edges, k4):
    scaled_floors = [max(4 * p, 4 * root_edges[i] - k4) for i, p in enumerate(floors)]
    return costs({edge: 4 * d for edge, d in private.items()}, scaled_floors)[0] / 4

random = Random(756028)
for _ in range(160):
    core = {e: random.randint(0, 6) for e in combinations(range(3), 2)}
    floors = [random.randint(0, 2) for _ in range(3)]
    full = core.copy()
    all_floors = floors.copy()
    new_floors4 = [4 * p for p in floors]
    private_cost = 0
    for _ in range(random.randint(1, 4)):
        root = random.randrange(3)
        width = random.choice((2, 4))
        boundary = width // 2
        private = {
            (i, j): random.randint(0, 5) for i in range(boundary) for j in range(boundary, width)
        }
        private_floors = [random.randint(0, 2) for _ in range(width)]
        root_edges = [random.randint(0, 6) for _ in range(width)]
        internal = costs(private, private_floors)[1]
        private_cost += internal
        values = [
            (k4, conditional(private, private_floors, root_edges, k4)) for k4 in range(4 * floors[root], 25)
        ]
        threshold4 = next(k4 for k4, cost in values if cost == internal)
        assert threshold4 % 2 == 0
        assert all(v - internal >= Fraction(threshold4 - k4, 4) for k4, v in values if k4 < threshold4)
        new_floors4[root] = max(new_floors4[root], threshold4)
        start = len(all_floors)
        all_floors.extend(private_floors)
        full.update({(i + start, j + start): d for (i, j), d in private.items()})
        full.update({(root, j + start): d for j, d in enumerate(root_edges)})
    full_real, full_integer = costs(full, all_floors)
    core_scaled = {edge: 4 * d for edge, d in core.items()}
    floor_ceiling = [(k4 + 3) // 4 for k4 in new_floors4]
    assert full_real == costs(core_scaled, new_floors4)[0] / 4 + private_cost
    assert full_integer == costs(core, floor_ceiling)[1] + private_cost

assert costs({(0, 1): 3, (0, 2): 4, (1, 2): 2}, [0, 0, 0]) == (Fraction(9, 2), 5)
assert costs({(0, 1): 3, (0, 2): 4, (1, 2): 2, (0, 3): 3}, [0, 0, 0, 0]) == (5, 5)
print("160 exact full/core comparisons at both real and integer scale; quarter-grid threshold and slope checks")
