from functools import reduce
from math import gcd
from random import Random

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, linear_sum_assignment, milp


def direct_optimum(size, demands, floors=None):
    matrix = np.zeros((len(demands), size))
    for row, (i, j) in enumerate(demands):
        matrix[row, [i, j]] = 1
    result = milp(
        np.ones(size), integrality=np.ones(size), bounds=Bounds(0 if floors is None else floors, np.inf),
        constraints=LinearConstraint(matrix, list(demands.values()), np.inf),
    )
    assert result.success
    witness = tuple(int(round(v)) for v in result.x)
    assert min(witness) >= 0 and all(witness[i] + witness[j] >= d for (i, j), d in demands.items())
    assert abs(sum(witness) - result.fun) < 1e-7
    return sum(witness)


def evaluate(pair_costs, residual, parts, size, bridges):
    shifts = [max(0, a - p, b - p, (a + b - p + 1) // 2) for a, b, p in pair_costs]
    shifts.extend([0] * (size - len(shifts)))
    demands = {}
    source = size + 2 * len(pair_costs)
    for i, (a, b, p) in enumerate(pair_costs):
        j, k = size + 2 * i, size + 2 * i + 1
        demands[i, j] = a
        demands[i, k] = b
        demands[j, k] = p
    for i, j in residual:
        demands[i, j] = residual[i, j] + shifts[i] + shifts[j]
    for i, j in bridges:
        assert (i, j) not in residual and shifts[i] + shifts[j] > 0
        demands[i, j] = shifts[i] + shifts[j]
    active = set(v for edge in residual for v in edge)
    private_price = sum(p for a, b, p in pair_costs)
    core_price = sum(q * width // 2 for q, width in parts)
    expected = sum(shifts) + private_price + core_price
    lifted = sum(shifts[i] for i in active) + private_price + core_price
    exact = direct_optimum(source, demands)
    assert exact == expected
    maxima = [0] * source
    g = reduce(gcd, demands.values())
    guard = reduce(gcd, (d for triple in pair_costs for d in triple))
    assert guard % g == 0
    assignment = np.zeros((source, source), dtype=np.int64)
    for (i, j), d in demands.items():
        maxima[i] = max(maxima[i], d)
        maxima[j] = max(maxima[j], d)
        assignment[i, j] = assignment[j, i] = d // g
    maximizer = linear_sum_assignment(assignment, maximize=True)
    assert sum(maxima) // g >= 2 * lifted // g
    assert 2 * lifted % g == 0 and assignment[maximizer].sum() >= 2 * lifted // g
    if any(p < max(a, b) for a, b, p in pair_costs):
        maximum_graph = np.where(2 * assignment == (np.array(maxima)[:, None] + maxima) // g, assignment > 0, False)
        maximum_size = maximum_graph[linear_sum_assignment(maximum_graph, maximize=True)].sum()
        assert maximum_size < source
    return expected, lifted, sum(maxima) // g


rng = Random(297)
assert evaluate([(3, 2, 2)] * 6, {(0, 1): 2, (2, 3): 4, (4, 5): 5}, [(2, 2), (4, 2), (5, 2)], 6, [(1, 2), (3, 4)]) == (35, 35, 76)
assert evaluate([(5, 3, 3)], {(0, 1): 2}, [(2, 2)], 2, []) == (8, 8, 18)
assert direct_optimum(4, {(0, 1): 5, (0, 2): 5, (0, 3): 5, (2, 3): 5}, [0, 0, 0, 2]) == 10
for n in range(96):
    size = 8 if n % 3 == 0 else 6
    scale = rng.randint(1, 3)
    if size == 8:
        pairs = [(rng.randint(2, 6) * scale, rng.randint(2, 6) * scale, rng.randint(1, 3) * scale) for _ in range(size)]
        q, r = rng.randint(1, 8) * scale, rng.randint(1, 8) * scale
        t = rng.randint(0, q - 1)
        residual = {(i, j): q if (j - 3 - i) % 3 in (0, 1) else t for i in range(3) for j in range(3, 6)}
        residual = {edge: d for edge, d in residual.items() if d}
        residual[6, 7] = r
        parts, bridges = [(q, 6), (r, 2)], [(5, 6)]
    else:
        pairs = [(rng.randint(2, 6) * scale, rng.randint(2, 6) * scale, rng.randint(1, 3) * scale) for _ in range(size)]
        q1, q2, q3 = [rng.randint(1, 8) * scale for _ in range(3)]
        residual = {(0, 1): q1, (2, 3): q2, (4, 5): q3}
        parts, bridges = [(q, 2) for q in (q1, q2, q3)], [(1, 2), (3, 4)]
    evaluate(pairs, residual, parts, size, bridges)

print("98 independently optimized incremental graphs, matching bounds, and a replay with nonzero input floors")

