from collections import deque
from fractions import Fraction
from itertools import permutations, product
from math import ceil


def run(edges, reverse, middle_capacity=1):
    source, sink = 6, 7
    rows = [[] for _ in range(8)]
    residual = {}
    arcs = [(source, i) for i in range(3)] + sorted(edges) + [(j, sink) for j in range(3, 6)]
    for first, second in arcs:
        rows[first].append(second)
        rows[second].append(first)
        residual[first, second] = middle_capacity if (first, second) in edges else 1
        residual[second, first] = 0
    if reverse:
        for row in rows:
            row.reverse()
    checkpoints = []
    total = 0
    flow = 0
    while True:
        free = sorted(len(rows[i]) for i in range(3) if residual[source, i])
        checkpoints.append((total, free, flow))
        reached = {source: None}
        queue = deque([source])
        while queue and sink not in reached:
            first = queue.popleft()
            total += len(rows[first])
            for second in rows[first]:
                if second in reached or not residual[first, second]:
                    continue
                reached[second] = first
                if second == sink:
                    break
                queue.append(second)
        if sink not in reached:
            return checkpoints, total
        second = sink
        path = []
        while (first := reached[second]) is not None:
            path.append((first, second))
            second = first
        increment = min(residual[arc] for arc in path)
        for first, second in path:
            residual[first, second] -= increment
            residual[second, first] += increment
        flow += increment


choices = list(product(range(3), range(3, 6)))
checked = 0
for mask in range(1 << len(choices)):
    edges = {edge for bit, edge in enumerate(choices) if mask & (1 << bit)}
    optimum = max(sum((i, j) in edges for i, j in enumerate(order)) for order in permutations(range(3, 6)))
    for reverse in (False, True):
        checkpoints, total = run(edges, reverse)
        assert len(checkpoints) == optimum + 1
        for augmented, (spent, free, flow) in enumerate(checkpoints):
            assert augmented == flow
            for needed in range(optimum - augmented + 1):
                bound = 3 * (needed + 1) + sum(
                    length * min(needed, len(free) - i) for i, length in enumerate(free)
                )
                assert bound <= total - spent
                checked += 1
print(f"512 supports, two traversal orders, {checked} exact checkpoint comparisons")


for reverse in (False, True):
    checkpoints, total = run({(0, 3), (0, 4)}, reverse, Fraction(1, 2))
    assert [flow for _, _, flow in checkpoints] == [0, Fraction(1, 2), 1]
    assert len(checkpoints[1][1]) == 3
    for spent, free, flow in checkpoints:
        needed = ceil(1 - flow)
        bound = 3 * (needed + 1) + sum(
            length * min(needed, len(free) - i) for i, length in enumerate(free)
        )
        assert bound <= total - spent
print("fractional bottlenecks leave the first source arc unsaturated in both orders")
