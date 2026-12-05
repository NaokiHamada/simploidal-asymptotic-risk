from fractions import Fraction
from itertools import combinations, product
from random import Random

def dual_extreme_points(floors, internal, root):
    edges = list(internal)
    width = len(floors)
    for size in range(width // 2 + 1):
        for matching in combinations(edges, size):
            endpoints = {v for edge in matching for v in edge}
            if len(endpoints) != 2 * size:
                continue
            free = [v for v in range(width) if v not in endpoints]
            edge_value = sum(internal[e] for e in matching)
            for choices in product((0, 1, 2), repeat=len(free)):
                floor_labels = {v for v, choice in zip(free, choices) if choice == 1}
                root_labels = {v for v, choice in zip(free, choices) if choice == 2 and v in root}
                intercept = edge_value + sum(floors[v] for v in floor_labels) + sum(root[v] for v in root_labels)
                yield intercept, len(root_labels), (matching, floor_labels, root_labels)

def capacities(solution, width):
    matching, floors, root = solution
    return [sum(v in e for e in matching) + (v in floors) + (v in root) for v in range(width)]

random = Random(116293)
raised = 0
for _ in range(200):
    width = random.choice((2, 4))
    half = width // 2
    internal = {(i, j): random.randint(1, 5) for i in range(half) for j in range(half, width) if random.getrandbits(1)}
    floors = [random.randint(0, 2) for _ in range(width)]
    root = {i: random.randrange(1, 9) for i in range(width) if random.getrandbits(1)}
    root_floor = random.randrange(3)
    candidates = list(dual_extreme_points(floors, internal, root))
    constant, _, base = max((point for point in candidates if not point[1]), key=lambda point: point[0])
    phi = max([Fraction(root_floor), *(Fraction(a - constant, b) for a, b, _ in candidates if b)])
    assert phi.denominator <= 2
    if phi == root_floor:
        continue
    raised += 1
    a, s, conditioned = next((a, s, labels) for a, s, labels in candidates if s and a - phi * s == constant)
    for pressure in (Fraction(0), Fraction(1, 3), Fraction(1, 2), Fraction(1)):
        fraction = pressure / s
        loads = [(1 - fraction) * q + fraction * p for q, p in zip(capacities(base, width), capacities(conditioned, width))]
        assert all(0 <= load <= 1 for load in loads)
        assert fraction * s == pressure
        assert (1 - fraction) * constant + fraction * a == constant + phi * pressure

assert raised > 100
print(f"{raised} raised random attachment floors and {4 * raised} exact dual capacity and objective lifts")
