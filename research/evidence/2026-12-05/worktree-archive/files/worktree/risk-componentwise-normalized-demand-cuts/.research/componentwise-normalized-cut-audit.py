from itertools import product
from math import gcd
from random import Random

def optimum(edges):
    caps = [0] * 4
    for u, v, demand in edges:
        caps[u] = max(caps[u], demand)
        caps[v] = max(caps[v], demand)
    cost = sum(caps)
    witnesses = []
    for counts in product(*(range(cap + 1) for cap in caps)):
        if sum(counts) <= cost and all(counts[u] + counts[v] >= d for u, v, d in edges):
            cost = sum(counts)
            witnesses.append(counts)
    return cost, witnesses[-1], caps

def work(arcs, right):
    return arcs * (2 * right + 3)

random = Random(446931)
for _ in range(240):
    arcs, right, normalized_work, full_cost, restored_cost = 0, 0, 0, 0, 0
    for _ in range(random.randint(2, 4)):
        factor = random.randint(1, 4)
        pairs = [(0, 2), (1, 2), (1, 3)]
        if random.choice((False, True)):
            pairs.append((0, 3))
        edges = [(u, v, factor * random.randint(1, 3)) for u, v in pairs]
        factor = gcd(*(d for _, _, d in edges))
        original_cost, _, caps = optimum(edges)
        scaled_cost, counts, _ = optimum([(u, v, d // factor) for u, v, d in edges])
        restored = tuple(factor * count for count in counts)
        assert all(restored[u] + restored[v] >= d for u, v, d in edges)
        assert sum(restored) == original_cost == factor * scaled_cost
        component_arcs = 2 * sum(caps) + sum(d for _, _, d in edges)
        component_right = min(sum(caps[:2]), sum(caps[2:]))
        arcs += component_arcs
        right += component_right
        normalized_work += work(component_arcs // factor, component_right // factor)
        full_cost += original_cost
        restored_cost += sum(restored)
    assert restored_cost == full_cost
    assert normalized_work < work(arcs, right)

for r in range(2, 41):
    assert work(145 * r, 25 * r) > work(58 * r, 10 * r) > 2 * work(29 * r, 5 * r)
assert (2 * work(348, 60), work(1740, 300)) == (85_608, 1_049_220)
print("240 randomized component decompositions checked by exhaustive enumeration; 39 ring work comparisons")
