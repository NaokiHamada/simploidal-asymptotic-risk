from itertools import combinations, product
from math import prod

def connected(vertex_count, edges):
    reached = {0}
    while True:
        following = reached | {v for u, v in edges if u in reached} | {u for u, v in edges if v in reached}
        if following == reached:
            return len(reached) == vertex_count
        reached = following

def path_optimum(allowed, constrained_positions, count, center, target):
    states = {0: (0, 1)}
    for index in range(count):
        following = {}
        for value in allowed:
            if index in constrained_positions and center + value < target:
                continue
            choices = [
                (subtotal+value, ways)
                for previous, (subtotal, ways) in states.items()
                if index == 0 or previous + value >= target
            ]
            if choices:
                best = min(cost for cost, _ in choices)
                following[value] = best, sum(ways for cost, ways in choices if cost == best)
        states = following
    best = min(cost for cost, _ in states.values())
    return best, sum(ways for cost, ways in states.values() if cost == best)

def vertex_costs(petals, allowed, target):
    result = {}
    for value in allowed:
        factors = [path_optimum(allowed, {0, 1}, 2, value, target)]
        factors += [path_optimum(allowed, {0, chord-1, 5}, 6, value, target) for chord in petals]
        result[value] = value + sum(cost for cost, _ in factors), prod(ways for _, ways in factors)
    return result

def optimum(chords, allowed, edges, d):
    tables = [vertex_costs(petals, allowed, 2*d) for petals in chords]
    best, ways = float("inf"), 0
    for centers in product(allowed, repeat=len(chords)):
        parts = [table[c] for table, c in zip(tables, centers)]
        candidate = sum(cost for cost, _ in parts) + sum(2*d-min(centers[u], centers[v]) for u, v in edges)
        if candidate <= best:
            count = prod(k for _, k in parts)
            ways = (ways if candidate == best else 0) + count
            best = candidate
    return best, ways

def witness_cost(chords, edges, d, tree):
    down, up = d//2, (d+1)//2
    counts = [up if tree else d-1 for _ in chords]
    links = [down if tree else 1 for _ in edges]
    demand_edges = []
    for (u, v), val in zip(edges, links):
        j = len(counts)
        counts.append(val)
        demand_edges += [(u, j), (j, v)]
    for u, petals in enumerate(chords):
        for size, chord in [(3, None), *[(7, p) for p in petals]]:
            start = len(counts)
            group = [u] + list(range(start, start+size-1))
            counts.extend([down, up]*((size-1)//2))
            demand_edges += list(zip(group, group[1:]+group[:1]))
            if chord is not None:
                demand_edges.append((u, group[chord]))
    assert min(counts) >= 1 and all(counts[u]+counts[v] >= d for u,v in demand_edges)
    return sum(counts)

checks = {}
for r in range(2, 6):
    pairs = list(combinations(range(r), 2))
    for code in range(1 << len(pairs)):
        edges = [edge for i, edge in enumerate(pairs) if code >> i & 1]
        if not connected(r, edges):
            continue
        e = len(edges)
        petals = [tuple(2 + (code+i+3*j)%4 for j in range(1+(code+i)%2)) for i in range(r)]
        M = sum(map(len, petals))
        tree = e == r - 1
        kind = ("tree" if tree else "unicyclic" if e == r else "multicyclic")
        for d in range(3, (7 if r == 5 else 13)):
            expected_integer = (d*(6*M+4*r-1)+1)//2 if tree else d*(3*M+2*r)+e-r
            expected_twice_real = d*(6*M+4*r-1) if tree else 2*expected_integer
            integer,_ = optimum(petals, tuple(range(2, 2*d, 2)), edges, d)
            real,ways = optimum(petals, tuple(sorted({2, d, 2*d-2})), edges, d)
            assert (integer, real) == (2*expected_integer, expected_twice_real), (r,edges,d,integer,real)
            assert not tree or ways == 1
            assert e != r or ways >= 2
            assert witness_cost(petals, edges, d, tree) == expected_integer
            checks[kind] = checks.get(kind, 0) + 1
print("Exact graph/demand pairs", sum(checks.values()), checks)
