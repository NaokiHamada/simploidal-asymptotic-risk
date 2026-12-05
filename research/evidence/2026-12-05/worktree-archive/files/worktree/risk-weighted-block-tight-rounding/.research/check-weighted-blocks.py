from fractions import Fraction
from itertools import combinations, product
from random import Random


def residual_cover(kind, residual, edges, differences, clique):
    total = sum(differences[v] for v in residual)
    if kind == "clique":
        return total - max((differences[v] for v in residual), default=0)
    if kind == "cycle":
        last = set(residual)
        paths = []
        while last:
            start = next(v for v in last if sum(v in e and e[0] in last and e[1] in last for e in edges) < 2)
            path = []
            while start is not None:
                path.append(start)
                last.remove(start)
                start = next((b if a == start else a for a, b in edges if (a == start and b in last) or (b == start and a in last)), None)
            paths.append(path)
        omitted = 0
        for path in paths:
            previous = earlier = 0
            for v in path:
                earlier, previous = previous, max(previous, earlier + differences[v])
            omitted += previous
        return total - omitted
    if kind == "split":
        stable = residual - clique
        neighbor_cost = dict.fromkeys(residual & clique, 0)
        for a, b in edges:
            if a in neighbor_cost and b in stable:
                neighbor_cost[a] += differences[b]
            if b in neighbor_cost and a in stable:
                neighbor_cost[b] += differences[a]
        omitted = sum(differences[v] for v in stable) + max(0, max((differences[v] - cost for v, cost in neighbor_cost.items()), default=0))
        return total - omitted
    return brute_cost(residual, edges, differences)


def brute_cost(vertices, edges, weights):
    order = tuple(vertices)
    index = {v: i for i, v in enumerate(order)}
    pairs = [(index[a], index[b]) for a, b in edges if a in index and b in index]
    return min(
        sum(weights[v] for v, state in zip(order, choice, strict=True) if state)
        for choice in product((False, True), repeat=len(order))
        if all(choice[a] or choice[b] for a, b in pairs)
    )


def assay(seed, runs):
    rng = Random(seed)
    block_count = 0
    for _ in range(runs):
        blocks = []
        graph = []
        end = 1
        for _ in range(rng.randrange(2, 4)):
            parent = rng.randrange(end)
            kind = rng.choice(("cycle", "clique", "bipartite", "split"))
            new = tuple(range(end, end + 4))
            if kind != "split":
                new = new[:rng.randrange(3 if kind == "bipartite" else 2, 5)]
            v = (parent,) + new
            clique = set(v[:3])
            if kind == "cycle":
                edges = tuple(zip(v, v[1:] + v[:1], strict=True))
            elif kind == "clique":
                edges = tuple(combinations(v, 2))
            elif kind == "bipartite":
                edges = tuple(product(v[:2], v[2:]))
            else:
                edges = tuple(combinations(v[:3], 2)) + tuple(product(v[:3], v[3:]))
            # Relabel the vertices inside a block to vary the parent's role.
            permuted = list(v)
            rng.shuffle(permuted)
            permutation = dict(zip(v, permuted, strict=True))
            clique = {permutation[u] for u in clique}
            edges = tuple((permutation[a], permutation[b]) for a, b in edges)
            graph.extend(edges)
            blocks.append((parent, set(new), kind, edges, clique))
            end += len(new)
        prices = {v: Fraction(rng.randrange(1, 16), rng.randrange(1, 8)) for v in range(end)}
        states = {v: [0, price] for v, price in prices.items()}
        for parent, children, kind, edges, clique in reversed(blocks):
            base = sum(states[v][0] for v in children)
            differences = {v: states[v][1] - states[v][0] for v in children}
            for state in (0, 1):
                forced = {v for v in children if differences[v] <= 0}
                if state == 0:
                    forced.update(b if a == parent else a for a, b in edges if parent in (a, b))
                remaining = children - forced
                cost = residual_cover(kind, remaining, edges, differences, clique)
                assert cost == brute_cost(remaining, edges, differences)
                states[parent][state] += base + sum(differences[v] for v in forced) + cost
                block_count += 1
        assert min(states[0]) == brute_cost(range(end), graph, prices)
    return block_count


example_edges = tuple(combinations(range(3), 2)) + tuple(product(range(3), (3, 4)))
example_prices = (3, 13, 15, 6, 5)
twice_witness = (3, 5, 7, 1, 3)
example_demands = {(a, b): (twice_witness[a] + twice_witness[b]) // 2 for a, b in example_edges}
assert brute_cost(range(5), example_edges, example_prices) == 27
assert min(
    sum(p * v for p, v in zip(example_prices, values, strict=True))
    for values in product(range(7), repeat=5)
    if all(values[a] + values[b] >= demand for (a, b), demand in example_demands.items())
) == 106
for seed in (60544, 98340):
    print(f"seed={seed}, forests=240, conditioned blocks={assay(seed, 240)}")
