from collections import defaultdict, deque
from fractions import Fraction
from itertools import combinations, product
from random import Random


def cover(residual, edges, costs):
    residual = tuple(residual)
    edges = [(u, v) for u, v in edges if u in residual and v in residual]
    return min(sum(costs[v] for v in selected) for selected in subsets(residual)
               if all(u in selected or v in selected for u, v in edges))


def subsets(vertices):
    return ({v for v, take in zip(vertices, choose, strict=True) if take}
            for choose in product((False, True), repeat=len(vertices)))


def conditional(residual, edges, costs, marked):
    marked = tuple(marked & residual)
    left = residual - set(marked)
    for take in subsets(marked):
        omitted = set(marked) - take
        if any(u in omitted and v in omitted for u, v in edges):
            continue
        forced = {v for u, v in edges if u in omitted and v in left}
        forced.update(u for u, v in edges if v in omitted and u in left)
        yield sum(costs[v] for v in forced | take) + cover(left - forced, edges, costs)


rng = Random(334921)
root_checks = condition_checks = 0
for _ in range(500):
    blocks = []
    memberships = defaultdict(list)
    end = 1
    for _ in range(rng.randrange(1, 8)):
        vertices = {rng.randrange(end), *range(end, end + 4)}
        end += 4
        a, b, c, d, e = rng.sample(sorted(vertices), 5)
        marked = set(rng.sample([c, d, e], rng.randrange(4)))
        edges = list(product((a, b), (c, d, e)))
        edges += [(u, v) for u, v in combinations((c, d, e), 2) if {u, v} & marked and rng.choice((True, False))]
        neighbors = {p: {v if p == u else u for u, v in edges if p in (u, v)} for p in vertices}
        bound = {p: (1 << len(marked - {p})) + (1 << len(marked - {p} - neighbors[p])) for p in vertices}
        for p in vertices:
            memberships[p].append(len(blocks))
        blocks.append((vertices, bound))
        p = rng.choice(sorted(vertices))
        costs = {v: Fraction(rng.randrange(1, 20), rng.randrange(1, 9)) for v in vertices}
        for mandatory in ({p}, {p} | neighbors[p]):
            residual = vertices - mandatory - set(rng.sample(sorted(vertices - mandatory), rng.randrange(len(vertices - mandatory) + 1)))
            alternatives = list(conditional(residual, edges, costs, marked))
            assert min(alternatives) == cover(residual, edges, costs)
            assert len(alternatives) <= 1 << len(marked - mandatory)
            condition_checks += 1

    def parents(root):
        queue = deque([root])
        seen = set()
        while queue:
            vertex = queue.popleft()
            for block in memberships[vertex]:
                if block in seen:
                    continue
                seen.add(block)
                yield block, vertex
                queue.extend(blocks[block][0] - {vertex})

    rooted = list(parents(0))
    scores = {0: sum(blocks[b][1][p] for b, p in rooted)}
    for b, p in rooted:
        vertices, bound = blocks[b]
        for q in vertices - {p}:
            scores[q] = scores[p] - bound[p] + bound[q]
    for root in range(end):
        assert scores[root] == sum(blocks[b][1][p] for b, p in parents(root))
        root_checks += 1


for copies in range(1, 4):
    graph = []
    group = tuple(product((0, 1), (2, 3, 4))) + ((2, 3),)
    for offset in range(0, 5 * copies, 5):
        graph += [(offset + a, offset + b) for a, b in group]
        if offset:
            graph.append((offset - 1, offset + 4))
    costs = dict.fromkeys(range(5 * copies), 1)
    assert cover(range(5 * copies), graph, costs) == 3 * copies

print(f"500 forests, {root_checks} roots, {condition_checks} conditioned covers, 3 exact tile chains")
