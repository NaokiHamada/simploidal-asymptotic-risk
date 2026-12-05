"""Exact scratch checks of the R183 block–cut decomposition."""

from collections import defaultdict, deque
from fractions import Fraction as F
from itertools import combinations, product
from random import Random


def polarity(vertices, clauses):
    adj = {v: [] for v in vertices}
    for u, v, pu, pv in clauses:
        adj[u].append((v, pu == pv))
        adj[v].append((u, pu == pv))
    flips = {}
    for start in vertices:
        if start in flips:
            continue
        flips[start] = False
        stack = [start]
        while stack:
            u = stack.pop()
            for v, changes in adj[u]:
                expected = flips[u] != changes
                if v not in flips:
                    flips[v] = expected
                    stack.append(v)
                elif flips[v] != expected:
                    return None
    return flips


def exact_cut(vertices, arcs):
    source, sink = object(), object()
    return solve_network((source, sink, *vertices), source, sink, arcs(source, sink))


def solve_network(vertices, source, sink, arcs):
    residual = {v: defaultdict(F) for v in vertices}
    for u, v, cost in arcs:
        residual[u][v] += cost
        residual[v][u] += 0
    result = F(0)
    while True:
        previous = {source: None}
        queue = deque([source])
        while queue and sink not in previous:
            u = queue.popleft()
            for v, available in residual[u].items():
                if available and v not in previous:
                    previous[v] = u
                    queue.append(v)
        if sink not in previous:
            return result, previous.keys()
        path = []
        v = sink
        while v != source:
            u = previous[v]
            path.append((u, v))
            v = u
        amount = min(residual[u][v] for u, v in path)
        for u, v in path:
            residual[u][v] -= amount
            residual[v][u] += amount
        result += amount


def local_branch(vertices, clauses, tables, fixed, flips):
    constant = F(0)
    for v, t in fixed.items():
        value = tables[v][t]
        if value is None:
            return None, None, False
        constant += value
    free = [v for v in vertices if v not in fixed]
    pins, binary, unary_arcs = [], [], []
    base = F(0)
    for v in free:
        zero, one = tables[v][flips[v]], tables[v][not flips[v]]
        if zero is None and one is None:
            return None, None, False
        if zero is None or one is None:
            constant += one if zero is None else zero
            pins.append((v, zero is None))
        else:
            constant += min(zero, one)
            base += abs(one - zero)
            unary_arcs.append((v, one - zero))
    for u, v, pu, pv in clauses:
        if (u in fixed and fixed[u] == pu) or (v in fixed and fixed[v] == pv):
            continue
        if u in fixed and v in fixed:
            return None, None, False
        if u in fixed:
            pins.append((v, pv != flips[v]))
        elif v in fixed:
            pins.append((u, pu != flips[u]))
        else:
            assert (pu != flips[u]) != (pv != flips[v])
            binary.append((v, u) if pu != flips[u] else (u, v))
    hard = base + 1

    def arcs(source, sink):
        for v, cost in unary_arcs:
            if cost >= 0:
                yield v, sink, cost
            else:
                yield source, v, -cost
        for v, required in pins:
            yield (source, v, hard) if required else (v, sink, hard)
        for u, v in binary:
            yield u, v, hard

    value, side = exact_cut(free, arcs)
    if value >= hard:
        return None, None, True
    state = {**fixed, **{v: (v in side) != flips[v] for v in free}}
    assert all(state[u] == pu or state[v] == pv for u, v, pu, pv in clauses)
    return value + constant, state, True


def decomposed(blocks, prices):
    blocks_at = {v: [] for v in prices}
    for i, (vertices, _, _) in enumerate(blocks):
        for v in vertices:
            blocks_at[v].append(i)
    seen = set()
    search_stats = [0, 0, 0]
    result, selected = F(0), {}

    def block_search(index, parent):
        assert index not in seen
        seen.add(index)
        vertices, clauses, deletes = blocks[index]
        flips = polarity(
            [v for v in vertices if v not in deletes],
            [(u, v, pu, pv) for u, v, pu, pv in clauses if u not in deletes and v not in deletes],
        )
        assert flips is not None
        tables, recovery = {}, {}
        for v in vertices:
            tables[v] = (F(0), F(0)) if v == parent else prices[v]
            if v == parent:
                continue
            children = [block_search(i, v) for i in blocks_at[v] if i != index]
            recovery[v] = children
            for child in children:
                tables[v] = tuple(
                    None if w is None or child[t][0] is None else w + child[t][0]
                    for t, w in enumerate(tables[v])
                )
        state_vars = tuple(deletes) + ((parent,) if parent is not None and parent not in deletes else ())
        best = {False: (None, None), True: (None, None)} if parent is not None else {None: (None, None)}
        local_calls = 0
        for bits in product((False, True), repeat=len(state_vars)):
            fixed = dict(zip(state_vars, bits))
            condition = fixed.get(parent)
            val, witness, cut = local_branch(vertices, clauses, tables, fixed, flips)
            search_stats[0] += cut
            local_calls += cut
            if val is not None and (best[condition][0] is None or val < best[condition][0]):
                joined = dict(witness)
                for v in recovery:
                    for child in recovery[v]:
                        for u, value in child[witness[v]][1].items():
                            assert u not in joined or joined[u] == value
                            joined[u] = value
                best[condition] = val, joined
        assert local_calls <= 2 ** len(state_vars)
        if parent is not None:
            costs = tuple(best[t][0] for t in (False, True))
            search_stats[1] += (costs[0] is None) != (costs[1] is None)
            search_stats[2] += None not in costs and costs[0] != costs[1]
        return best

    for i in range(len(blocks)):
        if i in seen:
            continue
        value, witness = block_search(i, None)[None]
        if value is None:
            return None, None, search_stats
        result += value
        selected.update(witness)
    for v, (zero, one) in prices.items():
        if not blocks_at[v]:
            result += min(zero, one)
            selected[v] = one < zero
    return result, selected, search_stats


def brute(blocks, prices):
    vertices = tuple(prices)
    clauses = [clause for _, local, _ in blocks for clause in local]
    result = None
    for bits in product((False, True), repeat=len(vertices)):
        assignment = dict(zip(vertices, bits))
        if all(assignment[u] == pu or assignment[v] == pv for u, v, pu, pv in clauses):
            val = sum(prices[v][assignment[v]] for v in vertices)
            result = val if result is None else min(result, val)
    return result


def triangle_chain(r):
    blocks = []
    for i in range(r):
        a, b, c = 3 * i, 3 * i + 1, 3 * i + 2
        blocks.append(((a, b, c), [(a, b, True, True), (b, c, True, True), (a, c, True, True)], (a,)))
        if i + 1 < r:
            blocks.append(((c, a + 3), [(c, a + 3, True, True)], ()))
    return blocks, {v: (F(0), F(1)) for v in range(3 * r)}


def random_case(rng):
    blocks = []
    size = 0
    while size < 7 and (not blocks or rng.random() < 0.8):
        attached = [rng.randrange(size)] if size and rng.random() < 0.9 else []
        new = rng.randint(2 - len(attached), min(4 - len(attached), 8 - size))
        vertices = tuple(attached + list(range(size, size + new)))
        size += new
        edges = [(vertices[0], vertices[1])] if len(vertices) == 2 else list(zip(vertices, (*vertices[1:], vertices[0])))
        clauses = [(u, v, *rng.choices((False, True), k=2)) for u, v in edges]
        for _ in range(rng.randint(0, 4)):
            u, v = rng.sample(vertices, 2)
            clauses.append((u, v, *rng.choices((False, True), k=2)))
        deletes = next(
            subset for k in range(len(vertices)) for subset in combinations(vertices, k)
            if polarity(
                [v for v in vertices if v not in subset],
                [(u, v, pu, pv) for u, v, pu, pv in clauses if u not in subset and v not in subset],
            ) is not None
        )
        blocks.append((vertices, clauses, deletes))
    prices = {v: tuple(F(rng.randint(-8, 8), rng.randint(1, 4)) for _ in range(2)) for v in range(size + rng.randrange(2))}
    return blocks, prices


def main():
    rng = Random(183)
    totals = [0, 0, 0]
    infeasible = 0
    for _ in range(650):
        blocks, prices = random_case(rng)
        value, witness, stats = decomposed(blocks, prices)
        assert value == brute(blocks, prices)
        if value is None:
            infeasible += 1
        else:
            assert all(witness[u] == pu or witness[v] == pv for _, local, _ in blocks for u, v, pu, pv in local)
            assert value == sum(prices[v][witness[v]] for v in prices)
        totals = [a + b for a, b in zip(totals, stats)]
    print(f"650 exact global comparisons, {infeasible} infeasible, {totals[0]} local cuts")
    print(f"{totals[1]} conditional messages with one infeasible state, {totals[2]} with distinct finite costs")
    for size in (1, 2, 3, 4, 50, 100):
        blocks, prices = triangle_chain(size)
        value, witness, stats = decomposed(blocks, prices)
        assert value == sum(witness.values()) == 2 * size
        assert all(witness[u] == pu or witness[v] == pv for _, local, _ in blocks for u, v, pu, pv in local)
        assert stats[0] <= 4 * size - 2
        if size <= 4:
            assert value == brute(blocks, prices)
        print(f"triangle chain r={size}: exact optimum {value}, {stats[0]} cuts")


if __name__ == "__main__":
    main()

