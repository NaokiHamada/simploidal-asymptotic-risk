"""Independent exact checks for positive-cover-message.md."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from math import lcm
from pathlib import Path
from random import Random
from runpy import run_path

recognize = run_path(str(Path(__file__).with_name("signed-four-separator-check.py")))["recognize"]


def covers_of_port_graph(n, edges):
    return {x for x in range(1 << n) if all(x & (1 << i) or x & (1 << j) for i, j in edges)}


def make_clique(table, M=None, *, prune=False):
    retained = [(x, val) for x, val in table.items()
                if not prune or not any(s != x and s & x == s and v == val for s, v in table.items())]
    while len(retained) < 3:
        retained.append(retained[0])
    vals = tuple(v for _, v in retained)
    k = len(vals)
    if M is None:
        M = 1 + max(max(vals), max((F(k - 1) * (a + b) - sum(vals)) / (k - 2)
                                    for a, b in combinations(vals, 2)))
    weights = tuple(F(M) - v for v in vals)
    W = sum(weights)
    y = {(i, j): (a + b - W / (k - 1)) / (k - 2)
         for (i, a), (j, b) in combinations(enumerate(weights), 2)}
    assert all(w > 0 for w in weights) and all(a > 0 for a in y.values())
    return [x for x, _ in retained], weights, y, W - M


def max_independent_price(weights, edges, permitted):
    adjacency = [0] * len(weights)
    for i, j in edges:
        adjacency[i] |= 1 << j
        adjacency[j] |= 1 << i

    def visit(candidates):
        if not candidates:
            return 0
        bit = candidates & -candidates
        i = bit.bit_length() - 1
        left = candidates ^ bit
        return max(visit(left), weights[i] + visit(left & ~adjacency[i]))

    return visit(sum(1 << i for i in permitted))


def check_dual(n, weights, strict):
    all_weights = (*weights, *(F(1) for _ in range(3 * n)))
    graph = defaultdict(list)
    received = [F(0)] * len(all_weights)
    for (i, j), w in strict.items():
        assert i != j and w > 0
        graph[i].append(j)
        graph[j].append(i)
        received[i] += w
        received[j] += w
    assert tuple(received) == all_weights
    assert sum(strict.values()) == sum(all_weights) / 2
    # Every component of the strictly positive dual is nonbipartite,
    # so its equality rows have only the half-vector solution.
    seen = set()
    for start in range(len(all_weights)):
        if start in seen:
            continue
        parity = {start: 0}
        todo = [start]
        clash = False
        while todo:
            i = todo.pop()
            for j in graph[i]:
                if j in parity:
                    clash |= parity[i] == parity[j]
                else:
                    parity[j] = 1 - parity[i]
                    todo.append(j)
        assert clash
        seen.update(parity)
    return sum(strict.values())


def check_table(n, port_graph, table, *, M=None, prune=False, twins=False):
    boundary, weights, y, offset = make_clique(table, M, prune=prune)
    if twins:
        Q = lcm(*(x.denominator for x in weights))
        groups = []
        starts = [0]
        for w in weights:
            starts.append(starts[-1] + int(Q * w))
            groups.append(tuple(range(starts[-2], starts[-1])))
        dual = {(u, v): Q * w / (len(groups[i]) * len(groups[j]))
                for (i, j), w in y.items() for u, v in product(groups[i], groups[j])}
        selected_costs = (F(1),) * starts[-1]
        attached = [boundary[i] for i, vs in enumerate(groups) for _ in vs]
    else:
        Q, dual, selected_costs, attached = 1, y, weights, boundary
    child_edges = tuple(dual)
    support = covers_of_port_graph(n, port_graph)
    for x in range(1 << n):
        if x not in support:
            assert x not in table
            continue
        allowed = [i for i, m in enumerate(attached) if m & x == m]
        price = sum(selected_costs) - max_independent_price(selected_costs, child_edges, allowed)
        assert price == Q * (table[x] + offset)
    # Separate integer parent check, covering each fixed port by its triangle.
    for bit in (0, 1):
        assert min(bit + a + b for a, b in product((0, 1), repeat=2)
                   if bit + a >= 1 and bit + b >= 1 and a + b >= 1) == 2
    for v in range(n):
        triangle = range(len(selected_costs) + 3 * v, len(selected_costs) + 3 * v + 3)
        dual.update((pair, F(1, 2)) for pair in combinations(triangle, 2))
    half = check_dual(n, selected_costs, dual)
    return half, Q * (min(table.values()) + offset) + 2 * n, len(selected_costs) + 3 * n


def theta_cost(x):
    return -1 if x in (0, 15) else int(x == 3)


def main():
    seed = Random(189)
    comparisons = 0
    for trial in range(200):
        n = seed.randint(0, 4)
        port_graph = [pair for pair in combinations(range(n), 2) if seed.random() < 0.4]
        domain = covers_of_port_graph(n, port_graph)
        initial = {x: F(seed.randint(-9, 9), seed.randint(1, 4)) for x in domain}
        table = {x: min(v for other, v in initial.items() if other & x == other) for x in domain}
        check_table(n, port_graph, table, prune=bool(trial % 2))
        comparisons += 1 << n
    print(f"200 exact weighted graphs, {comparisons} conditioned boundary comparisons and strict dual checks")
    a = check_table(2, [(0, 1)], {1: F(3, 2), 2: F(1), 3: F(1, 2)}, M=3, twins=True)
    assert a == (9, 11, 18)
    print(f"rational-port example (all-half, integer, vertices): {a}")
    obstruction = {x: theta_cost(x) - x.bit_count() for x in range(16)}
    assert all(v >= obstruction[y] for x, v in obstruction.items()
               for y in obstruction if x & y == x)
    polarities = [flip for flip in range(16) if recognize([obstruction[x ^ flip] for x in range(16)])[0]]
    assert polarities == [0, 15]
    assert all(not recognize([obstruction[x ^ flip] for x in range(16)])[1] for flip in polarities)
    b = check_table(4, [], obstruction, M=0, prune=True, twins=True)
    assert b == (20, 31, 40)
    print(f"four-port unit-price obstruction (all-half, integer, vertices): {b}")


if __name__ == "__main__":
    main()

