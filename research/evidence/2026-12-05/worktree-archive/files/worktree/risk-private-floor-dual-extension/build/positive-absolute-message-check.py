"""Check finite LP and exact certificates for absolute positive cover messages."""

from fractions import Fraction as F
from itertools import combinations, product
from random import Random

import numpy as np
from scipy.optimize import linprog


def selected_covers(n, edges):
    return {m for m in range(1 << n) if all(m & (1 << i) or m & (1 << j) for i, j in edges)}


def compatible_model(n, domain):
    domain = tuple(sorted(domain))
    m = len(domain)
    ALL = (1 << m) - 1
    patterns = tuple(range(1, ALL))
    port_patterns = [sum((1 << k) for k, s in enumerate(domain) if s & (1 << i)) for i in range(n)]
    internal = [((1 << i) | (1 << j)) for i, j in combinations(range(len(patterns)), 2)
                if patterns[i] | patterns[j] == ALL]
    ports = [(1 << i, j) for i, p in enumerate(patterns) for j, q in enumerate(port_patterns)
             if p | q == ALL]
    all_covers = [mask for mask in range(1 << len(patterns))
                  if all(mask & edge for edge in internal)]
    design, conditioned = {}, {}
    for k, state in enumerate(domain):
        fixed_forced = 0
        for v, port in ports:
            if not state & (1 << port):
                fixed_forced |= v
        design[state] = sum((1 << i) for i, p in enumerate(patterns) if p & (1 << k))
        conditioned[state] = tuple(mask for mask in all_covers if mask & fixed_forced == fixed_forced)
        assert design[state] in conditioned[state]
    return patterns, design, conditioned


def exact_certificate(table, design, conditioned, weights, price, shift):
    assert all(w >= 0 for w in weights) and price >= 0 and shift >= 0
    for state in table:
        a = table[state] + shift
        assert price + sum(w for i, w in enumerate(weights) if design[state] & (1 << i)) == a
        assert min(price + sum(w for i, w in enumerate(weights) if mask & (1 << i))
                   for mask in conditioned[state]) == a


def solve_shift(table, graph):
    patterns, design, conditioned = graph
    index = len(patterns)

    def row(mask):
        return [int(bool(mask & (1 << i))) for i in range(index)] + [1, -1]

    aeq = [row(mask) for mask in design.values()]
    beq = [float(table[x]) for x in design]
    aub = [[-z for z in row(mask)] for masks in conditioned.values() for mask in masks]
    bub = [-float(table[x]) for x, masks in conditioned.items() for mask in masks]
    result = linprog([0] * (index + 1) + [1], A_eq=np.asarray(aeq), b_eq=beq,
                     A_ub=np.asarray(aub), b_ub=bub, bounds=(0, None), method="highs")
    assert result.success == all(table[x] >= table[y] for x in table for y in table if x & y == x)
    if not result.success:
        assert result.status == 2
        return None
    rational = tuple(F(float(t)).limit_denominator(1000000) for t in result.x)
    exact_certificate(table, design, conditioned, rational[:index], rational[index], rational[-1])
    return rational[-1]


def direct(n, weights, edges, domain):
    states = tuple(sorted(domain))
    private_count = len(weights) - n
    result = {}
    covers = {}
    for state in states:
        feasible = [m for m in range(1 << private_count)
                    if all((state | (m << n)) & (1 << i) or (state | (m << n)) & (1 << j)
                           for i, j in edges)]
        target = min((sum(weights[n + i] for i in range(private_count) if m & (1 << i)), m)
                     for m in feasible)
        result[state], covers[state] = target
    return result, covers


def random_actual():
    rng = Random(190)
    n = 2
    result = [0, 0, 0]
    for trial in range(180):
        K = rng.randint(1, 8) + n
        edges = [e for e in combinations(range(K), 2) if rng.random() < .45]
        if trial % 3 == 0:
            # An isolated weighted edge creates all-one and all-zero witness patterns.
            edges.append((K, K + 1))
            K += 2
        weights = [F(rng.randint(1, 6), rng.randint(1, 3)) for _ in range(K)]
        domain = selected_covers(n, [e for e in edges if e[1] < n])
        patterns, design, conditioned = compatible_model(n, domain)
        costs, witnesses = direct(n, weights, edges, domain)
        aggregate = [F(0)] * len(patterns)
        all_selected_mass = F(0)
        for i in range(K - n):
            signature = sum((1 << k) for k, x in enumerate(sorted(domain)) if witnesses[x] & (1 << i))
            if signature == (1 << len(domain)) - 1:
                all_selected_mass += weights[n + i]
            elif signature == 0:
                result[1] += 1
            else:
                aggregate[signature - 1] += weights[n + i]
        exact_certificate(costs, design, conditioned, aggregate, all_selected_mass, F(0))
        result[0] += 1
        result[2] += all_selected_mass > 0
    return result


def two_ports():
    rng = Random(191)
    domain = set(range(4))
    graph = compatible_model(2, domain)
    tables = [(0, 0, 0, 2), (1, 1, 1, 3), (-1, 0, 0, 0), (0, 1, 1, 2)]
    for _ in range(210):
        a = F(rng.randint(-5, 6), rng.randint(1, 4))
        b = a + F(rng.randint(0, 6), rng.randint(1, 4))
        c = a + F(rng.randint(0, 6), rng.randint(1, 4))
        d = max(b, c) + F(rng.randint(0, 6), rng.randint(1, 4))
        tables.append((a, b, c, d))
    for a, b, c, d in tables:
        # Solver uses selected port bitsets, whereas the tuple is omitted-port order.
        f = {3 ^ i: F(v) for i, v in enumerate((a, b, c, d))}
        got = solve_shift(f, graph)
        assert got == max(F(0), -a, d - b - c)
    assert solve_shift({0: 0, 1: 1, 2: 1, 3: 0}, graph) is None
    shifted = {x: F(1, 2) for x in (1, 2, 3)}
    assert solve_shift(shifted, compatible_model(2, shifted)) == 0
    assert solve_shift({0: F(-2)}, compatible_model(0, {0})) == 2
    return len(tables)


def three_ports():
    g = lambda x: F(5, 2) if x == 7 else F(3, 2)
    assert all(g(a | b) <= g(a) + g(b) for a, b in product(range(8), repeat=2))
    a, b, c = 3, 5, 6
    majority = (a & b) | (a & c) | (b & c)
    shift = 2 * g(majority) - g(a) - g(b) - g(c)
    assert shift == F(1, 2)
    triangle = [(3 + i, 3 + j) for i, j in combinations(range(3), 2)] + [(i, i + 3) for i in range(3)]
    realized, _ = direct(3, [F(1)] * 6, triangle, set(range(8)))
    assert all(realized[x] == g(x ^ 7) + shift for x in range(8))
    return shift


if __name__ == "__main__":
    print("Actual graph quotient certificates (graphs, removed all-zero vertices, nonzero constants):", random_actual())
    print("Exact two-port closed-form comparisons with rational LP feasibility witnesses:", two_ports())
    print("Three-port majority obstruction and attained minimum shift:", three_ports())

