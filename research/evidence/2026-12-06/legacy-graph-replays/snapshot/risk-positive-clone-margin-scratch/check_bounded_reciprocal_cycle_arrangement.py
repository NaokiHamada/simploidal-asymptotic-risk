from fractions import Fraction as Q
from itertools import combinations, product
from random import Random

from check_directional_excess_cycle_rank import forest
from directed_oracle import direct


def canonical(rows):
    bounds = {}
    for a, b in rows:
        norm = next((abs(x) for x in a if x), Q(1))
        key = tuple(Q(x, norm) for x in a)
        b = Q(b, norm)
        if not any(key) and b >= 0:
            continue
        bounds[key] = min(bounds.get(key, b), b)
    return tuple(bounds.items())


def fourier_motzkin(rows, count):
    layers = []
    rows = canonical(rows)
    for _ in range(count):
        layers.append(rows)
        plus, minus, zero = [], [], []
        for a, b in rows:
            if a[-1] > 0:
                plus.append((tuple(x / a[-1] for x in a[:-1]), b / a[-1]))
            elif a[-1] < 0:
                minus.append((tuple(-x / a[-1] for x in a[:-1]), -b / a[-1]))
            else:
                zero.append((a[:-1], b))
        zero.extend((tuple(u + v for u, v in zip(a, b)), x + y)
                    for a, x in plus for b, y in minus)
        rows = canonical(zero)
    return rows, layers


def evaluate(a, x):
    return sum(u * v for u, v in zip(a, x))


def restore(t, layers):
    solved = list(t)
    for rows in reversed(layers):
        lower, upper = [], []
        for a, b in rows:
            remain = b - evaluate(a[:-1], solved)
            if a[-1] > 0:
                upper.append(remain / a[-1])
            elif a[-1] < 0:
                lower.append(remain / a[-1])
            else:
                assert remain >= 0
        value = max(lower) if lower else min(upper, default=0)
        assert not upper or value <= min(upper)
        solved.append(value)
    return solved[len(t):]


def inside(rows, t):
    return all(evaluate(a, t) <= b for a, b in rows)


def intersection(rows):
    dim = len(rows)
    matrix = [list(a) + [b] for a, b in rows]
    for k in range(dim):
        pivot = next((i for i in range(k, dim) if matrix[i][k]), None)
        if pivot is None:
            return None
        matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
        scale = matrix[k][k]
        matrix[k] = [x / scale for x in matrix[k]]
        for i in range(dim):
            if i != k:
                scale = matrix[i][k]
                matrix[i] = [a - scale * b for a, b in zip(matrix[i], matrix[k])]
    return tuple(row[-1] for row in matrix)


def project_solve(margins, arcs, modes):
    n = len(margins)
    edges = [(i, j, 1) for i, j in combinations(range(n), 2) if arcs.get((i, j), 0) or arcs.get((j, i), 0)]
    components, _, chords = forest(n, edges)
    diff = [r - s for r, s in margins]
    if any(sum(diff[v] for v, _, _ in component) for component in components):
        return None, 0, len(chords), 0
    k = len(chords)
    net = [[Q(0)] * (k + 1) for _ in edges]
    remainder = [[Q(0)] * k + [d] for d in diff]
    for i, e in enumerate(chords):
        u, v, _ = edges[e]
        net[e][i] = 1
        remainder[u][i] -= 1
        remainder[v][i] += 1
    for comp in components:
        for v, parent, edge in reversed(comp[1:]):
            factor = 1 if edges[edge][0] == v else -1
            net[edge] = [factor * x for x in remainder[v]]
            remainder[parent] = [x + y for x, y in zip(remainder[parent], remainder[v])]
        assert not any(remainder[comp[0][0]])

    global_rows, mutual, one_way = [], [], {}
    avg_budget = [[Q(0)] * k + [Q(r + s, 2)] for r, s in margins]

    def upper(expr, value):
        return tuple(expr[:-1]), value - expr[-1]

    def neg(expr):
        return [-x for x in expr]

    for e, ((u, v, _), y) in enumerate(zip(edges, net)):
        fwd, bwd = arcs.get((u, v), 0), arcs.get((v, u), 0)
        global_rows.extend((upper(y, fwd), upper(neg(y), bwd)))
        if fwd and bwd:
            mutual.append((u, v, e))
        else:
            sign = 1 if fwd else -1
            q = [sign * Q(x, 2) for x in y]
            avg_budget[u] = [a - b for a, b in zip(avg_budget[u], q)]
            avg_budget[v] = [a - b for a, b in zip(avg_budget[v], q)]
            one_way[e] = q
    block_comps, location, _ = forest(n, mutual)
    block_edges = [[] for c in block_comps]
    for u, v, e in mutual:
        block_edges[location[u]].append(e)

    all_projections = []
    hyperplanes = set()

    def add_planes(rows):
        for a, b in rows:
            scale = next((u for u in a if u), None)
            if scale is not None:
                hyperplanes.add((tuple(Q(x, scale) for x in a), Q(b, scale)))

    add_planes(global_rows)
    for comp, internal in zip(block_comps, block_edges):
        vertices = [v for v, _, _ in comp]
        m = len(internal)
        shared = []
        diagonal = {v: avg_budget[v][:-1] + [0] * m + avg_budget[v][-1:] for v in vertices}
        for i, e in enumerate(internal):
            u, v, _ = edges[e]
            half = [Q(x, 2) for x in net[e]]
            for coeff, cap in ((half, arcs[u, v]), (neg(half), arcs[v, u])):
                expression = coeff[:-1] + [0] * m + coeff[-1:]
                expression[k + i] = 1
                shared.extend((upper(expression, cap), upper(neg(expression), 0)))
            diagonal[u][k + i] = diagonal[v][k + i] = -1
        block = []
        for choice in product(*(modes[v] for v in vertices)):
            rows = list(shared)
            for v, (cap, fee) in zip(vertices, choice):
                rows.extend((upper(diagonal[v], cap), upper(neg(diagonal[v]), 0)))
            projected, layers = fourier_motzkin(rows, m)
            add_planes(projected)
            block.append((sum(fee for cap, fee in choice), projected, layers, diagonal, choice, internal, vertices))
        all_projections.append(block)

    optimum, accepted, candidates = None, None, 0
    points = {t for rows in combinations(hyperplanes, k) if (t := intersection(rows)) is not None}
    for t in points:
        candidates += 1
        if not inside(global_rows, t):
            continue
        chosen = []
        for block in all_projections:
            best = min((item for item in block if inside(item[1], t)), key=lambda x: x[0], default=None)
            if best is None:
                break
            chosen.append(best)
        if len(chosen) == len(all_projections):
            fee = sum(m[0] for m in chosen)
            if optimum is None or fee < optimum:
                optimum, accepted = fee, (t, chosen)
    width = max(map(len, block_comps), default=0)
    if accepted is None:
        return None, candidates, k, width

    t, chosen = accepted
    means = {e: evaluate(q[:-1], t) + q[-1] for e, q in one_way.items()}
    flows = {}
    for fee, rows, layers, diagonal, choice, internal, vertices in chosen:
        values = restore(t, layers)
        means.update(zip(internal, values))
        for v, (cap, p) in zip(vertices, choice):
            a = diagonal[v]
            q = evaluate(a[:-1], (*t, *values)) + a[-1]
            assert 0 <= q <= cap
            flows[v, v] = q
    for e, ((u, v, _), y) in enumerate(zip(edges, net)):
        net_value = evaluate(y[:-1], t) + y[-1]
        flows[u, v] = means[e] + Q(net_value, 2)
        flows[v, u] = means[e] - Q(net_value, 2)
        assert 0 <= flows[u, v] <= arcs.get((u, v), 0)
        assert 0 <= flows[v, u] <= arcs.get((v, u), 0)
    for i, (r, s) in enumerate(margins):
        assert r == sum(a for (u, v), a in flows.items() if u == i)
        assert s == sum(a for (u, v), a in flows.items() if v == i)
    return optimum, candidates, k, width


def check(margins, arcs, modes):
    best, tested = None, 0
    for choice in product(*modes):
        tested += 1
        if direct([(r, s, c, 0) for (r, s), (c, fee) in zip(margins, choice)], arcs, ()):
            fee = sum(fee for cap, fee in choice)
            best = fee if best is None else min(best, fee)
    got, count, k, w = project_solve(margins, arcs, modes)
    assert got == best, (margins, arcs, modes, got, best)
    return tested, count, k, w


def rank_three_tournament():
    pairs = ((0, 1), (1, 2), (2, 0), (0, 3), (3, 1), (2, 3))
    arcs = {pair: Q(2 * i + 3, i + 2) for i, pair in enumerate(pairs)}
    diagonal = [Q(i, 7) for i in range(4)]
    margins = [(diagonal[i] + sum(c / 2 for (a, b), c in arcs.items() if a == i),
                diagonal[i] + sum(c / 2 for (a, b), c in arcs.items() if b == i)) for i in range(4)]
    modes = [[(0, 0), (1, Q(i + 3, 5))] for i in range(4)]
    result = check(margins, arcs, modes)
    assert result[2:] == (3, 1)
    return result


if __name__ == '__main__':
    arcs = {(h + u, h + v): 3 for h in (0, 3) for u, v in ((0, 1), (1, 2), (2, 0))}
    special = check([(1, 1)] * 6, arcs, [[(0, 0)]] * 6)
    assert special[2:] == (2, 1)   # Rank-two parameter domain, but its feasible set is a point.
    force = Q(1, 2**157 + 7)
    rational_modes = [[(0, 0), (1, 2), (2, 4)], [(0, 0), (2, 3)]]
    extra = check([(force + 1, 1), (1, force + 1)], {(0, 1): 1, (1, 0): 1}, rational_modes)
    rows = [special, extra, rank_three_tournament()]
    rng = Random(263)
    for case in range(190):
        n = rng.randint(2, 5)
        tree = [tuple(sorted((rng.randrange(i), i))) for i in range(1, n) if rng.randrange(6)]
        unused = set(combinations(range(n), 2)) - set(tree)
        edges = tree + rng.sample(sorted(unused), min(case % 3, len(unused)))
        graph = {}
        r, s = [Q(0)] * n, [Q(0)] * n
        for a, b in edges:
            f = Q(rng.randrange(5), rng.randint(1, 4))
            g = Q(rng.randrange(5), rng.randint(1, 4))
            graph[a, b], graph[b, a] = f, g
            x, y = f * Q(rng.randrange(3), 2), g * Q(rng.randrange(3), 2)
            r[a] += x
            s[b] += x
            r[b] += y
            s[a] += y
        for i in range(n):
            d = Q(rng.randrange(5), rng.randint(1, 4))
            r[i] += d
            s[i] += d
        if case % 5 == 0:
            r[0] += 1
            s[-1] += 1
        modes = [[(0, 0), *((Q(j, rng.randint(1, 4)), Q(rng.randrange(9), rng.randint(1, 6)))
                             for j in range(1, rng.randint(1, 3) + 1))] for i in range(n)]
        rows.append(check(list(zip(r, s)), graph, modes))
    print(f'{len(rows)} cases, {sum(row[0] for row in rows)} original fixed-mode flow comparisons, '
          f'{sum(row[1] for row in rows)} exact hyperplane intersections, '
          f'max beta {max(row[2] for row in rows)}, max reciprocal block size {max(row[3] for row in rows)}')
