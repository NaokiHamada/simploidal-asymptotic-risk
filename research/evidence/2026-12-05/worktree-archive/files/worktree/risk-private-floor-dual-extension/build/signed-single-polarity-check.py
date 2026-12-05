"""Exact and cross-checked numerical tests for the single-polarity note."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from random import Random
from runpy import run_path

prior = run_path(str(Path(__file__).with_name("signed-ternary-separator-check.py")))
exact_cut = prior["exact_cut"]
full_submodular = prior["full_submodular"]
polarize = prior["polarize"]


def hamming_extension(table):
    finite = [w for w in table.values() if w is not None]
    L = max(finite) - min(finite) + F(1, 2)
    result = dict(table)
    n = len(next(iter(table)))
    for i in range(n):
        old = result
        result = {}
        for x, w in old.items():
            other = old[x[:i] + (1 - x[i],) + x[i + 1 :]]
            choices = [z for z in (w, None if other is None else other + L) if z is not None]
            result[x] = min(choices, default=None)
    return result, L


def xor_requirements(table, extended):
    domain = {x for x, w in table.items() if w is not None}
    n = len(next(iter(table)))
    active = [i for i in range(n) if len({x[i] for x in domain}) > 1]
    fixed = {i: next(iter(domain))[i] for i in range(n) if i not in active}
    projections = {(i, j): {(x[i], x[j]) for x in domain} for i, j in combinations(active, 2)}
    if any(
        x not in domain and all(x[i] == k for i, k in fixed.items())
        and all((x[i], x[j]) in vals for (i, j), vals in projections.items())
        for x in table
    ):
        return None, None
    pairs = [(i, j, 1 ^ a ^ b) for (i, j), vals in projections.items()
             for a, b in product((0, 1), repeat=2) if (a, b) not in vals]
    # Compare the actual fixed-coordinate face. Its Hamming extension
    # equals the restriction of the full extension to that face.
    face = {x: w for x, w in extended.items() if all(x[i] == b for i, b in fixed.items())}
    for i, j in projections:
        for x in face:
            if x[i] or x[j]:
                continue
            u = x[:i] + (1,) + x[i + 1 :]
            v = x[:j] + (1,) + x[j + 1 :]
            w = u[:j] + (1,) + u[j + 1 :]
            second = face[x] + face[w] - face[u] - face[v]
            if second:
                pairs.append((i, j, int(second > 0)))
    return pairs, fixed


def check_tables():
    rng = Random(1857)
    tested = comparisons = accepted = decomposition = 0
    for trial in range(420):
        n = rng.randint(2, 5)
        states = tuple(product((0, 1), repeat=n))
        if trial % 2:
            soft = [(i, j, F(rng.randint(0, 5), 3)) for i, j in combinations(range(n), 2) if rng.randrange(2)]
            hard = [(i, j) for i, j, _ in soft if rng.randrange(3) == 0]
            weights = [F(rng.randint(-7, 6), 2) for i in range(n)]
            table = {x: (None if any(x[i] > x[j] for i, j in hard) else
                         sum(a * b for a, b in zip(weights, x)) + sum(c for i, j, c in soft if x[i] > x[j]))
                     for x in states}
            table = polarize(table, tuple(rng.randrange(2) for _ in range(n)))
        else:
            table = {x: None if rng.randrange(4) == 0 else F(rng.randint(-2, 5), rng.randint(1, 3)) for x in states}
        support = {x: w for x, w in table.items() if w is not None}
        if not support:
            continue
        ext, L = hamming_extension(table)
        assert all(ext[x] == min(w + L * sum(a != b for a, b in zip(x, y)) for y, w in support.items()) for x in table)
        req, fixed = xor_requirements(table, ext)
        compatible = []
        for flips in states:
            direct = full_submodular(polarize(table, flips))
            xor = req is not None and all(flips[i] ^ flips[j] == b for i, j, b in req)
            assert direct == xor
            comparisons += 1
            if direct:
                compatible.append(flips)
        if compatible:
            accepted += 1
            e = compatible[0]
            adj = {i: set() for i in range(n) if i not in fixed}
            for i, j, _ in req:
                adj[i].add(j)
                adj[j].add(i)
            todo = set(adj)
            components = []
            while todo:
                reached = {todo.pop()}
                while True:
                    spread = reached.union(*(adj[i] for i in reached))
                    if reached == spread:
                        break
                    reached = spread
                todo.difference_update(reached)
                components.append(reached)
            visible = tuple(adj)
            face = {tuple(x[i] ^ e[i] for i in visible): w for x, w in ext.items()
                    if all(x[i] == b for i, b in fixed.items())}
            base = face[(0,) * len(visible)]
            for x, value in face.items():
                assert value == base + sum(face[tuple(b if i in c else 0 for i, b in zip(visible, x))] - base for c in components)
                decomposition += 1
        tested += 1
    return tested, comparisons, accepted, decomposition


def capacity(source_side, arcs):
    return sum(c for u, v, c in arcs if u in source_side and v not in source_side)


def signature_tests():
    rng = Random(2857)
    comparisons = merges = 0
    for _ in range(140):
        n, extra = rng.randint(2, 4), rng.randint(1, 4)
        nodes = list(range(n + extra))
        source, sink = -1, -2
        xy = (*nodes, source, sink)
        arcs = [(u, v, F(rng.randrange(1, 9), rng.randint(1, 4))) for u, v in (rng.sample(xy, 2) for _ in range(17))]
        cuts, values = {}, {}
        for x in product((0, 1), repeat=n):
            visible = {i for i, bit in enumerate(x) if bit}
            candidates = [{source, *visible, *(i for i, bit in enumerate(z, n) if bit)} for z in product((0, 1), repeat=extra)]
            values[x] = min(capacity(side, arcs) for side in candidates)
            cuts[x] = set.intersection(*(side for side in candidates if capacity(side, arcs) == values[x]))
        assert all(cuts[x] <= cuts[y] for x in cuts for y in cuts if all(a <= b for a, b in zip(x, y)))
        groups, rep = {}, {}
        for u in (source, sink, *nodes):
            key = tuple(u in side for side in cuts.values())
            if key not in groups:
                groups[key] = u
            rep[u] = groups[key]
        merged = [(rep[u], rep[v], c) for u, v, c in arcs if rep[u] != rep[v]]
        remaining = sorted(set(rep.values()).difference(range(n)).difference((source, sink)))
        merges += extra - len(remaining)
        for x in values:
            visible = {i for i, bit in enumerate(x) if bit}
            assert values[x] == min(capacity({source, *visible, *(i for i, bit in zip(remaining, z) if bit)}, merged)
                                    for z in product((0, 1), repeat=len(remaining)))
            comparisons += 1
    return comparisons, merges


def check_universal_lp():
    from scipy.optimize import linprog
    from scipy.sparse import lil_matrix

    def oracle(table):
        states = tuple(table)
        n = len(states[0])
        signatures = [v for v in product((0, 1), repeat=len(states))
                      if all(v[i] <= v[j] for i, x in enumerate(states)
                             for j, y in enumerate(states) if all(a <= b for a, b in zip(x, y)))]
        num = len(signatures)
        source = signatures.index((1,) * len(states))
        sink = signatures.index((0,) * len(states))
        vars_ = [signatures.index(tuple(x[i] for x in states)) for i in range(n)]
        edges = [(u, v) for u in range(num) for v in range(num) if u != v]
        m = len(edges)
        width = 1 + m * (1 + len(states))
        eq = lil_matrix((len(states) * num, width))
        ub = lil_matrix((len(states) * m, width))
        rhs = [0] * (len(states) * num)
        for i, x in enumerate(states):
            base = i * num
            start = 1 + m * (i + 1)
            pin = {v: source if b else sink for v, b in zip(vars_, x)}
            eq[base + sink, 0] = 1
            eq[base + source, 0] = 1
            rhs[base + sink] = rhs[base + source] = table[x]
            for j, (u, v) in enumerate(edges):
                if signatures[u][i] and not signatures[v][i]:
                    eq[base + sink, 1 + j] = 1
                a, b = pin.get(u, u), pin.get(v, v)
                if a != b:
                    for w, sign in ((a, 1), (b, -1)):
                        if w != sink:
                            eq[base + w, start + j] += sign
                ub[i * m + j, start + j] = 1
                ub[i * m + j, 1 + j] = -1
        objective = [0] + [1] * m + [0] * (len(states) * m)
        fit = linprog(objective, A_ub=ub.tocsr(), b_ub=[0] * ub.shape[0], A_eq=eq.tocsr(), b_eq=rhs,
                      bounds=[(None, None)] + [(0, None)] * (width - 1), method="highs")
        if not fit.success:
            return False
        saved = [F(float(w)).limit_denominator(100000) for w in fit.x[: 1 + m]]
        constant = saved[0]
        for i, x in enumerate(states):
            def arcs(s, t):
                yield from (({source: s, sink: t}.get(u, u), {source: s, sink: t}.get(v, v), c)
                            for (u, v), c in zip(edges, saved[1:]) if c)
                hard = 1 + sum(saved[1:])
                yield from ((s, v, hard) if b else (v, t, hard) for v, b in zip(vars_, x))
            value, _ = exact_cut([u for u in range(num) if u not in (source, sink)], arcs)
            assert constant + value == table[x]
        return True

    assert oracle({(a, b): F(-a * b) for a, b in product((0, 1), repeat=2)})
    assert not oracle({(a, b): F(a * b) for a, b in product((0, 1), repeat=2)})
    assert oracle({(a, b, c): F(-a * b * c) for a, b, c in product((0, 1), repeat=3)})
    assert oracle({(a, b, c): F(a * b * c - a * b - a * c - b * c) for a, b, c in product((0, 1), repeat=3)})
    print("Universal LP: three positive tables independently certified by exact recovered cuts; one supermodular binary table rejected")


if __name__ == "__main__":
    print("explicit XOR/Hamming checks:", check_tables())
    print("exact contracted cut comparisons and number of merges:", signature_tests())
    check_universal_lp()

