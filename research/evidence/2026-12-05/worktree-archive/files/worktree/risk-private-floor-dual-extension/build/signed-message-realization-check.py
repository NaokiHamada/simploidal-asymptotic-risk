"""Exact evidence for signed-message-realization.md."""

from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from random import Random
from runpy import run_path

vertices = run_path(str(Path(__file__).with_name("signed-convex-rounding-r182-check.py")))["vertices"]


def majority_closed(domain):
    return all(tuple(int(a + b + c >= 2) for a, b, c in zip(x, y, z)) in domain
               for x, y, z in combinations(domain, 3))


def unary_pairs(domain, states, n):
    if not domain:
        return set()
    unary = [{x[i] for x in domain} for i in range(n)]
    binary = {(i, j): {(x[i], x[j]) for x in domain} for i, j in combinations(range(n), 2)}
    return {x for x in states if all(b in vals for b, vals in zip(x, unary))
            and all((x[i], x[j]) in vals for (i, j), vals in binary.items())}


def model(n, table):
    """Induce signed OR rows and separately owned affine objectives."""
    domain = set(table)
    child_rows, parent_rows = [], []
    child_weights, parent_weights = [F(0)] * n, [F(0)] * n
    W_per_port = [F(0)] * n

    def new_var():
        idx = len(child_weights)
        child_weights.append(F(0))
        parent_weights.append(F(0))
        return idx

    def clause(rows, i, observed_i, j, observed_j):
        assert i != j
        rows.append((i, j, 2 * observed_i - 1, 2 * observed_j - 1, observed_i + observed_j - 1))

    if domain and n:
        for i in range(n):
            allowed = {x[i] for x in domain}
            if len(allowed) == 1:
                d = new_var()
                for b in (0, 1):
                    clause(child_rows, i, next(iter(allowed)), d, b)
        for i, j in combinations(range(n), 2):
            present = {(x[i], x[j]) for x in domain}
            for a, b in product((0, 1), repeat=2):
                if (a, b) not in present:
                    clause(child_rows, i, 1 - a, j, 1 - b)
        M = max(table.values()) + F(7, 3)
        child_offset = M
        for ix, (s, val) in enumerate(table.items()):
            t = new_var()
            weight = M - val
            child_weights[t] = weight
            child_offset -= weight
            W_per_port[ix % n] += weight
            for i, b in enumerate(s):
                clause(child_rows, t, 1, i, b)
    elif domain:
        child_offset = table[()]
    else:
        child_offset = F(0)
        u, v = new_var(), new_var()
        for a, b in product((0, 1), repeat=2):
            clause(child_rows, u, a, v, b)
    child_count = len(child_weights)
    parent_offset = F(0)
    for i, assigned in enumerate(W_per_port):
        q = new_var()
        for b in (0, 1):
            clause(parent_rows, q, 1, i, b)
        parent_weights[q] = assigned + F(2, 5)
        parent_offset -= parent_weights[q]
    return child_rows, parent_rows, child_weights, parent_weights, child_offset, parent_offset, child_count


def feasible(bits, rows, unit=1):
    return all(a * bits[i] + b * bits[j] >= d * unit for i, j, a, b, d in rows)


def val(bits, weights):
    return sum(a * b for a, b in zip(bits, weights))


def replay(n, table, *, solve_vertices=False, quarter_grid=False):
    ch, par, wc, wp, cc, cp, nc = model(n, table)
    N = len(wc)
    assert len(wp) == N
    all_rows = ch + par
    assert all(i != j and a in (-1, 1) and b in (-1, 1) for i, j, a, b, d in all_rows)
    half = (F(1, 2),) * N
    assert all(a * half[i] + b * half[j] == d for i, j, a, b, d in all_rows)
    target = cc + cp + val(half, wc) + val(half, wp)
    trace = {}
    for x in product((0, 1), repeat=n):
        got = min((cc + val(x + z, wc[:nc]) for z in product((0, 1), repeat=nc - n)
                   if feasible(x + z, ch)), default=None)
        assert got == table.get(x)
        if got is not None:
            trace[x] = got
        fixed = x + (0,) * (nc - n)
        pcost = min(cp + val(fixed + p, wp) for p in product((0, 1), repeat=N - nc)
                    if feasible(fixed + p, par))
        assert pcost == 0
    assert trace == table
    if solve_vertices:
        actual = vertices(((0, 1),) * N, all_rows) if N else {()}
        objective = [(cc + cp + val(x, wc) + val(x, wp), x) for x in actual]
        assert min(v for v, _ in objective) == target
        assert {x for v, x in objective if v == target} == {half}
    if quarter_grid:
        grid_half = (2,) * N
        grid_weight = tuple(a + b for a, b in zip(wc, wp))
        grid_target = val(grid_half, grid_weight)
        count = 0
        for x in product(range(5), repeat=N):
            if feasible(x, all_rows, 4):
                v = val(x, grid_weight)
                assert (v == grid_target and x == grid_half) or v > grid_target
                count += 1
        assert count
        return count
    return 0


def main():
    domains = {n: [] for n in range(4)}
    for n in range(4):
        states = tuple(product((0, 1), repeat=n))
        for mask in range(1 << len(states)):
            support = {x for i, x in enumerate(states) if mask & (1 << i)}
            check = majority_closed(support)
            assert check == (unary_pairs(support, states, n) == support)
            if check:
                domains[n].append(support)
    print("Support projections match majority for all 256 ternary supports; accepted", len(domains[3]))
    seed = Random(188)
    for n in range(4):
        for support in domains[n]:
            table = {x: F(seed.randint(-9, 9), seed.randint(1, 4)) for x in sorted(support)}
            replay(n, table, solve_vertices=n < 2)
    print("Exact signed child/parent comparisons for all", sum(map(len, domains.values())), "supports up to three bits")
    example = {(0, 0): F(2), (0, 1): F(-1), (1, 1): F(4)}
    quarter = replay(2, example, quarter_grid=True)
    quarter += replay(2, {(1, 0): F(-9, 7)}, quarter_grid=True)
    quarter += replay(2, {}, quarter_grid=True)
    print("Three quarter-grid stress cases:", quarter, "feasible quarter-grid points; unique half minimizers")


if __name__ == "__main__":
    main()

