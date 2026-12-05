"""Scratch exact checks for four-bit separator recognition and construction."""

from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from random import Random
from runpy import run_path

import numpy as np
from scipy.optimize import linprog

prior = run_path(str(Path(__file__).with_name("signed-ternary-separator-check.py")))
Network = prior["Network"]
S = range(16)
BITS = (1, 2, 4, 8)
INTERACTIONS = [x for x in S if x.bit_count() >= 2]


def mobius(values):
    a = list(values)
    for bit in BITS:
        for x in S:
            if x & bit:
                a[x] -= a[x ^ bit]
    return a


def recognize(values):
    a = mobius(values)
    slices, sep = [], []
    for i, j in combinations(BITS, 2):
        k, ell = (x for x in BITS if x not in (i, j))
        slices.extend([a[i | j], a[i | j] + a[i | j | k], a[i | j] + a[i | j | ell],
                       a[i | j] + a[i | j | k] + a[i | j | ell] + a[15]])
        sep.append(a[i | j] + a[k | ell] + a[i | j | k] + a[i | j | ell])
    return max(slices) <= 0, max(sep) <= 0


def all_fans():
    for family_mask in range(1, 1 << 16):
        family = [a for a in S if (family_mask >> a) & 1]
        U = 0
        for a in family:
            U |= a
        if any(a | b != U or a & b in (a, b) for a, b in combinations(family, 2)):
            continue
        values = tuple(-2 if x & U == U else -int(any(x & a == a for a in family)) for x in S)
        yield family, U, values


def min_gadget(family, U, visible):
    if len(family) <= 2:
        weight = 2 if len(family) == 1 else 1
        return sum(min(0, weight * (sum(not (visible & i) for i in BITS if a & i) - 1)) for a in family)
    missing = [U ^ a for a in family]
    K = U
    for m in missing:
        K &= ~m
    ones = [int(visible & m == m) for m in missing]
    values = []
    for t in (0, 1):
        for z in product((0, 1), repeat=len(missing)):
            if any(value > feasible or (m.bit_count() == 1 and value != feasible)
                   for value, feasible, m in zip(z, ones, missing)):
                continue
            values.append(t * (len(family) - 2 - sum(z) + 2 * sum(not (visible & i) for i in BITS if K & i)))
    return min(values)


def witness_fan_lp():
    all_values, columns, count = [], {}, 0
    for family, U, values in all_fans():
        count += 1
        assert all(min_gadget(family, U, x) == values[x] for x in S)
        if len(family) >= 3:
            assert sum((U ^ a).bit_count() > 1 for a in family) <= 1
        for values in (values, values[::-1]):
            assert all(recognize(values))
            a = mobius(values)
            v = tuple(a[m] for m in INTERACTIONS)
            if any(v):
                columns[v] = values
            all_values.append(values)
    assert count == 86 and len(columns) == 96
    vectors = tuple(columns)
    system = np.asarray(vectors, dtype=float).T
    rng = Random(1944)
    test_tables = []
    for trial in range(475):
        base = [F(rng.randint(-3, 3), 3)] * 16
        for i in BITS:
            coeff = F(rng.randint(-3, 3), rng.randint(1, 4))
            base = [v + (coeff if x & i else 0) for x, v in enumerate(base)]
        for _ in range(rng.randint(1, 6)):
            sample = rng.choice(all_values)
            weight = F(rng.randint(0 if trial % 3 else -1, 4), rng.randint(1, 5))
            base = [cur + weight * v for cur, v in zip(base, sample)]
        if not trial % 4:
            atom = rng.choice([x for x in S if x.bit_count() == 2])
            magnitude = F(rng.randint(1, 7), rng.randint(1, 5))
            base = [v + magnitude * theta(atom, x) for x, v in enumerate(base)]
        test_tables.append(tuple(base))
    totals = [0, 0, 0]
    for values in test_tables + [tuple(theta(atom, x) for x in S) for atom in S if atom.bit_count() == 2]:
        a = mobius(values)
        rhs = [a[i] for i in INTERACTIONS]
        fit = linprog(np.ones(len(vectors)), A_eq=system, b_eq=np.array(rhs, dtype=float),
                      bounds=(0, None), method="highs")
        sub, sep = recognize(values)
        assert fit.success == (sub and sep)
        totals[0] += sub and not sep
        if fit.success:
            active = {j: F(float(w)).limit_denominator(100000) for j, w in enumerate(fit.x) if w > 1e-9}
            assert len(active) <= 11
            assert [sum(w * vectors[j][i] for j, w in active.items()) for i in range(11)] == rhs
            reconstructed = [sum(w * columns[vectors[j]][x] for j, w in active.items()) for x in S]
            delta = [a - b for a, b in zip(values, reconstructed)]
            assert all(mobius(delta)[m] == 0 for m in INTERACTIONS)
            totals[1] += 1
            totals[2] = max(totals[2], len(active))
        else:
            assert fit.status == 2
    return count, vectors, totals, test_tables


def theta(t, x):
    return -1 if x in (0, 15) else int(x == t)


def obstruction():
    a = mobius([theta(3, x) for x in S])
    assert a[3] == 0 and a[12] == -1 and a[13] == a[14] == 1
    accepted = [flip for flip in S if recognize([theta(3, x ^ flip) for x in S])[0]]
    assert accepted == [0, 15] and not any(recognize([theta(3, x ^ flip) for x in S])[1] for flip in accepted)
    half = (F(1, 2),) * 4
    total_costs = []
    for x in product((0, 1), repeat=4):
        mismatch = tuple(1 - b if i < 2 else b for i, b in enumerate(x))
        private = []
        for u, v, *y in product((0, 1), repeat=6):
            if all(u <= 1 - b and v <= b for b in x) and all(a <= b for a, b in zip(y, mismatch)) and sum(y) <= 1:
                private.append(1 - u - v - sum(y))
            row_sum = sum(F(1, 4) * (1 - b - u + b - v) for b in x) + sum(b - a for a, b in zip(y, mismatch))
            assert row_sum == 1 + sum(mismatch) - u - v - sum(y)
        mask = sum(w * b for w, b in zip(BITS, x))
        assert min(private) == theta(3, mask)
        total_costs.append(min(private) + sum(mismatch))
    assert sum(half) + 1 - F(1, 2) - F(1, 2) - sum(half) == 0
    assert min(total_costs) == 1


def quartic_root(r):
    m = 4 * r
    graph = Network()
    graph.vertices.update(range(2 * m))
    graph.constant = F(m + 3 * r)
    graph.weights.update({i: F(1) if i < m else F(-1) for i in range(2 * m)})
    graph.hard.extend((v, u) for u, v in product(range(m), range(m, 2 * m)))
    for i in range(r):
        aux = "quartic", i
        graph.vertices.add(aux)
        graph.weights[aux] += F(3)
        for u in range(4 * i, 4 * i + 4):
            graph.add_pair(aux, u, F(-1))
    val, side = graph.solve()
    assert val == 6 * r
    return val





def two_auxiliary_lp(test_tables):
    """Use the 19 published templates, including their intermediate patterns."""
    pairs = tuple(combinations(range(6), 2))
    width = 1 + 6 + len(pairs)

    def vector(x, z):
        bits = tuple(int(bool(x & i)) for i in BITS) + z
        return (1, *bits, *(bits[i] * bits[j] for i, j in pairs))

    pairs_of_ports = tuple(x for x in S if x.bit_count() == 2)
    exceptions = [(), *((x,) for x in pairs_of_ports),
                  *((x, y) for x, y in combinations(pairs_of_ports, 2) if x & y)]
    assert len(exceptions) == 19
    templates = [
        {x: vector(x, (int(x.bit_count() >= 3), int(x.bit_count() >= 2 and x not in excluded))) for x in S}
        for excluded in exceptions
    ]
    rows = [vector(x, z) for x in S for z in product((0, 1), repeat=2)]
    for_x = [x for x in S for _ in range(4)]
    objective = [0] * width
    accepted, intermediate = set(), 0
    generated = [values for _, _, upper in all_fans() for values in (upper, upper[::-1])]
    for phase in (generated, test_tables):
        for values in phase:
            if not all(recognize(values)):
                continue
            coeff = mobius(values)
            reduced = tuple(value - coeff[0] - sum(coeff[i] for i in BITS if x & i) for x, value in enumerate(values))
            if reduced in accepted or not any(reduced):
                continue
            for index, chosen in enumerate(templates):
                fit = linprog(objective, A_ub=-np.asarray(rows, dtype=float), b_ub=[-reduced[x] for x in for_x],
                              A_eq=np.asarray(list(chosen.values()), dtype=float), b_eq=np.array(reduced, dtype=float),
                              bounds=[(None, None)] * 7 + [(None, 0)] * (width - 7), method="highs")
                if fit.success:
                    break
                assert fit.status == 2
            else:
                raise AssertionError(reduced)
            q = tuple(F(float(w)).limit_denominator(100000) for w in fit.x)
            assert all(w <= 0 for w in q[7:])
            assert all(sum(a * b for a, b in zip(q, row)) == reduced[x] for x, row in chosen.items())
            assert all(sum(a * b for a, b in zip(q, row)) >= reduced[x] for x, row in zip(for_x, rows))
            accepted.add(reduced)
            intermediate += index > 0
        print(f"Cumulative exact two-aux certificates: {len(accepted)}; {intermediate} use non-default templates")


if __name__ == "__main__":
    count, vectors, totals, test_tables = witness_fan_lp()
    two_auxiliary_lp(test_tables)
    print(f"{count} upper fan families, {len(vectors)} distinct nonzero interaction columns")
    print(f"481 LP comparisons: {totals[0]} submodular but Sep failures; {totals[1]} exact rational witnesses, max {totals[2]} active")
    obstruction()
    print("All 16 signed obstruction child states and exact LP lower-bound row sum checked")
    for r in (1, 3, 10, 25):
        print(f"Admitted four-port triangle arrangement r={r}, one root cut optimum {quartic_root(r)}")




