"""Exact replay of the unit-price cover-message examples."""

from fractions import Fraction as F
from itertools import combinations
from pathlib import Path
from random import Random
from runpy import run_path

import numpy as np
from scipy.optimize import Bounds, LinearConstraint, milp

absolute_check = run_path(
    str(Path(__file__).parent.parent.parent / "risk-private-floor-dual-extension"
        / "build" / "positive-absolute-message-check.py")
)
compatible_model = absolute_check["compatible_model"]
exact_certificate = absolute_check["exact_certificate"]


def omit_table(p):
    Z = ("Z",)
    X = [("X", i) for i in range(p)]
    Y = [("Y", i, j) for i, j in combinations(range(p), 2)]
    base = {frozenset(): 0}
    base.update((frozenset((v,)), 2) for v in (*X, *Y))
    for i, j in combinations(range(p), 2):
        base[frozenset((X[i], ("Y", i, j)))] = 2
        base[frozenset((X[j], ("Y", i, j)))] = 3
    return {**base, **{A | {Z}: 4 for A in base}}


def atom_realization(r, p):
    n = 1 << r
    sets = {
        ("X", i): {u for u in range(n) if ((i + 1) & u).bit_count() % 2}
        for i in range(p)
    }
    sets.update({("Y", i, j): sets[("X", i)] for i, j in combinations(range(p), 2)})
    sets["Z",] = set(range(n))
    assert all(len(sets["X", i]) == n // 2 for i in range(p))
    assert all(len(sets["X", i] & sets["X", j]) == n // 4 for i, j in combinations(range(p), 2))
    expected = omit_table(p)
    assert all(F(4, n) * len(set().union(*(sets[v] for v in A))) == want for A, want in expected.items())
    return len(expected)


def shift_one():
    N = {("X", 0): "uab", ("X", 1): "uac", ("X", 2): "bc", ("X", 3): "ubc", ("Z",): "uabcd"}
    for i, j in combinations(range(4), 2):
        N["Y", i, j] = {0: "uab", 1: "uac", 2: "abc"}[i]
    expected = omit_table(4)
    for A, g in expected.items():
        forced = set().union(*(N[v] for v in A))
        feasible = [set(chosen) for k in range(6) for chosen in combinations("uabcd", k)
                    if forced <= set(chosen) and set(chosen) & {"u", "a"}]
        assert min(map(len, feasible)) == g + 1
    return len(expected)


def two_port_ilp():
    rng = Random(192)
    patterns, design, conditioned = compatible_model(2, set(range(4)))
    n = len(patterns)

    def row(mask):
        return [int(bool(mask & (1 << i))) for i in range(n)] + [1, -1]

    all_rows, states = [], []
    for x, masks in conditioned.items():
        for mask in masks:
            all_rows.append(row(mask))
            states.append(x)
    neq = len(design)
    matrix = np.asarray([*(row(mask) for mask in design.values()), *all_rows])
    for _ in range(50):
        a = rng.randint(-6, 5)
        b, c = a + rng.randrange(6), a + rng.randrange(6)
        d = max(b, c) + rng.randrange(6)
        table = {3 ^ x: value for x, value in enumerate((a, b, c, d))}
        lower = [*(table[x] for x in design), *(table[x] for x in states)]
        upper = [*lower[:neq], *([np.inf] * len(states))]
        assert len(matrix) == len(lower)
        solved = milp(c=[0] * (n + 1) + [1], integrality=np.ones(n + 2),
                      bounds=Bounds(0, np.inf), constraints=LinearConstraint(matrix, lower, upper))
        assert solved.success
        cert = tuple(int(round(x)) for x in solved.x)
        assert cert[-1] == max(0, -a, d - b - c)
        exact_certificate(table, design, conditioned, cert[:n], cert[n], cert[-1])
    return 50


if __name__ == "__main__":
    print("11-port 2g unit realization and g+1 unit shift verified on", atom_realization(3, 4), shift_one(), "states")
    for r in (3, 4, 5):
        print(f"F2^{r} family: {atom_realization(r, (1 << r) - 1)} conditioned costs, scale {1 << (r - 2)}")
    print("Two-port exact integer-program witness checks:", two_port_ilp())

