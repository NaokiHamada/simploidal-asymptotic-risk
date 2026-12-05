from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "risk-positive-clone-margin-scratch"))
from check_capacity_profiles_full_open import reciprocal, test_shore
from directed_oracle import sets


def private_options(lower, fee):
    if fee is None or lower == 0:
        return {0: 0}
    if lower == 1:
        return {0: 0, 1: fee}
    assert lower == 2
    last = {}
    for uv, iu, iv in product((0, 1), repeat=3):
        if uv + iu == uv + iv == 1:
            last[iu + iv] = iu * fee
    return last


def graph_cost(hubs, leaves):
    caps = [item[0] for item in leaves]
    upper = [min(r, sum(c)) for c, r, _, _ in leaves]
    lowers = [max(0, r - free) for _, r, free, _ in leaves]
    forced_fee = 0
    options = []
    for i, (lower, upper_bound) in enumerate(zip(lowers, upper)):
        fee = leaves[i][3]
        if lower > upper_bound:
            if fee is None:
                return None
            forced_fee += fee
            lowers[i] = lower = 0
        options.append(private_options(lower, fee))
    if not test_shore(hubs, caps, upper, False):
        return None
    states = {tuple(lowers)}
    for j, limit in enumerate(hubs):
        next_layer = set()
        for state in states:
            choices = [range(min(d, c[j]) + 1) for c, d in zip(caps, state)]
            for used in product(*choices):
                if sum(used) <= limit:
                    next_layer.add(tuple(d - x for d, x in zip(state, used)))
        states = next_layer
    matching_cost = [
        sum(cost[r] for r, cost in zip(residual, options)) + forced_fee
        for residual in states
        if all(r in cost for r, cost in zip(residual, options))
    ]
    return min(matching_cost, default=None)


def test_instances():
    rng = Random(40895)
    modes = feasible_cases = positive = 0
    for trial in range(300):
        h, n = rng.randrange(1, 5), rng.randrange(1, 6)
        hubs = tuple(rng.randrange(1, n + 3) for _ in range(h))
        leaves = []
        for i in range(n):
            caps = tuple(rng.randrange(4) for _ in range(h))
            r = rng.randrange(0, 6)
            fee = None if rng.randrange(4) == 0 else Q(rng.randrange(7), rng.randrange(1, 5))
            minimum = max(0, r - 2) if fee is not None and r <= sum(caps) + 1 else 0
            free = rng.randrange(minimum, r + 1)
            if fee is not None and r - free > 2 and r - free <= sum(caps):
                free = max(free, r - 2)
            leaves.append((caps, r, free, fee))
        eligible = [i for i, item in enumerate(leaves) if item[3] is not None]
        feasible = []
        for opened in sets(eligible):
            modes += 1
            if reciprocal(hubs, leaves, opened):
                feasible.append(sum(leaves[i][3] for i in opened))
        optimum = min(feasible, default=None)
        assert graph_cost(hubs, leaves) == optimum
        feasible_cases += optimum is not None
        positive += optimum is not None and optimum > 0
    print(f"300 multi-hub instances, {modes} exact clone-flow modes, {feasible_cases} feasible, {positive} positive optimum")


def test_triples():
    possible = tuple(product((0, 1), repeat=3))
    families = modes = 0
    for chosen in sets(range(len(possible))):
        triples = [possible[i] for i in chosen]
        if any(len({t[shore] for t in triples}) < 2 for shore in range(3)):
            continue
        leaves = [
            (tuple(int(v // 2 * 2 + triple[v // 2] == v) for v in range(6)), 3, 0, 1)
            for triple in triples
        ]
        for opened in sets(range(len(triples))):
            closed = set(range(len(triples))) - set(opened)
            disjoint = all(
                len({triples[i][shore] for i in closed}) == len(closed)
                for shore in range(3)
            )
            assert reciprocal((1,) * 6, leaves, opened) == disjoint
            modes += 1
        families += 1
    print(f"{families} 3-D matching incidence families, {modes} exact clone-flow modes")


if __name__ == "__main__":
    test_instances()
    test_triples()

