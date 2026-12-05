from fractions import Fraction as Q
from itertools import product
from random import Random

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "risk-positive-clone-margin-scratch"))
from check_capacity_profiles_full_open import test_shore
from directed_oracle import direct, sets


def transport(hubs, leaves, opened):
    h = len(hubs)
    data = [(m, m, 0, 0) for m in hubs]
    arcs = {}
    for k, (caps, r, free, paid_cap, fee) in enumerate(leaves, h):
        data.append((r, r, free, paid_cap - free if fee is not None else 0))
        for j, cap in enumerate(caps):
            arcs[j, k] = arcs[k, j] = cap
    return direct(data, arcs, [h + i for i in opened])


def private_options(delta, fee):
    if fee is None or delta == 0:
        return {0: 0}
    if delta == 1:
        return {0: 0, 1: fee}
    assert delta == 2
    result = {}
    for uv, iu, iv in product((0, 1), repeat=3):
        if uv + iu == uv + iv == 1:
            result[iu + iv] = iu * fee
    return result


def graph_cost(hubs, leaves):
    caps = [item[0] for item in leaves]
    upper = [min(r, sum(c)) for c, r, _, _, _ in leaves]
    lowers = []
    options = []
    forced_fee = 0
    for i, (_, r, free, paid_cap, fee) in enumerate(leaves):
        lower = r - free
        paid_lower = r - paid_cap
        if lower > upper[i]:
            if fee is None or paid_lower > upper[i]:
                return None
            forced_fee += fee
            lower = paid_lower
            fee = None
        lowers.append(lower)
        options.append(private_options(lower - paid_lower, fee))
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
    costs = [
        sum(cost[r] for r, cost in zip(residual, options)) + forced_fee
        for residual in states
        if all(r in cost for r, cost in zip(residual, options))
    ]
    return min(costs, default=None)


def check(hubs, leaves):
    eligible = [i for i, item in enumerate(leaves) if item[4] is not None]
    costs = [
        sum(leaves[i][4] for i in opened)
        for opened in sets(eligible)
        if transport(hubs, leaves, opened)
    ]
    optimum = min(costs, default=None)
    assert graph_cost(hubs, leaves) == optimum, (hubs, leaves, optimum)
    return 2**len(eligible), optimum


def run():
    rng = Random(905212)
    count = 500
    modes = positive = feasible = 0
    for case in range(count):
        h, n = rng.randrange(1, 5), rng.randrange(1, 6)
        hubs = tuple(rng.randrange(1, n + 5) for _ in range(h))
        leaves = []
        for i in range(n):
            caps = tuple(rng.randrange(4) for _ in range(h))
            r = rng.randrange(1, 8)
            free = rng.randrange(r + 1)
            paid_cap = min(r, free + rng.randrange(3))
            fee = None if rng.randrange(5) == 0 else Q(rng.randrange(7), rng.randrange(1, 5))
            leaves.append((caps, r, free, paid_cap, fee))
        tried, optimum = check(hubs, leaves)
        modes += tried
        feasible += optimum is not None
        positive += optimum is not None and optimum > 0
    tried, optimum = check((7, 8), [((5, 4), 9, 0, 2, Q(4, 3)), ((4, 4), 8, 0, 1, Q(5, 3))])
    assert optimum == Q(4, 3)
    print(f"{count} random partial-opening geometries, {modes} modes, {feasible} feasible, {positive} positive optimum; {tried} modes on partial relief fixture")


if __name__ == "__main__":
    run()

