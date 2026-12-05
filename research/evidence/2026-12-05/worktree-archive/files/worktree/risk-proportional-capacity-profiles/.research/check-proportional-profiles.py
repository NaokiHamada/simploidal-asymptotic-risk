from fractions import Fraction as Q
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "risk-positive-clone-margin-scratch"))
from check_capacity_profiles_full_open import reciprocal
from check_variable_hub_full_open import prepare
from directed_oracle import sets


def prefix_table(order, lowers, multipliers, allowed, price, bound, *, exact):
    table = {(0, 0): (0, ())}
    for i in order:
        updated = {}

        def consider(key, value):
            if key[0] <= bound and (key not in updated or value[0] < updated[key][0]):
                updated[key] = value

        for (index, mass), (score, closed) in table.items():
            prefix = (*closed, i)
            if exact:
                consider((index, mass), (score + price[i], closed))
                if allowed(prefix):
                    consider((index + lowers[i], mass + multipliers[i]), (score, prefix))
            else:
                consider((index + price[i], mass), (score, closed))
                if allowed(prefix):
                    consider((index, mass + multipliers[i]), (score + lowers[i], prefix))
        table = updated
    return table


def run():
    rng = Random(20261204)
    modes = exact_checks = approximation_checks = nontrivial = integer_states = 0
    count = 250
    for case in range(count):
        h, n = rng.randrange(1, 7), rng.randrange(1, 8)
        unit = case % 2 == 0
        base = (1,) * h if unit else tuple(Q(rng.randrange(1, 11), 4) for _ in range(h))
        multipliers = [rng.randrange(1, 7) for _ in range(n)]
        leaves = []
        for a in multipliers:
            capacities = tuple(a * c for c in base)
            margin = rng.randrange(1, 1 + h * 7)
            free = rng.randrange(margin + 1)
            if not unit:
                margin, free = Q(margin, 3), Q(free, 5)
            fee = None if rng.randrange(6) == 0 else Q(rng.randrange(17), rng.randrange(1, 7))
            leaves.append((capacities, margin, free, fee))
        hubs = tuple(Q(rng.randrange(0, n * 5 + 1), 3) for _ in range(h))
        eligible = tuple(i for i, leaf in enumerate(leaves) if leaf[3] is not None)
        feasible = {}
        for opened in sets(eligible):
            modes += 1
            if reciprocal(hubs, leaves, opened):
                feasible[frozenset(opened)] = sum(leaves[i][3] for i in opened)
        data = prepare(hubs, leaves, remove_zeros=False)
        if data is None:
            assert not feasible
            continue
        assert feasible
        lowers, forced, order, allowed = data
        order = sorted(order, key=lambda i: lowers[i] / multipliers[i], reverse=True)
        opt = min(feasible.values())
        true = {i: leaves[i][3] for i in eligible}
        forced_cost = sum(true[i] for i in forced)
        bins = {i: int(2 * true[i]) for i in order}
        bound = sum(bins.values())
        table = prefix_table(order, lowers, multipliers, allowed, bins, bound, exact=False)
        expected = {}
        for opened in feasible:
            closed = set(order) - opened
            key = sum(bins[i] for i in opened if i in bins), sum(multipliers[i] for i in closed)
            score = sum(lowers[i] for i in closed)
            expected[key] = min(score, expected.get(key, score))
        assert {key: val[0] for key, val in table.items()} == expected
        integer_states += len(expected)
        if unit:
            bound = h * sum(multipliers)
            exact = prefix_table(order, lowers, multipliers, allowed, true, bound, exact=True)
            assert min(a[0] for a in exact.values()) + forced_cost == opt
            exact_checks += 1
        base_open = forced | {i for i in order if true[i] == 0}
        if frozenset(base_open) in feasible:
            assert opt == forced_cost
            continue
        order = [i for i in order if i not in base_open]
        nontrivial += 1
        for eps in (Q(1, 2), Q(1, 5)):
            guess = min(true[i] for i in order)
            ceiling = sum(true[i] for i in order)
            cost = None
            while True:
                increment = eps * guess / (2 * len(order))
                rounded = {i: true[i] // increment for i in order}
                cap = 2 * len(order) // eps
                table = prefix_table(order, lowers, multipliers, allowed, rounded, cap, exact=False)
                if table:
                    _, closed = table[min(table)]
                    open_set = frozenset(base_open | (set(order) - set(closed)))
                    assert open_set in feasible
                    candidate = feasible[open_set]
                    cost = candidate if cost is None else min(cost, candidate)
                if guess >= ceiling:
                    break
                guess *= 2
            assert cost is not None and opt <= cost <= (1 + eps) * opt
            approximation_checks += 1
    print(f"{count} instances, {modes} exact clone-flow modes, {integer_states} exact fee/multiplier states")
    print(f"{exact_checks} exact integral-lower optima, {approximation_checks} FPTAS checks on {nontrivial} positive residual optima")


if __name__ == "__main__":
    run()

