from fractions import Fraction as Q
from itertools import product
from random import Random

from directed_oracle import direct, sets


def reciprocal(hubs, leaves, opened):
    h = len(hubs)
    data = [(m, m, 0, 0) for m in hubs]
    arcs = {}
    for i, (caps, r, c, fee) in enumerate(leaves, h):
        data.append((r, r, min(r, c), max(0, r - c) if fee is not None else 0))
        for j, cap in enumerate(caps):
            arcs[j, i] = arcs[i, j] = cap
    return direct(data, arcs, [h + i for i in opened])


def test_shore(hubs, caps, bounds, lower):
    delta = sum(hubs) - sum(bounds)
    if (lower and delta < 0) or (not lower and delta > 0):
        return False
    h, n = len(hubs), len(bounds)
    data = [(m, 0, 0, 0) for m in hubs] + [(0, b, 0, 0) for b in bounds]
    arcs = {(j, h + i): c for i, vec in enumerate(caps) for j, c in enumerate(vec)}
    dummy = h + n
    if lower:
        data.append((0, delta, 0, 0))
        arcs.update({(j, dummy): m for j, m in enumerate(hubs)})
    else:
        data.append((-delta, 0, 0, 0))
        arcs.update({(dummy, h + i): b for i, b in enumerate(bounds)})
    return direct(data, arcs, ())


def common(hubs, leaves):
    caps = [leaf[0] for leaf in leaves]
    patterns = {vec: g for g, vec in enumerate(dict.fromkeys(caps))}
    lowers = [max(0, r - free) for _, r, free, _ in leaves]
    uppers = [min(r, sum(vec)) for vec, r, _, _ in leaves]
    forced = {i for i, (l, u) in enumerate(zip(lowers, uppers)) if l > u}
    vectors = list(patterns)
    upper_cuts, lower_cuts = [], {}
    for source in sets(range(len(hubs))):
        mass = sum(hubs[j] for j in source)
        left_caps = tuple(sum(vec[j] for j in source) for vec in vectors)
        right_caps = tuple(sum(vec) - a for vec, a in zip(vectors, left_caps))
        upper_cuts.append((left_caps, mass))
        lower_cuts[right_caps] = min(lower_cuts.get(right_caps, mass), mass)
    kinds = [patterns[vec] for vec in caps]
    return caps, kinds, lowers, uppers, forced, upper_cuts, tuple(lower_cuts.items())


def prepare(hubs, leaves, data):
    caps, kinds, lowers, uppers, forced, upper_cuts, lower_cuts = data
    if any(leaves[i][3] is None for i in forced) or not test_shore(hubs, caps, uppers, False):
        return None
    base = forced | {i for i, leaf in enumerate(leaves) if leaf[3] == 0}
    optional = [i for i, leaf in enumerate(leaves) if i not in base and leaf[3] is not None and lowers[i]]
    groups = {}
    for i in optional:
        need = tuple(cut for cut, (vec, m) in enumerate(lower_cuts) if vec[kinds[i]] < lowers[i])
        groups.setdefault((kinds[i], need), []).append(i)
    deficits = [max(0, sum(max(0, l - vec[g]) for i, (l, g) in enumerate(zip(lowers, kinds))
                           if i not in base) - m) for vec, m in lower_cuts]
    return base, optional, groups, deficits


def best_integer(data, prep, prices, cap):
    _, _, lowers, _, _, _, cuts = data
    _, _, groups, deficits = prep
    tables = []
    for (g, active), items in groups.items():
        dp = {(0, 0): (0, ())}
        for i in items:
            nxt = dict(dp)
            for (fee, count), (total, chosen) in dp.items():
                if fee + prices[i] > cap:
                    continue
                key = fee + prices[i], count + 1
                if total + lowers[i] > nxt.get(key, (-1, ()))[0]:
                    nxt[key] = total + lowers[i], (*chosen, i)
            dp = nxt
        tables.append(((g, active), dp))
    best = None
    for combo in product(*(dp.items() for _, dp in tables)):
        price = sum(key[0] for key, _ in combo)
        if price > cap or (best is not None and price >= best[0]):
            continue
        relief = [0] * len(cuts)
        picked = []
        for ((_, count), (s, chosen)), ((g, active), _) in zip(combo, tables):
            picked.extend(chosen)
            for j in active:
                relief[j] += s - count * cuts[j][0][g]
        if all(x >= y for x, y in zip(relief, deficits)):
            best = price, picked
    return best


def fptas(data, prep, leaves, eps):
    if prep is None:
        return None
    _, kinds, lowers, _, _, _, cuts = data
    base, optional, groups, deficits = prep
    if not any(deficits):
        return base
    # This equivalent all-open test uses budgetless summed releases from each profile.
    if any(sum(max(0, lowers[i] - vec[kinds[i]]) for i in optional) < d
           for (vec, _), d in zip(cuts, deficits)):
        return None
    fees = {i: Q(leaves[i][3]) for i in optional}
    m = len(fees)
    guess, upper = min(fees.values()), sum(fees.values())
    budget = (2 * m) // eps
    best = None
    while True:
        scale = eps * guess / (2 * m)
        candidate = best_integer(data, prep, {i: p // scale for i, p in fees.items()}, budget)
        if candidate is not None:
            _, picked = candidate
            cost = sum(fees[i] for i in picked)
            if best is None or cost < best[0]:
                best = cost, base | set(picked)
        if guess >= upper:
            return best[1]
        guess *= 2


def prefix_by_count(kinds, lowers, forced, eligible, opened):
    prefix = set(forced)
    for g in set(kinds):
        order = sorted((i for i in eligible if kinds[i] == g and i not in forced),
                       key=lambda i: -lowers[i])
        prefix.update(order[:sum(opened[i] for i in order)])
    return prefix


def check(hubs, leaves):
    data = common(hubs, leaves)
    caps, kinds, lowers, uppers, forced, upper_cuts, cuts = data
    eligible = {i for i, leaf in enumerate(leaves) if leaf[3] is not None}
    upper = test_shore(hubs, caps, uppers, False)
    assert upper == all(m <= sum(min(u, vec[g]) for u, g in zip(uppers, kinds))
                        for vec, m in upper_cuts)
    workable = {}
    modes = 0
    for opened in sets(eligible):
        opened = frozenset(opened)
        b = [0 if i in opened else l for i, l in enumerate(lowers)]
        lower = test_shore(hubs, caps, b, True)
        assert lower == all(m >= sum(max(0, v - vec[g]) for v, g in zip(b, kinds))
                            for vec, m in cuts)
        actual = reciprocal(hubs, leaves, opened)
        assert actual == (upper and lower and forced <= opened)
        if actual:
            workable[opened] = sum(leaves[i][3] for i in opened)
            indicator = [int(i in opened) for i in range(len(leaves))]
            prefix = prefix_by_count(kinds, lowers, forced, eligible, indicator)
            assert reciprocal(hubs, leaves, prefix)
        modes += 1

    fractional_checks = fractional_successes = 0
    if upper and forced <= eligible:
        options = [(Q(1),) if i in forced else (Q(0),) if i not in eligible
                   else (Q(0), Q(1, 2), Q(1)) for i in range(len(leaves))]
        for p in product(*options):
            if Q(1, 2) not in p or any(sum(p[i] for i, v in enumerate(kinds) if v == g) % 1
                                        for g in set(kinds)):
                continue
            fractional_checks += 1
            scaled_caps = [tuple((1 - pi) * a for a in row) for pi, row in zip(p, caps)]
            scaled_lower = [(1 - pi) * l for pi, l in zip(p, lowers)]
            works = test_shore(hubs, scaled_caps, scaled_lower, True)
            fractional_successes += works
            prefix = set(forced)
            for g in set(kinds):
                order = sorted((i for i in eligible - forced if kinds[i] == g),
                               key=lambda i: -lowers[i])
                count = sum(p[i] for i in order)
                prefix.update(order[:int(count)])
            assert works == all(m >= sum((1 - pi) * max(0, l - vec[g])
                                         for pi, l, g in zip(p, lowers, kinds)) for vec, m in cuts)
            assert not works or frozenset(prefix) in workable

    prep = prepare(hubs, leaves, data)
    optimum = min(workable.values(), default=None)
    for epsilon in (Q(1, 2), Q(1, 5)):
        got = fptas(data, prep, leaves, epsilon)
        assert (got is None) == (optimum is None)
        if got is not None:
            assert workable[frozenset(got)] <= (1 + epsilon) * optimum
    integer_checks = 0
    if prep is not None:
        base, optional, groups, deficits = prep
        integer = {i: int(Q(leaves[i][3]) * 2) for i in optional}
        for budget in (0, 2, 5, 10):
            got = best_integer(data, prep, integer, budget)
            costs = [sum(integer[i] for i in opened - base) for opened in workable
                     if base <= opened and opened - base <= set(optional)]
            optimum = min((p for p in costs if p <= budget), default=None)
            assert (None if got is None else got[0]) == optimum
            if got is not None:
                assert frozenset(base | set(got[1])) in workable
            integer_checks += 1
    return modes, fractional_checks, fractional_successes, integer_checks


if __name__ == '__main__':
    rng = Random(239)
    wrong_scale_hubs = Q(1, 2), 2
    assert test_shore(wrong_scale_hubs, [(1, 1)] * 2, [1, 1], True)
    assert not test_shore(wrong_scale_hubs, [(Q(1, 2), Q(1, 2))] * 2, [1, 1], True)
    assert test_shore((1, 1), [(Q(1, 2), Q(1, 2))] * 2, [1, 1], True)
    mixed_hubs = Q(1, 2), 3
    mixed_leaves = [((1, 3), 3, 0, 1), ((3, 1), 2, 0, 1)]
    assert not reciprocal(mixed_hubs, mixed_leaves, {0})
    assert reciprocal(mixed_hubs, mixed_leaves, {1})
    examples = [
        ((Q(1, 2), 2), [((1, 1), 2, 0, 1)] * 2),
        ((1, 1), [((1, 1), 2, 0, 1)] * 2),
        ((2, 0, 3), [((1, 0, 1), 3, 0, None), ((2, 0, 2), 4, 0, 1)]),
        ((2, 0, 3), [((1, 0, 1), 3, 0, 0), ((2, 0, 2), 4, 0, 1)]),
        (mixed_hubs, mixed_leaves),
    ]
    for sample in range(200):
        def q(n):
            return Q(rng.randrange(n), rng.randint(1, 4))

        h = rng.randint(2, 6)
        profiles = [tuple(q(15) for _ in range(h)) for _ in range(rng.randint(1, 3))]
        leaves = [(rng.choice(profiles), q(25), q(6), q(24) if rng.randrange(6) else None)
                  for _ in range(rng.randint(1, 6))]
        hubs = [q(21) for _ in range(h)]
        if sample % 4:
            hubs = [0] * h
            for caps, r, _, _ in leaves:
                for j in rng.sample(range(h), h):
                    flow = min(caps[j], r) * rng.choice((1, 1, Q(1, 2)))
                    hubs[j] += flow
                    r -= flow
        examples.append((hubs, leaves))
    modes, frac, successes, budgets = map(sum, zip(*(check(*instance) for instance in examples)))
    print(f'{len(examples)} instances, {modes} reciprocal exact fixed modes, '
          f'{frac} fractional integer-count tests ({successes} feasible), '
          f'{budgets} integer budgets, two FPTAS precisions')
