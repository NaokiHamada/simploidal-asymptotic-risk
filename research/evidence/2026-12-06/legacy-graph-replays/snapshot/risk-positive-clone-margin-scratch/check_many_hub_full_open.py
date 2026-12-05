from fractions import Fraction as Q
from itertools import product
from random import Random

from directed_oracle import direct, sets


def original(caps, hubs, leaves, opened):
    h = len(hubs)
    data = [(x, x, 0, 0) for x in hubs]
    arcs = {}
    for i, (r, c, p) in enumerate(leaves, h):
        data.append((r, r, min(r, c), max(0, r - c) if p is not None else 0))
        for j, cap in enumerate(caps):
            arcs[j, i] = arcs[i, j] = cap
    return direct(data, arcs, [h + i for i in opened])


def one_way(caps, hubs, bounds, test_lower):
    excess = sum(hubs) - sum(bounds)
    if (test_lower and excess < 0) or (not test_lower and excess > 0):
        return False
    h, n = len(hubs), len(bounds)
    data = [(m, 0, 0, 0) for m in hubs] + [(0, b, 0, 0) for b in bounds]
    arcs = {(j, h + i): c for j, c in enumerate(caps) for i in range(n)}
    dummy = h + n
    if test_lower:
        data.append((0, excess, 0, 0))
        arcs.update({(j, dummy): m for j, m in enumerate(hubs)})
    else:
        data.append((-excess, 0, 0, 0))
        arcs.update({(dummy, h + i): b for i, b in enumerate(bounds)})
    return direct(data, arcs, ())


def thresholds(caps, hubs):
    pairs = [(sum(caps[j] for j in S), sum(hubs[j] for j in S))
             for S in sets(range(len(hubs)))]
    limits = {}
    for cap, margin in pairs:
        t = sum(caps) - cap
        limits[t] = min(limits.get(t, margin), margin)
    return pairs, tuple(sorted(limits.items()))


def lower_values(caps, leaves, opened):
    lowers = [0 if i in opened else max(0, r - c) for i, (r, c, p) in enumerate(leaves)]
    uppers = [min(r, sum(caps)) for r, c, p in leaves]
    return lowers, uppers


def check_fixed(case, opened, pair, cuts):
    caps, hubs, leaves = case
    lower, upper = lower_values(caps, leaves, opened)
    admissible = all(l <= u for l, u in zip(lower, upper))
    upper_cuts = all(m <= sum(min(u, cap) for u in upper) for cap, m in pair)
    lower_cuts = all(m >= sum(max(0, l - cap) for l in lower) for cap, m in cuts)
    assert upper_cuts == one_way(caps, hubs, upper, False)
    assert lower_cuts == one_way(caps, hubs, lower, True)
    certified = admissible and upper_cuts and lower_cuts
    assert certified == original(caps, hubs, leaves, opened), (case, opened)
    return certified


def grouped(lowers, eligible, cuts):
    knots = [t for t, _ in cuts]
    groups = {}
    for i in eligible:
        index = sum(t < lowers[i] for t in knots)
        groups.setdefault(index, []).append(i)
    return groups, knots


def best_integer(lowers, groups, knots, deficits, prices, cap):
    states = []
    for index, group in groups.items():
        dp = {(0, 0): (0, ())}
        for i in group:
            nxt = dict(dp)
            for (fee, count), (total, chosen) in dp.items():
                new_fee = fee + prices[i]
                if new_fee > cap:
                    continue
                key = new_fee, count + 1
                best, _ = nxt.get(key, (-1, ()))
                if total + lowers[i] > best:
                    nxt[key] = total + lowers[i], (*chosen, i)
            dp = nxt
        states.append((index, dp))
    best = None
    for combo in product(*(dp.items() for _, dp in states)):
        fee = sum(key[0] for key, _ in combo)
        if fee > cap or (best is not None and fee >= best[0]):
            continue
        release = [0] * len(knots)
        chosen = []
        for ((_, count), (total, picks)), (index, _) in zip(combo, states):
            for j in range(index):
                release[j] += total - count * knots[j]
            chosen.extend(picks)
        if all(d <= x for d, x in zip(deficits, release)):
            best = fee, chosen
    return best


def prepare(caps, hubs, leaves, pair, cuts):
    lower, upper = lower_values(caps, leaves, set())
    if any(m > sum(min(u, cap) for u in upper) for cap, m in pair):
        return None
    forced = {i for i, (l, u) in enumerate(zip(lower, upper)) if l > u}
    if any(leaves[i][2] is None for i in forced):
        return None
    base = forced | {i for i, leaf in enumerate(leaves) if leaf[2] == 0}
    active = [i for i in range(len(leaves)) if i not in base]
    optional = [i for i in active if leaves[i][2] is not None and lower[i] > 0]
    deficits = [max(0, sum(max(0, lower[i] - cap) for i in active) - m) for cap, m in cuts]
    groups, knots = grouped(lower, optional, cuts)
    return lower, base, optional, groups, knots, deficits


def fptas(data, leaves, epsilon):
    if data is None:
        return None
    lower, base, optional, groups, knots, deficits = data
    if not any(deficits):
        return base
    if any(sum(max(0, lower[i] - t) for i in optional) < d for t, d in zip(knots, deficits)):
        return None
    prices = {i: Q(leaves[i][2]) for i in optional}
    upper, guess = sum(prices.values()), min(prices.values())
    budget = (2 * len(prices)) // epsilon
    best = None
    while True:
        unit = epsilon * guess / (2 * len(prices))
        integer_cost = {i: value // unit for i, value in prices.items()}
        candidate = best_integer(lower, groups, knots, deficits, integer_cost, budget)
        if candidate is not None:
            _, mode = candidate
            cost = sum(prices[i] for i in mode)
            if best is None or cost < best[0]:
                best = cost, base | set(mode)
        if guess >= upper:
            break
        guess *= 2
    return best[1]


def check(case):
    caps, hubs, leaves = case
    pair, cuts = thresholds(caps, hubs)
    eligible = [i for i, leaf in enumerate(leaves) if leaf[2] is not None]
    feasible = {}
    modes = 0
    for mode in sets(eligible):
        opened = frozenset(mode)
        if check_fixed(case, opened, pair, cuts):
            feasible[opened] = sum(leaves[i][2] for i in opened)
        modes += 1

    raw, upper = lower_values(caps, leaves, set())
    forced = {i for i, (l, u) in enumerate(zip(raw, upper)) if l > u}
    if feasible:
        order = sorted((i for i in eligible if i not in forced), key=lambda i: -raw[i])
        for n in {len(mode) for mode in feasible}:
            assert frozenset(forced | set(order[:n - len(forced)])) in feasible

    prep = prepare(caps, hubs, leaves, pair, cuts)
    opt = min(feasible.values(), default=None)
    for epsilon in (Q(1, 2), Q(1, 5)):
        out = fptas(prep, leaves, epsilon)
        if opt is None:
            assert out is None
        else:
            assert feasible[frozenset(out)] <= (1 + epsilon) * opt
    budget_checks = 0
    if prep is not None:
        lower, base, optional, groups, knots, deficits = prep
        prices = {i: int(2 * leaves[i][2]) for i in optional}
        for maximum in (0, 2, 7, 12):
            actual = best_integer(lower, groups, knots, deficits, prices, maximum)
            reference = min((sum(prices[i] for i in mode - base) for mode in feasible
                             if base <= mode and mode - base <= set(optional)
                             and sum(prices[i] for i in mode - base) <= maximum), default=None)
            assert (None if actual is None else actual[0]) == reference
            if actual is not None:
                assert frozenset(base | set(actual[1])) in feasible
            budget_checks += 1
    return modes, budget_checks


if __name__ == '__main__':
    examples = [
        ((1, 3, 5), (2, 4, 7), [(3, 0, 2), (5, 0, Q(1, 7)), (9, 0, 3), (9, 0, 1)]),
        ((0, 1, 2), (0, 1, 2), [(5, 1, None), (2, 0, 3)]),
        ((0, 1, 2), (0, 1, 2), [(5, 1, 0), (2, 0, 3)]),
        ((0, 0, 0), (0, 0, 0), [(1, 0, Q(1, 3)), (2, 2, None)]),
        ((1, 1, 2, 2), (1, 1, 1, 1), [(4, 0, Q(1, 2**73)), (4, 0, Q(2**83))]),
    ]
    rng = Random(238)
    for sample in range(240):
        def q(n):
            return Q(rng.randrange(n), rng.randint(1, 5))

        caps = tuple(q(13) for _ in range(rng.randint(3, 6)))
        leaves = [(q(25), q(9), q(20) if rng.randrange(5) else None)
                  for _ in range(rng.randint(1, 6))]
        hubs = [q(29) for _ in caps]
        if sample % 4:
            hubs = [0] * len(caps)
            for r, c, p in leaves:
                for hub in rng.sample(range(len(caps)), len(caps)):
                    load = min(r, caps[hub]) * rng.choice((1, 1, Q(1, 2)))
                    hubs[hub] += load
                    r -= load
        examples.append((caps, hubs, leaves))
    modes, budgets = map(sum, zip(*(check(case) for case in examples)))
    print(f'{len(examples)} instances with 3-to-6 hubs, {modes} exact fixed modes, '
          f'{budgets} integer-budget checks and two FPTAS precisions per instance')
