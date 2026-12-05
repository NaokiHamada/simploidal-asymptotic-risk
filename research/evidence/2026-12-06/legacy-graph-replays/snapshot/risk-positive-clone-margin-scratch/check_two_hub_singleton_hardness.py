from fractions import Fraction
from itertools import product
from random import Random

from directed_oracle import direct, sets


def instance(cap_pairs, margins, hub_margins):
    data = [(r, r, 0, 0) for r in hub_margins]
    arcs = {}
    for leaf, ((first, second), margin) in enumerate(zip(cap_pairs, margins), 2):
        data.append((margin, margin, 0, margin))
        for hub, cap in enumerate((first, second)):
            arcs[hub, leaf] = arcs[leaf, hub] = cap
    return data, arcs


def reduction(weights, target):
    count = len(weights)
    total = sum(weights)
    margin = max(weights) + 2
    first = [w + 1 for w in weights] + [1] * count
    caps = [(a, margin - a) for a in first]
    deficits = target + count, count * margin - (target + count)
    hub_margins = total + count - target, count * margin - total - count + target
    assert min(*deficits, *hub_margins, *(cap for pair in caps for cap in pair)) > 0
    return instance(caps, [margin] * len(first), hub_margins), caps, deficits


def dp(caps, deficits):
    d1, d2 = deficits
    cost = {(0, 0): 0}
    for a, b in caps:
        nxt = dict(cost)
        for (x, y), count in cost.items():
            reached = min(d1, x + a), min(d2, y + b)
            nxt[reached] = min(nxt.get(reached, len(caps)), count + 1)
        cost = nxt
    return cost.get(deficits)


def check_reduction(weights, target):
    (data, arcs), caps, deficits = reduction(weights, target)
    n = len(weights)
    best = None
    comparisons = 0
    for picked in sets(range(2, 2 + 2 * n)):
        cut = direct(data, arcs, picked)
        supply = [sum(caps[i - 2][side] for i in picked) for side in range(2)]
        assert cut == all(x >= y for x, y in zip(supply, deficits))
        if cut and best is None:
            best = len(picked)
        comparisons += 1
    assert best == dp(caps, deficits)
    exact = any(sum(picked) == target for picked in sets(weights))
    assert (best == n) == exact and n <= best <= 2 * n
    return comparisons


def uniform_criterion(cap, margins, hubs, opened):
    closed = [r for i, r in enumerate(margins, 2) if i not in opened]
    total = sum(hubs)
    return (sum(closed) <= total <= sum(margins)
            and min(hubs) >= sum(max(0, r - cap) for r in closed)
            and max(hubs) <= sum(min(r, cap) for r in margins))


def check_uniform(cap, margins, hubs):
    data, arcs = instance([(cap, cap)] * len(margins), margins, hubs)
    order = sorted(range(2, 2 + len(margins)), key=lambda i: -margins[i - 2])
    comparisons = 0
    for picked in sets(order):
        exact = direct(data, arcs, picked)
        assert exact == uniform_criterion(cap, margins, hubs, picked)
        if exact:
            assert direct(data, arcs, order[:len(picked)])
        comparisons += 1
    return comparisons


def check_uniform_free(cap, margins, free, hubs, eligible=None):
    first, second = cap if isinstance(cap, tuple) else (cap, cap)
    data, arcs = instance([(first, second)] * len(margins), margins, hubs)
    if eligible is None:
        eligible = set(range(2, 2 + len(margins)))
    data[2:] = [(r, r, min(c, r), max(0, r - c) if i in eligible else 0)
                for i, (r, c) in enumerate(zip(margins, free), 2)]
    upper = [min(r, first + second) for r in margins]
    lower = [max(0, r - c) for r, c in zip(margins, free)]
    forced = {i + 2 for i, (a, b) in enumerate(zip(lower, upper)) if a > b}
    order = sorted(eligible - forced, key=lambda i: -lower[i - 2])
    total = sum(hubs)
    first_peak, second_peak = (sum(min(c, u) for u in upper) for c in (first, second))
    comparisons = 0
    for picked in sets(sorted(eligible)):
        selected = set(picked)
        closed_lowers = [a for i, a in enumerate(lower, 2) if i not in selected]
        predicted = (forced <= selected
                     and sum(closed_lowers) <= total <= sum(upper)
                     and sum(max(0, a - second) for a in closed_lowers) <= hubs[0] <= first_peak
                     and sum(max(0, a - first) for a in closed_lowers) <= hubs[1] <= second_peak)
        exact = direct(data, arcs, picked)
        assert exact == predicted, (cap, margins, free, hubs, selected)
        if exact:
            assert direct(data, arcs, forced | set(order[:len(selected) - len(forced)]))
        comparisons += 1
    return comparisons


if __name__ == '__main__':
    targets = modes = 0
    for n in range(1, 4):
        for weights in product(range(1, 4), repeat=n):
            for target in range(sum(weights) + 1):
                modes += check_reduction(weights, target)
                targets += 1
    wide = 2**211 + 19, 2**180 + 1, 2**159 + 1
    for target in (wide[1], wide[0] + wide[1], wide[1] + 1):
        modes += check_reduction(wide, target)
        targets += 1
    rng = Random(229)
    uniform_modes = 0
    for sample in range(300):
        cap = rng.randint(1, 7)
        margins = [rng.randint(0, 2 * cap) for i in range(rng.randint(1, 6))]
        hubs = [rng.randint(0, cap * len(margins)) for i in range(2)]
        uniform_modes += check_uniform(cap, margins, hubs)
    print(f'{targets} subset-sum instances, {modes} exact fixed-mode flows; '
          f'300 uniform-cap instances, {uniform_modes} fixed-mode comparisons')
    free_samples = [
        (2, [5], [1], [2, 2]),   # Exact edge cap, no forced opening.
        (2, [5], [0], [2, 2]),   # Forced opening.
        (2, [5], [0], [3, 2]),   # Impossible even if opened.
        (Fraction(3, 2), [Fraction(13, 4), Fraction(3, 2)],
         [Fraction(1, 8), Fraction(7, 4)], [Fraction(5, 2), Fraction(7, 4)]),
    ]
    for sample in range(450):
        cap = Fraction(rng.randint(1, 19), rng.randint(1, 9))
        count = rng.randint(1, 6)
        margins = [Fraction(rng.randint(0, 39), rng.randint(1, 9)) for i in range(count)]
        free = [Fraction(rng.randint(0, 39), rng.randint(1, 9)) for i in range(count)]
        if sample % 2:
            # Create a guaranteed feasible total with a heterogeneous mixed mode.
            pairs = [(min(r, cap), min(max(0, r - cap), cap)) for r in margins]
            choices = [pair if rng.randrange(2) else pair[::-1] for pair in pairs]
            hubs = list(map(sum, zip(*choices)))
        else:
            hubs = [Fraction(rng.randint(1, 30), rng.randint(1, 9)) for i in range(2)]
        free_samples.append((cap, margins, free, hubs))
    free_modes = sum(check_uniform_free(*case) for case in free_samples)
    print(f'{len(free_samples)} rational uniform-cap cases with free diagonals, '
          f'{free_modes} exact fixed-mode comparisons')
    two_caps = [
        ((3, 1), [5, 3], [0, 1], [4, 2], {2}),
        ((3, 1), [5, 3], [0, 1], [4, 2], {3}),   # Forced but ineligible.
        ((0, 2), [3, 2], [0, 1], [0, 3], {2}),
        ((2, 0), [3, 2], [0, 1], [3, 0], {2}),
        ((0, 0), [1, 2], [0, 2], [0, 0], {2}),
    ]
    for sample, (cap, margins, free, hubs) in enumerate(free_samples):
        first, second = cap, cap * Fraction(rng.randint(1, 11), rng.randint(1, 13))
        if sample % 9 == 0:
            # Alternate which shore loses all its edge capacity.
            if sample % 2:
                first = 0
            else:
                second = 0
        if sample % 3 == 0:
            pairs = [(min(r, first), min(max(0, r - first), second)) for r in margins]
            hubs = list(map(sum, zip(*pairs)))
        eligible = {i for i in range(2, 2 + len(margins)) if rng.randrange(4)}
        two_caps.append(((first, second), margins, free, hubs, eligible))
    two_cap_modes = sum(check_uniform_free(*case) for case in two_caps)
    print(f'{len(two_caps)} rational shore-uniform cases with free diagonals, '
          f'{two_cap_modes} exact fixed-mode comparisons')
