from fractions import Fraction
from itertools import product
from random import Random

from directed_oracle import direct, sets


def oracle(cap, hubs, leaves, picked):
    data = [(r, r, 0, 0) for r in hubs]
    arcs = {}
    for i, (r, free, extra) in enumerate(leaves, 2):
        data.append((r, r, free, extra or 0))
        for hub in range(2):
            arcs[hub, i] = arcs[i, hub] = cap
    return direct(data, arcs, [i + 2 for i in picked])


def intervals(cap, leaves, picked):
    return [(max(0, r - free - (extra if i in picked else 0)), min(r, 2 * cap))
            for i, (r, free, extra) in enumerate(leaves)]


def criterion(cap, hubs, bounds):
    total = sum(hubs)
    return (all(lo <= up for lo, up in bounds)
            and sum(lo for lo, up in bounds) <= total <= sum(up for lo, up in bounds)
            and sum(max(0, lo - cap) for lo, up in bounds) <= min(hubs)
            and max(hubs) <= sum(min(cap, up) for lo, up in bounds))


def dp(cap, hubs, leaves):
    baseline = intervals(cap, leaves, set())
    openings, forced = [], 0
    for i, ((lo, up), (r, free, extra)) in enumerate(zip(baseline, leaves)):
        if lo > up:
            if extra is None or max(0, lo - extra) > up:
                return None
            baseline[i] = max(0, lo - extra), up
            forced += 1
        elif extra is not None:
            released = min(lo, extra)
            openings.append((released, min(max(0, lo - cap), released)))

    if sum(hubs) > sum(up for lo, up in baseline):
        return None
    if max(hubs) > sum(min(cap, up) for lo, up in baseline):
        return None
    d1 = max(0, sum(lo for lo, up in baseline) - sum(hubs))
    d2 = max(0, sum(max(0, lo - cap) for lo, up in baseline) - min(hubs))
    states = {(0, 0): 0}
    for a, b in openings:
        nxt = dict(states)
        for (x, y), nc in states.items():
            key = min(x + a, d1), min(y + b, d2)
            nxt[key] = min(nxt.get(key, len(openings)), nc + 1)
        states = nxt
    return None if (d1, d2) not in states else forced + states[d1, d2]


def check(cap, hubs, leaves):
    best = None
    modes = 0
    for picked in sets(i for i, leaf in enumerate(leaves) if leaf[2] is not None):
        valid = oracle(cap, hubs, leaves, picked)
        assert criterion(cap, hubs, intervals(cap, leaves, set(picked))) == valid
        if valid and best is None:
            best = len(picked)
        modes += 1
    assert dp(cap, hubs, leaves) == best
    return best, modes


def reduction(weights, target, uniform_margins):
    n = len(weights)
    cap = 2 * (max(weights) + 2)
    a = [w + 1 for w in weights] + [1] * n
    need = target + n
    hubs = n * cap + 2 * need, sum(a) - need
    leaves = [(2 * cap, cap - v, cap - v) if uniform_margins else
              (cap + v, 0, cap - v) for v in a]
    assert 0 < min(hubs) <= max(hubs) <= 2 * n * cap
    assert cap > 0 and all(0 < extra and free + extra < r for r, free, extra in leaves)
    return cap, hubs, leaves


if __name__ == '__main__':
    sizes = ((1, 3), (2, 3), (3, 3), (4, 2))
    sources = [(weights, target) for n, base in sizes
               for weights in product(range(1, base + 1), repeat=n)
               for target in range(sum(weights) + 1)]
    wide = 2**211 + 19, 2**180 + 1, 2**159 + 1
    sources.extend((wide, target) for target in (wide[1], wide[0] + wide[1], wide[1] + 1))
    counts = [0, 0]
    for weights, target in sources:
        equal = any(sum(xs) == target for xs in sets(weights))
        first_optimum = None
        for uniform_margins in (False, True):
            best, modes = check(*reduction(weights, target, uniform_margins))
            assert (best == len(weights)) == equal and len(weights) <= best <= 2 * len(weights)
            if uniform_margins:
                assert first_optimum == best
            else:
                first_optimum = best
            counts[uniform_margins] += modes
    print(len(sources), 'source instances, exact fixed-mode counts per variant', counts)

    rng = Random(231)
    random_modes = 0
    for case in range(300):
        def value():
            return Fraction(rng.randint(0, 20), rng.randint(1, 12))
        cap = value()
        hubs = value(), value()
        leaves = [(value(), value(), value() if rng.randrange(4) else None)
                  for i in range(rng.randint(1, 6))]
        if case % 2:
            pairs = [(min(r, cap), min(max(0, r - cap), cap)) for r, c, d in leaves]
            choices = [pair if rng.randrange(2) else pair[::-1] for pair in pairs]
            hubs = list(map(sum, zip(*choices)))
        random_modes += check(cap, hubs, leaves)[1]
    print('300 rational cases, exact fixed-mode comparisons', random_modes)
