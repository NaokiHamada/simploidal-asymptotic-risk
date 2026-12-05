from itertools import product
from random import Random

def direct(caps, hubs, margins, diagonals):
    reachable = {(0, 0)}
    for margin, diagonal in zip(margins, diagonals):
        loads = [(a, b) for a in range(caps[0] + 1) for b in range(caps[1] + 1)
                 if 0 <= margin - a - b <= diagonal]
        reachable = {(x + a, y + b) for x, y in reachable for a, b in loads
                     if x + a <= hubs[0] and y + b <= hubs[1]}
    return hubs in reachable

def clipping_table(caps, hubs, margins, options):
    upper = [min(r, sum(caps)) for r in margins]
    if any(total > limit for total, limit in zip(
            (sum(hubs), *hubs), (sum(upper), *(sum(min(u, c) for u in upper) for c in caps)))):
        return None
    baseline = [0, 0, 0]
    forced = 0
    reductions = []

    def lower(r, d):
        l = max(0, r - d)
        return l, max(0, l - caps[1]), max(0, l - caps[0])

    for r, u, (free, paid) in zip(margins, upper, options):
        closed = lower(r, free)
        opened = closed if paid is None else lower(r, paid)
        if opened[0] > u:
            return None
        if closed[0] > u:
            forced += 1
            closed = opened
        else:
            reductions.append(tuple(a - b for a, b in zip(closed, opened)))
        baseline = [a + b for a, b in zip(baseline, closed)]
    deficit = tuple(max(0, a - b) for a, b in zip(baseline, (sum(hubs), *hubs)))
    best = {(0, 0, 0): forced}
    for reduction in reductions:
        previous = best.copy()
        for state, cost in previous.items():
            current = tuple(min(d, x + a) for d, x, a in zip(deficit, state, reduction))
            best[current] = min(best.get(current, len(margins) + 1), cost + 1)
    return best.get(deficit)

rng = Random(4811)
cases = 0
modes_checked = 0
possible = 0
for _ in range(2500):
    caps = tuple(rng.sample(range(6), 2))
    n = rng.randint(1, 5)
    margins = tuple(rng.randint(0, 8) for _ in range(n))
    hubs = tuple(rng.randint(0, min(12, c * n + 1)) for c in caps)
    options = []
    for r in margins:
        free = rng.randint(0, r)
        paid = rng.randint(free, r) if rng.randrange(4) else None
        options.append((free, paid))
    costs = []
    for mode in product(*(range(1 if p is None else 2) for _, p in options)):
        diagonals = [options[i][flag] for i, flag in enumerate(mode)]
        modes_checked += 1
        if direct(caps, hubs, margins, diagonals):
            costs.append(sum(mode))
    expected = min(costs, default=None)
    actual = clipping_table(caps, hubs, margins, options)
    assert actual == expected, (caps, hubs, margins, options, actual, expected)
    cases += 1
    possible += actual is not None

assert not direct((1, 4), (2, 3), (5, 2), (0, 2))
assert direct((1, 4), (2, 3), (5, 2), (1, 2))
assert clipping_table((1, 4), (2, 3), (5, 2), [(0, 1), (2, None)]) == 1
print(f'Unequal hub caps: {cases} cases, {modes_checked} fixed modes, {possible} feasible instances, reviewer witness exact.')
