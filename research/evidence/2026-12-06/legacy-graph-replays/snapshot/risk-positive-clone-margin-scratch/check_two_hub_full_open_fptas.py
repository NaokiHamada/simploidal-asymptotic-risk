from fractions import Fraction as Q
from itertools import product
from random import Random

from directed_oracle import direct, sets


def oracle(caps, hubs, leaves, opened):
    data = [(r, r, 0, 0) for r in hubs]
    arcs = {}
    for i, (r, free, fee) in enumerate(leaves, 2):
        data.append((r, r, min(r, free), max(0, r - free) if fee is not None else 0))
        for j, cap in enumerate(caps):
            arcs[i, j] = arcs[j, i] = cap
    return direct(data, arcs, [i + 2 for i in opened])


def preprocess(caps, hubs, leaves):
    lowers = [max(0, r - free) for r, free, fee in leaves]
    uppers = [min(r, sum(caps)) for r, free, fee in leaves]
    forced = {i for i, (l, u) in enumerate(zip(lowers, uppers)) if l > u}
    if any(leaves[i][2] is None for i in forced):
        return None
    if sum(hubs) > sum(uppers):
        return None
    if any(h > sum(min(c, u) for u in uppers) for h, c in zip(hubs, caps)):
        return None
    base = forced | {i for i, leaf in enumerate(leaves) if leaf[2] == 0}
    eligible = [i for i, leaf in enumerate(leaves) if i not in base and leaf[2] is not None]
    threshold = tuple(sorted(caps))
    fixed = [lowers[i] for i in range(len(leaves)) if i not in base]
    needs = (max(0, sum(fixed) - sum(hubs)),
             *(max(0, sum(max(0, l - c) for l in fixed) - h)
               for c, h in zip(threshold, hubs if caps[0] > caps[1] else hubs[::-1])))
    groups = [[], [], []]
    for i in eligible:
        g = sum(lowers[i] > c for c in threshold)
        groups[g].append(i)
    return base, lowers, needs, threshold, groups


def relief(lowers, opening, thresholds):
    return (sum(lowers[i] for i in opening),
            *(sum(max(0, lowers[i] - c) for i in opening) for c in thresholds))


def success(releases, needs):
    return all(a >= b for a, b in zip(releases, needs))


def table(group, lowers, fees, limit, keep_count=True):
    # dp[h][k] stores the maximum lower sum and a representative opening set.
    dp = [{0: (0, ())} for h in range(limit + 1)]
    for i in group:
        w = fees[i]
        if w > limit:
            continue
        for h in range(limit, w - 1, -1):
            for k, (score, picks) in tuple(dp[h - w].items()):
                next_k = k + int(keep_count)
                best, _ = dp[h].get(next_k, (-1, ()))
                if score + lowers[i] > best:
                    dp[h][next_k] = score + lowers[i], (*picks, i)
    return dp


def assemble(tables, conditions, thresholds, limit):
    for h1 in range(limit + 1):
        for h2 in range(limit - h1 + 1):
            h3 = limit - h1 - h2
            states = (tables[0][h1].items(), tables[1][h2].items(), tables[2][h3].items())
            for low, middle, high in product(*states):
                km, (sm, pm) = middle
                kh, (sh, ph) = high
                _, (sl, pl) = low
                a, b = thresholds
                released = sl + sm + sh, sm + sh - (km + kh) * a, sh - kh * b
                if success(released, conditions):
                    return pl + pm + ph
    return None


def approx(caps, hubs, leaves, epsilon):
    prep = preprocess(caps, hubs, leaves)
    if prep is None:
        return None
    base, lowers, needs, thresholds, groups = prep
    if not any(needs):
        return base
    eligible = [i for g in groups for i in g]
    if not success(relief(lowers, eligible, thresholds), needs):
        return None
    true_fee = {i: Q(leaves[i][2]) for i in eligible}
    guess, bound = min(true_fee.values()), sum(true_fee.values())
    m = len(eligible)
    cap = (2 * m) // epsilon
    best = None
    while True:
        scale = epsilon * guess / (2 * m)
        rounded = {i: fee // scale for i, fee in true_fee.items()}
        tables = [table(group, lowers, rounded, cap, g != 0) for g, group in enumerate(groups)]
        lo, hi = -1, cap + 1
        chosen = None
        while hi - lo > 1:
            mid = (lo + hi) // 2
            picks = assemble(tables, needs, thresholds, mid)
            if picks is None:
                lo = mid
            else:
                chosen = picks
                hi = mid
        if chosen is not None:
            cost = sum(true_fee[i] for i in chosen)
            if best is None or cost < best[0]:
                best = cost, base | set(chosen)
        if guess >= bound:
            break
        guess *= 2
    assert best is not None
    return best[1]


def check(case, epsilons):
    caps, hubs, leaves = case
    original = [i for i, leaf in enumerate(leaves) if leaf[2] is not None]
    cost = lambda chosen: sum(leaves[i][2] for i in chosen)
    exact = {frozenset(s): cost(s) for s in sets(original) if oracle(caps, hubs, leaves, s)}
    best = min(exact.values(), default=None)
    for eps in epsilons:
        picks = approx(caps, hubs, leaves, eps)
        if best is None:
            assert picks is None, case
        else:
            assert frozenset(picks) in exact and cost(picks) <= (1 + eps) * best, (case, best, picks)

    prep = preprocess(caps, hubs, leaves)
    if prep is None:
        assert best is None
        return 0
    base, lowers, needs, thresholds, groups = prep
    optional = [i for g in groups for i in g]
    integer = {i: int(Q(leaves[i][2]) * 3) for i in optional}
    limit = 10
    tables = [table(group, lowers, integer, limit, g != 0) for g, group in enumerate(groups)]
    integer_best = min((sum(integer[i] for i in s - base) for s in exact if base <= s), default=None)
    for budget in range(limit + 1):
        witness = assemble(tables, needs, thresholds, budget)
        assert (witness is not None) == (integer_best is not None and integer_best <= budget), case
        if witness is not None:
            assert frozenset(base | set(witness)) in exact
            assert sum(integer[i] for i in witness) <= budget
    return limit + 1


if __name__ == '__main__':
    rng = Random(237)
    examples = [
        ((2, 4), (4, 5), [(1, 0, 0), (3, 0, Q(1, 4)), (5, 0, 2), (6, 0, 100)]),
        ((1, 1), (1, 1), [(3, 0, 0), (1, 0, 10)]),
        ((1, 1), (1, 1), [(3, 0, Q(3, 7)), (1, 0, 10)]),
        ((1, 1), (1, 1), [(3, 0, None), (1, 0, 10)]),
        ((0, 2), (0, 3), [(3, 0, Q(3, 17)), (2, Q(1, 2), None)]),
        ((3, 0), (2, 0), [(3, 0, Q(3, 17)), (2, 0, None)]),
        ((2, 2), (1, 1), [(2, 0, Q(1, 2**73)), (2, 0, Q(2**83))]),
    ]
    for case in range(180):
        def q(n):
            return Q(rng.randrange(n), rng.randint(1, 4))

        caps = q(14), q(14)
        count = rng.randint(1, 6)
        leaves = [(q(21), q(10), q(30) if rng.randrange(7) else None) for i in range(count)]
        hubs = q(35), q(35)
        if case % 4:
            pairs = [(min(caps[0], r), min(caps[1], max(0, r - caps[0]))) for r, c, d in leaves]
            actual = [(a * rng.choice((1, 1, Q(1, 2))), b * rng.choice((1, 1, Q(1, 2))))
                      for a, b in pairs]
            hubs = tuple(map(sum, zip(*actual)))
        examples.append((caps, hubs, leaves))
    budgets = sum(check(case, (Q(1, 2), Q(1, 3), Q(1, 5))) for case in examples)
    print(f'{len(examples)} exact-flow optimum comparisons at three precisions; '
          f'{budgets} independent integer-budget checks')
