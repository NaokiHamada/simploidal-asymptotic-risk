from fractions import Fraction as Q
from itertools import product
from random import Random

from check_capacity_profiles_full_open import reciprocal, test_shore
from directed_oracle import sets


def prepare(hubs, leaves, remove_zeros=True):
    caps = [vec for vec, r, free, fee in leaves]
    lowers = [max(0, r - free) for vec, r, free, fee in leaves]
    upper = [min(r, sum(vec)) for vec, r, free, fee in leaves]
    forced = {i for i, (l, u) in enumerate(zip(lowers, upper)) if l > u}
    if any(leaves[i][3] is None for i in forced) or not test_shore(hubs, caps, upper, False):
        return None
    fixed = {i for i, leaf in enumerate(leaves) if leaf[3] is None}
    base = forced | {i for i, leaf in enumerate(leaves) if remove_zeros and leaf[3] == 0}
    order = sorted((i for i in range(len(leaves)) if i not in base | fixed), key=lambda i: -lowers[i])

    def allowed(closed):
        active = fixed | set(closed)
        return test_shore(hubs, caps, [l if i in active else 0 for i, l in enumerate(lowers)], True)

    if not allowed(()):
        return None
    return lowers, base, order, allowed


def fee_dp(lowers, order, allowed, prices, cap):
    # Key: exact fee and count of closed optional leaves. Value: their lower sum and identities.
    dp = {(0, 0): (0, ())}
    for i in order:
        nxt = {}
        for (price, count), (total, closed) in dp.items():
            if price + prices[i] <= cap:
                key = price + prices[i], count
                if key not in nxt or total < nxt[key][0]:
                    nxt[key] = total, closed
            key = price, count + 1
            trial = total + lowers[i], (*closed, i)
            if (key not in nxt or trial[0] < nxt[key][0]) and allowed(trial[1]):
                nxt[key] = trial
        dp = nxt
    return dp


def sum_dp(lowers, order, allowed, prices):
    # Key: exact cardinality and lower sum of closed optional leaves. Value: true fee and identities.
    dp = {(0, 0): (0, ())}
    for i in order:
        nxt = {}
        for (count, total), (price, closed) in dp.items():
            if (count, total) not in nxt or price + prices[i] < nxt[count, total][0]:
                nxt[count, total] = price + prices[i], closed
            key = count + 1, total + lowers[i]
            trial = price, (*closed, i)
            if (key not in nxt or price < nxt[key][0]) and allowed(trial[1]):
                nxt[key] = trial
        dp = nxt
    return min(dp.values(), default=None)


def typed_fee_dp(lowers, order, allowed, prices, cap, kinds):
    dp = {(0, (0,) * (1 + max(kinds))): (0, ())}
    for i in order:
        nxt = {}
        for (price, counts), (total, closed) in dp.items():
            if price + prices[i] <= cap:
                key = price + prices[i], counts
                if key not in nxt or total < nxt[key][0]:
                    nxt[key] = total, closed
            g = kinds[i]
            key = price, (*counts[:g], counts[g] + 1, *counts[g + 1:])
            trial = total + lowers[i], (*closed, i)
            if (key not in nxt or trial[0] < nxt[key][0]) and allowed(trial[1]):
                nxt[key] = trial
        dp = nxt
    return dp


def check_typed(hubs, leaves, kinds):
    data = prepare(hubs, leaves, remove_zeros=False)
    if data is None:
        assert not any(reciprocal(hubs, leaves, S) for S in sets(range(len(leaves))))
        return 0
    lowers, base, order, allowed = data
    prices = {i: leaves[i][3] for i in order}
    budget = 13
    got = typed_fee_dp(lowers, order, allowed, prices, budget, kinds)
    scores = {}
    modes = 0
    for opened in sets(range(len(leaves))):
        modes += 1
        if not reciprocal(hubs, leaves, opened):
            continue
        opened = set(opened)
        assert base <= opened
        fee = sum(prices[i] for i in opened - base)
        if fee > budget:
            continue
        closed = set(order) - opened
        key = fee, tuple(sum(kinds[i] == g for i in closed) for g in range(max(kinds) + 1))
        total = sum(lowers[i] for i in closed)
        scores[key] = min(scores.get(key, total), total)
    assert {key: val[0] for key, val in got.items()} == scores
    return modes


def fptas(hubs, leaves, eps):
    data = prepare(hubs, leaves)
    if data is None:
        return None
    lowers, base, order, allowed = data
    if allowed(order):
        return base
    prices = {i: Q(leaves[i][3]) for i in order}
    guess, bound = min(prices.values()), sum(prices.values())
    m = len(order)
    cap = (2 * m) // eps
    best = None
    while True:
        scale = eps * guess / (2 * m)
        states = fee_dp(lowers, order, allowed, {i: p // scale for i, p in prices.items()}, cap)
        if states:
            key = min(states)
            _, closed = states[key]
            opened = set(order) - set(closed)
            true_fee = sum(prices[i] for i in opened)
            if best is None or true_fee < best[0]:
                best = true_fee, base | opened
        if guess >= bound:
            return best[1]
        guess *= 2


def check(hubs, leaves, dual_integer=False):
    eligible = [i for i, leaf in enumerate(leaves) if leaf[3] is not None]
    actual = {}
    modes = 0
    for opened in sets(eligible):
        if reciprocal(hubs, leaves, opened):
            actual[frozenset(opened)] = sum(leaves[i][3] for i in opened)
        modes += 1
    opt = min(actual.values(), default=None)
    for eps in (Q(1, 2), Q(1, 5)):
        reconstructed = fptas(hubs, leaves, eps)
        assert (reconstructed is None) == (opt is None)
        if reconstructed is not None:
            assert actual[frozenset(reconstructed)] <= (1 + eps) * opt
    data = prepare(hubs, leaves, remove_zeros=False)
    if data is None:
        assert opt is None
        return modes, 0, 0
    lowers, base, order, allowed = data
    prices = {i: int(2 * leaves[i][3]) for i in order}
    cap = 15
    exact = fee_dp(lowers, order, allowed, prices, cap)
    reference = {}
    for opened in actual:
        assert base <= opened
        price = sum(prices[i] for i in opened - base)
        closed = set(order) - opened
        key = price, len(closed)
        total = sum(lowers[i] for i in closed)
        if price <= cap:
            reference[key] = min(reference.get(key, total), total)
    assert {key: val[0] for key, val in exact.items()} == reference
    for (price, count), (total, closed) in exact.items():
        opened = base | (set(order) - set(closed))
        assert frozenset(opened) in actual
        assert sum(prices[i] for i in opened - base) == price
    if dual_integer:
        result = sum_dp(lowers, order, allowed, {i: leaves[i][3] for i in order})
        price, closed = result
        opened = base | (set(order) - set(closed))
        assert actual[frozenset(opened)] == opt == price + sum(leaves[i][3] for i in base)
    return modes, cap + 1, int(dual_integer)


if __name__ == '__main__':
    rng = Random(254)
    capacities = (1, 1)
    hubs = Q(19, 20), Q(13, 5)
    count_example = [(capacities, l, 0, fee) for l, fee in
                     [(Q(19, 10), 2), (Q(11, 10), 1), (Q(11, 10), 1), (Q(11, 10), 3)]]
    assert reciprocal(hubs, count_example, {0})
    assert not reciprocal(hubs, count_example, {1, 2})
    samples = [(hubs, count_example, False)]
    for sample in range(360):
        def q(n):
            return Q(rng.randrange(n), rng.randint(1, 6))

        h = rng.randint(1, 7)
        integer = sample % 2 == 1
        caps = (1,) * h if integer else tuple(q(17) for _ in range(h))
        if integer:
            leaves = [(caps, rng.randrange(h + 4), rng.randrange(4), q(20) if rng.randrange(6) else None)
                      for _ in range(rng.randint(1, 6))]
        else:
            leaves = [(caps, q(27), q(7), q(20) if rng.randrange(6) else None)
                      for _ in range(rng.randint(1, 6))]
        hubs = [q(18) for _ in caps]
        if sample % 4:
            hubs = [0] * h
            for _, margin, _, _ in leaves:
                for j in rng.sample(range(h), h):
                    room = min(caps[j], margin)
                    x = rng.choice((0, room, room, room * Q(1, 2)))
                    margin -= x
                    hubs[j] += x
        samples.append((hubs, leaves, integer))
    modes, budget_decisions, integer_exact = map(sum, zip(*(check(*case) for case in samples)))
    print(f'{len(samples)} instances, {modes} exact fixed modes, {budget_decisions} budget decisions, '
          f'{integer_exact} exact integer-lower optimizations, two FPTAS precisions')

    reduction_modes = reduction_cases = 0
    for n in range(2, 4):
        for weights in product(range(1, 4), repeat=n):
            W = sum(weights)
            for B in range(1, W):
                expected = any(sum(S) == B for S in sets(weights))
                for h in (1, 3):
                    caps = (1,) * h
                    hubs = [Q(W - B, h * W)] * h
                    leaves = [(caps, Q(w, W), 0, w) for w in weights]
                    data = prepare(hubs, leaves)
                    assert data is not None
                    lowers, base, order, allowed = data
                    actual = bool(fee_dp(lowers, order, allowed, {i: weights[i] for i in order}, B))
                    assert actual == expected
                    modes = [reciprocal(hubs, leaves, S) for S in sets(range(n))
                             if sum(weights[i] for i in S) <= B]
                    assert any(modes) == expected
                    reduction_modes += len(modes)
                    reduction_cases += 1
    print(f'{reduction_cases} unit-capacity subset-sum reductions, {reduction_modes} budget-relevant modes')

    a, b = (3, Q(5, 2)), (1, Q(1, 2))
    hubs = Q(3, 5), 5
    leaves = [(a, 3, 0, 1), (a, Q(11, 5), 0, 2), (a, Q(11, 5), 0, 3),
              (a, 1, 0, 4), (b, Q(9, 10), 0, 6)]
    lowers, base, order, allowed = prepare(hubs, leaves, remove_zeros=False)
    prices = {i: leaves[i][3] for i in order}
    typed = typed_fee_dp(lowers, order, allowed, prices, 5, [0, 0, 0, 0, 1])
    assert allowed((0, 3)) and allowed((1, 2))
    assert not reciprocal(hubs, leaves, {1, 2}) and reciprocal(hubs, leaves, {0, 3})
    assert (5, (2, 1)) not in typed  # Mere coordinatewise comparability is insufficient.

    nested_modes = 0
    for sample in range(95):
        h = rng.randint(2, 5)
        caps = tuple(Q(rng.randint(2, 4), 2) for _ in range(h))
        leaves, kinds = [], []
        for g in range(rng.randint(2, 3)):
            vector = tuple(cap + g * Q(1, 3) for cap in caps)
            for i in range(rng.randint(1, 2)):
                l = Q(rng.randint(5 - 2 * g, 6 - 2 * g), 4)
                leaves.append((vector, l, 0, rng.randint(0, 5)))
                kinds.append(g)
        hubs = tuple(Q(rng.randint(0, 11), 4) for _ in range(h))
        nested_modes += check_typed(hubs, leaves, kinds)
    print(f'95 nested-profile instances ({nested_modes} exact modes on admitted geometries); '
          'non-nested counterexample reproduced')
