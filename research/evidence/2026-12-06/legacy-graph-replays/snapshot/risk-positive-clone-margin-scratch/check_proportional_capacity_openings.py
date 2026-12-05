from fractions import Fraction as Q
from itertools import product
from random import Random

from check_capacity_profiles_full_open import reciprocal
from check_variable_hub_full_open import prepare
from directed_oracle import sets


def proportional_dp(data, coeff, prices, budget):
    lowers, base, order, allowed = data
    # Positive coefficients suffice: a zero-capacity leaf cannot have a positive optional lower.
    order.sort(key=lambda i: -Q(lowers[i], coeff[i]))
    dp = {(0, 0): (0, ())}
    for i in order:
        nxt = {}
        for (price, accumulated), (total, closed) in dp.items():
            if price + prices[i] <= budget:
                key = price + prices[i], accumulated
                if key not in nxt or total < nxt[key][0]:
                    nxt[key] = total, closed
            key = price, accumulated + coeff[i]
            trial = total + lowers[i], (*closed, i)
            if (key not in nxt or trial[0] < nxt[key][0]) and allowed(trial[1]):
                nxt[key] = trial
        dp = nxt
    return dp


def check(hubs, leaves, coeff, budget):
    possible = {}
    modes = 0
    for opened in sets(i for i, leaf in enumerate(leaves) if leaf[3] is not None):
        if reciprocal(hubs, leaves, opened):
            possible[frozenset(opened)] = sum(leaves[i][3] for i in opened)
        modes += 1
    data = prepare(hubs, leaves, remove_zeros=False)
    if data is None:
        assert not possible
        return modes
    lowers, base, order, allowed = data
    prices = {i: leaves[i][3] for i in order}
    expected = {}
    for opened in possible:
        assert base <= opened
        price = sum(prices[i] for i in opened - base)
        if price > budget:
            continue
        closed = set(order) - opened
        key = price, sum(coeff[i] for i in closed)
        value = sum(lowers[i] for i in closed)
        expected[key] = min(expected.get(key, value), value)
    dp = proportional_dp(data, coeff, prices, budget)
    assert {k: value[0] for k, value in dp.items()} == expected
    if dp:
        key = min(dp)
        closed = dp[key][1]
        picked = base | (set(order) - set(closed))
        assert possible[frozenset(picked)] == min(possible.values())
    return modes


def reduction(weights, target):
    n = len(weights)
    v = [w + 1 for w in weights] + [1] * n
    K = 4 * (max(weights) + 2)
    P = sum(v)
    D = target + n
    coeff = [K - 2 * t for t in v]
    hubs = n * K - 2 * P + 2 * D, P - D
    leaves = [((a, a), K, t, 1) for a, t in zip(coeff, v)]
    assert min(hubs) > 0 and min(coeff) > K // 2
    return hubs, leaves, coeff


if __name__ == '__main__':
    rng = Random(257)
    modes = 0
    for sample in range(250):
        h = rng.randint(1, 6)
        base = tuple(Q(rng.randrange(8), rng.randint(1, 5)) for j in range(h))
        coeff = [rng.randint(1, 7) for i in range(rng.randint(1, 6))]
        leaves = [(tuple(a * c for c in base), Q(rng.randrange(25), rng.randint(1, 5)),
                   Q(rng.randrange(6), rng.randint(1, 5)), rng.randint(0, 7) if rng.randrange(6) else None)
                  for a in coeff]
        hubs = [Q(rng.randrange(22), rng.randint(1, 5)) for c in base]
        if sample % 3:
            hubs = [0] * h
            for caps, remaining, _, _ in leaves:
                for j in rng.sample(range(h), h):
                    flow = min(remaining, caps[j]) * rng.choice((0, Q(1, 2), 1, 1))
                    hubs[j] += flow
                    remaining -= flow
        modes += check(hubs, leaves, coeff, 12)
    print(f'250 proportional DP instances, {modes} exact reciprocal modes')

    reductions = reduction_modes = 0
    sources = [(w, T) for n in (2, 3) for w in product(range(1, 4), repeat=n)
               for T in range(sum(w) + 1)]
    wide = 2**211 + 19, 2**180 + 1, 2**159 + 1
    sources.extend((wide, T) for T in (wide[1], wide[1] + 1, wide[0] + wide[1]))
    for w, T in sources:
        n = len(w)
        hubs, leaves, coeff = reduction(w, T)
        reduction_modes += check(hubs, leaves, coeff, n)
        yes = any(sum(S) == T for S in sets(w))
        actual = any(reciprocal(hubs, leaves, S) for S in sets(range(2 * n), n))
        assert actual == yes
        reductions += 1
    print(f'{reductions} rank-one unit-fee reductions, {reduction_modes} exact fixed modes')
