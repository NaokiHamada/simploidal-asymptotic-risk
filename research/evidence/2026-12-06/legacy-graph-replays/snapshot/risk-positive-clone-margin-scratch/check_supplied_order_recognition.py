from bisect import bisect_left
from fractions import Fraction as Q
from itertools import product
from math import lcm
from random import Random

from check_capacity_profiles_full_open import reciprocal
from directed_oracle import sets


def violation(earlier, later, first_lower, second_lower, subset):
    return (sum(earlier[j] for j in subset) >= first_lower
            and sum(later[j] for j in subset) < second_lower)


def brute(earlier, later, first_lower, second_lower):
    return next((A for A in sets(range(len(earlier)))
                 if violation(earlier, later, first_lower, second_lower, A)), None)


def integer_scale(values, threshold):
    denom = lcm(Q(threshold).denominator, *(Q(c).denominator for c in values))
    return tuple(int(c * denom) for c in values), int(threshold * denom)


def knapsack(earlier, later, first_lower, second_lower):
    if second_lower <= 0:
        return None
    weights, threshold = integer_scale(later, second_lower)
    profits, target = integer_scale(earlier, first_lower)
    capacity = threshold - 1
    states = {0: (0, ())}
    for j, (w, p) in enumerate(zip(weights, profits)):
        if w > capacity:
            continue
        nxt = dict(states)
        for weight, (profit, chosen) in states.items():
            if weight + w <= capacity and (weight + w not in nxt or profit + p > nxt[weight + w][0]):
                nxt[weight + w] = profit + p, (*chosen, j)
        states = nxt
    return next((A for p, A in states.values() if p >= target), None)


def grouped(earlier, later, first_lower, second_lower):
    # Brute count tuples to check exactly the proposed bounded-variable ILP projection.
    flags = {}
    for j, pair in enumerate(zip(earlier, later)):
        flags.setdefault(pair, []).append(j)
    for counts in product(*(range(len(js) + 1) for js in flags.values())):
        a = sum(x * pair[0] for x, pair in zip(counts, flags))
        b = sum(x * pair[1] for x, pair in zip(counts, flags))
        if a >= first_lower and b < second_lower:
            return tuple(j for x, js in zip(counts, flags.values()) for j in js[:x])
    return None


def two_halves(earlier, later, first_lower, second_lower):
    h = len(earlier)
    pivot = h // 2
    right = sorted((sum(later[j] for j in A), sum(earlier[j] for j in A), A)
                   for A in sets(range(pivot, h)))
    weights = [weight for weight, profit, A in right]
    best = []
    for weight, profit, A in right:
        best.append((profit, A) if not best or profit > best[-1][0] else best[-1])
    for A in sets(range(pivot)):
        bound = second_lower - sum(later[j] for j in A)
        k = bisect_left(weights, bound) - 1
        if k >= 0 and best[k][0] + sum(earlier[j] for j in A) >= first_lower:
            return A + best[k][1]
    return None


def verify_pair(earlier, later, l_i, l_j):
    reference = brute(earlier, later, l_i, l_j)
    for answer in (knapsack(earlier, later, l_i, l_j), grouped(earlier, later, l_i, l_j),
                   two_halves(earlier, later, l_i, l_j)):
        assert (answer is None) == (reference is None)
        if answer is not None:
            assert violation(earlier, later, l_i, l_j, answer)
    easy = l_i - l_j >= sum(max(0, a - b) for a, b in zip(earlier, later))
    assert not easy or reference is None
    return reference


def verify_order(profiles, lowers, order):
    data = list(zip(profiles, lowers))
    families = [frozenset(A for A in sets(range(len(vec))) if sum(vec[j] for j in A) < lower)
                for vec, lower in data]
    prefix = all(families[j] <= families[i] for i, j in zip(order, order[1:]))
    assert prefix == all(families[order[j]] <= families[order[i]]
                         for i in range(len(order)) for j in range(i + 1, len(order)))
    by_size = sorted(range(len(families)), key=lambda i: -len(families[i]))
    chain = all(families[j] <= families[i] for i, j in zip(by_size, by_size[1:]))
    assert chain == all(A <= B or B <= A for A in families for B in families)
    return prefix, chain


def check_reductions(w, T):
    earlier, later = tuple(2 * x for x in w), w
    hit = any(sum(A) == T for A in sets(w))
    l_i, l_j = 2 * T, T + 1
    assert l_i >= l_j
    assert (verify_pair(earlier, later, l_i, l_j) is not None) == hit
    _, chain = verify_order([earlier, later], [l_i, l_j], [0, 1])
    assert chain  # Proportional families are always nested.
    h = len(earlier)
    leaves = [(tuple(2 * h * v for v in caps), 2 * h * lower + 1, 1, 1)
              for caps, lower in [(earlier, l_i), (later, l_j)]]
    assert reciprocal([2] * h, leaves, {0, 1})

    for a, b, x, y in [((*earlier, 2 * T - 1), (*later, T + 1), l_i, l_j),
                       ((*earlier, 1), (*earlier, 2 * T + 1), 2 * T, 2 * T + 1)]:
        assert all(v > 0 for v in (*a, *b))
        assert 0 < x <= sum(a) and 0 < y <= sum(b)
        assert (verify_pair(a, b, x, y) is not None) == hit
        assert violation(b, a, y, x, (len(w),))
        _, chain = verify_order([a, b], [x, y], [0, 1])
        assert chain == (not hit)
        # Positive integral geometry after one global scaling. Neither opening is forced.
        h = len(a)
        leaves = [(tuple(2 * h * v for v in caps), 2 * h * lower + 1, 1, 1)
                  for caps, lower in [(a, x), (b, y)]]
        assert reciprocal([2] * h, leaves, {0, 1})


if __name__ == '__main__':
    rng = Random(256)
    for trial in range(400):
        h = rng.randint(1, 7)
        base = [(Q(rng.randrange(9), rng.randint(1, 5)), Q(rng.randrange(9), rng.randint(1, 5)))
                for _ in range(rng.randint(1, min(5, h)))]
        earlier, later = zip(*(rng.choice(base) for j in range(h)))
        l_i, l_j = (Q(rng.randrange(20), rng.randint(1, 5)) for j in range(2))
        verify_pair(earlier, later, l_i, l_j)
        verify_pair(later, earlier, l_j, l_i)

    reductions = 0
    for n in (2, 3, 4):
        for w in product(range(1, 4), repeat=n):
            for T in range(1, sum(w)):
                check_reductions(w, T)
                reductions += 1
    assert verify_pair((4, 8), (2, 4), 6, 4) is None  # The sufficient inequality need not hold.

    for trial in range(150):
        caps = [Q(rng.randrange(9), rng.randint(1, 5)) for _ in range(rng.randint(1, 7))]
        coefficients = [Q(rng.randint(1, 9), rng.randint(1, 5)) for _ in range(rng.randint(2, 7))]
        lowers = [Q(rng.randrange(20), rng.randint(1, 5)) for _ in coefficients]
        profiles = [tuple(coefficient * value for value in caps) for coefficient in coefficients]
        rank_one_order = sorted(range(len(lowers)), key=lambda i: -lowers[i] / coefficients[i])
        assert verify_order(profiles, lowers, rank_one_order) == (True, True)
    print(f'800 rational pair comparisons; {reductions} source targets across three reductions; '
          '150 proportional ratio orders')
