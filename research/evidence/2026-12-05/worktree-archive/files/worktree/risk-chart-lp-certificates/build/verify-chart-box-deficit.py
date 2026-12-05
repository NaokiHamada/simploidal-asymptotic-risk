from fractions import Fraction as F
from itertools import product
from random import Random


def worst_weights(scores, lower, upper):
    weights = list(lower)
    remaining = 1 - sum(weights)
    for j in sorted(range(len(scores)), key=scores.__getitem__, reverse=True):
        added = min(remaining, upper[j] - weights[j])
        weights[j] += added
        remaining -= added
    assert remaining == 0
    return weights


def risk(coefficients, common, n):
    return [value + sum(c / k for c, k in zip(row, n, strict=True))
            for row, value in zip(coefficients, common, strict=True)]


def lower_bound(coefficients, common, lower, upper, probability_lower, probability_upper, budget):
    scores = risk(coefficients, common, upper)
    weights = worst_weights(scores, probability_lower, probability_upper)
    weighted_costs = [sum(w * c for w, c in zip(weights, col, strict=True))
                      for col in zip(*coefficients, strict=True)]
    bound = upper_risk = sum(w * r for w, r in zip(weights, scores, strict=True))
    deficit = max(0, sum(upper) - budget)
    losses = [(c / (u * (u - 1)), u - l)
              for l, u, c in zip(lower, upper, weighted_costs, strict=True) if u > l]
    for cost, headroom in sorted(losses):
        taken = min(deficit, headroom)
        bound += cost * taken
        deficit -= taken
    assert deficit == 0
    return upper_risk, bound


def exact_minimum(coefficients, common, lower, upper, probability_lower, probability_upper, budget):
    minimum = None
    for n in product(*(range(l, u + 1) for l, u in zip(lower, upper, strict=True))):
        if sum(n) <= budget:
            scores = risk(coefficients, common, n)
            weights = worst_weights(scores, probability_lower, probability_upper)
            value = sum(w * r for w, r in zip(weights, scores, strict=True))
            if minimum is None or value < minimum:
                minimum = value
    assert minimum is not None
    return minimum


def check():
    rng = Random(20793)
    cases = improvement = hits = exact = 0
    for _ in range(700):
        d = rng.randrange(2, 6)
        charts = rng.randrange(2, 6)
        lower = tuple(rng.randrange(1, 5) for _ in range(d))
        upper = tuple(l + rng.randrange(5) for l in lower)
        budget = rng.randrange(sum(lower), sum(upper) + 1)
        if rng.randrange(5) == 0:
            budget = sum(upper) + rng.randrange(4)
        coefficients = [[F(rng.randrange(8), rng.randrange(1, 8)) for _ in range(d)]
                        for _ in range(charts)]
        common = [F(rng.randrange(4), rng.randrange(1, 9)) for _ in range(charts)]
        probability_lower = [F(rng.randrange(4), 4 * charts) for _ in range(charts)]
        probability_upper = [l + (1 - l) * F(rng.randrange(1, 5), 4)
                             for l in probability_lower]
        if sum(probability_upper) < 1:
            continue
        base, bound = lower_bound(coefficients, common, lower, upper,
                                  probability_lower, probability_upper, budget)
        minimum = exact_minimum(coefficients, common, lower, upper,
                                probability_lower, probability_upper, budget)
        assert base <= bound <= minimum, (base, bound, minimum)
        cases += 1
        improvement += base < bound
        exact += bound == minimum
        if base < minimum:
            target = minimum - (minimum - base) / 10
            hits += base <= target < bound
    print(f"{cases} boxes: {improvement} tighter, {exact} exact, {hits} additional exclusions")
    base, bound = lower_bound([[F(1), F(1)], [F(2), F(1)]], [F(0), F(0)],
                              [1, 1], [2, 2], [F(0), F(0)], [F(1), F(1)], 3)
    assert base == F(3, 2) and bound == 2
    print(f"Controlled example: upper-corner risk {base}, exact deficit bound {bound}, target 7/4")


check()
