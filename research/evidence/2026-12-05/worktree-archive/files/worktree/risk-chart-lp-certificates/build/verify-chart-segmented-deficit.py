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


def risk_bound_levels(coefficients, common, lower, upper, probability_lower, probability_upper, budget):
    scores = risk(coefficients, common, upper)
    weights = worst_weights(scores, probability_lower, probability_upper)
    weighted_costs = [sum(w * c for w, c in zip(weights, col, strict=True))
                      for col in zip(*coefficients, strict=True)]
    base = sum(w * r for w, r in zip(weights, scores, strict=True))
    intervals = [[(0, u-l)] if u > l else [] for l, u in zip(lower, upper, strict=True)]
    bounds = []
    for _ in range(4):
        deficit = max(0, sum(upper) - budget)
        result = base
        segments = [(c / ((u-a) * (u-a-1)), b-a)
                    for u, c, pieces in zip(upper, weighted_costs, intervals, strict=True)
                    for a, b in pieces]
        for marginal, width in sorted(segments):
            removed = min(deficit, width)
            deficit -= removed
            result += removed * marginal
        assert deficit == 0
        bounds.append(result)

        divided = []
        for pieces in intervals:
            updated = []
            for a, b in pieces:
                if b-a == 1:
                    updated.append((a,b))
                else:
                    half = (a+b)//2
                    updated.extend([(a,half),(half,b)])
            divided.append(updated)
        intervals = divided
    return bounds, weights


def fixed_weight_optimum(coefficients, common, lower, upper, weights, budget):
    minimum = None
    for n in product(*(range(l, u + 1) for l, u in zip(lower, upper, strict=True))):
        if sum(n) <= budget:
            scores = risk(coefficients, common, n)
            value = sum(w * r for w, r in zip(weights, scores, strict=True))
            if minimum is None or value < minimum:
                minimum = value
    assert minimum is not None
    return minimum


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
    rng = Random(42095)
    improvements = [0, 0, 0, 0]
    extra_exclusions = [0, 0, 0, 0]
    cases = 0
    for _ in range(400):
        d = rng.randrange(2, 5)
        charts = rng.randrange(2, 5)
        lower = tuple(rng.randrange(1, 4) for _ in range(d))
        upper = tuple(l + rng.randrange(9) for l in lower)
        budget = rng.randrange(sum(lower), sum(upper) + 1)
        coefficients = [[F(rng.randrange(8), rng.randrange(1, 8)) for _ in range(d)]
                        for _ in range(charts)]
        common = [F(rng.randrange(4), rng.randrange(1, 9)) for _ in range(charts)]
        probability_lower = [F(rng.randrange(4), 4 * charts) for _ in range(charts)]
        probability_upper = [l + (1 - l) * F(rng.randrange(1, 5), 4)
                             for l in probability_lower]
        if sum(probability_upper) < 1:
            continue

        levels, weights = risk_bound_levels(coefficients, common, lower, upper,
                                               probability_lower, probability_upper, budget)
        opt_fixed = fixed_weight_optimum(coefficients, common, lower, upper, weights, budget)
        opt_robust = exact_minimum(coefficients, common, lower, upper, probability_lower,
                                   probability_upper, budget)
        assert levels == sorted(levels)
        assert levels[-1] == opt_fixed <= opt_robust
        cases += 1
        target = opt_robust - (opt_robust - levels[0]) / 10
        for i, bound in enumerate(levels):
            improvements[i] += bound > levels[0]
            extra_exclusions[i] += bound > target >= levels[0]
    print(f"{cases} boxes, improvements against one step {improvements}")
    print(f"Additional exclusions {extra_exclusions}")


check()
