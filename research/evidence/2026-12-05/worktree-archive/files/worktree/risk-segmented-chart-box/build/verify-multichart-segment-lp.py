from scipy.optimize import linprog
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


def exact_certificate(corner, segments, deficit, probability):
    bound = sum(w * r for w, r in zip(probability, corner, strict=True))
    for rate, length in sorted((sum(w * c for w, c in zip(probability, coeff, strict=True)), length)
                               for coeff, length in segments):
        take = min(length, deficit)
        bound += take * rate
        deficit -= take
    assert deficit == 0
    return bound


def rational_feasible(values, lower, upper):
    candidate = [max(lo, min(hi, F(round(p * 10**12), 10**12)))
                 for p, lo, hi in zip(values, lower, upper, strict=True)]
    difference = 1 - sum(candidate)
    for i in range(len(values)):
        if difference > 0:
            change = min(difference, upper[i] - candidate[i])
        else:
            change = max(difference, lower[i] - candidate[i])
        candidate[i] += change
        difference -= change
    assert difference == 0
    return candidate


def optimize_certificate(corner, segments, deficit, lower, upper):
    m, n = len(corner), len(segments)
    cap = max((max(row) for row, _ in segments), default=F(0))
    inequalities = [[*[-float(c) for c in row], 1, *[-int(i == j) for j in range(n)]]
                    for i, (row, _) in enumerate(segments)]
    result = linprog(
        [*[-float(c) for c in corner], -deficit, *[length for _, length in segments]],
        A_ub=inequalities if n else None, b_ub=[0]*n if n else None,
        A_eq=[[1]*m+[0]*(n+1)], b_eq=[1],
        bounds=[*[(float(l), float(u)) for l, u in zip(lower, upper, strict=True)],
                (0, float(cap)), *[(0, None)]*n],
        method="highs",
    )
    assert result.success, result.message
    candidate = rational_feasible(result.x[:m], lower, upper)
    value = exact_certificate(corner, segments, deficit, candidate)
    assert abs(float(value) + result.fun) < 10**-7
    return value, candidate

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
    rng = Random(993500)
    improved = exact = cases = excluded = 0
    for _ in range(390):
        d, charts = rng.randrange(2, 5), rng.randrange(3, 6)
        lower = tuple(rng.randrange(1, 4) for _ in range(d))
        upper = tuple(l + rng.randrange(4) for l in lower)
        budget = rng.randrange(sum(lower), sum(upper) + 1)
        coefficients = [[F(rng.randrange(8), rng.randrange(1, 8)) for _ in range(d)]
                        for _ in range(charts)]
        corner_without_common = risk(coefficients, [F(0)] * charts, upper)
        common = [max(corner_without_common) - c + F(rng.randrange(2), 16) for c in corner_without_common]
        corner = risk(coefficients, common, upper)
        lo = [F(rng.randrange(4), 4 * charts) for _ in range(charts)]
        hi = [l + (1-l) * F(rng.randrange(1, 5), 4) for l in lo]
        if sum(hi) < 1:
            continue
        segments = []
        for i, (floor, ceiling) in enumerate(zip(lower, upper, strict=True)):
            if floor == ceiling:
                continue
            half = (ceiling - floor + 1) // 2
            left = [(ceiling, half), (ceiling-half, ceiling-floor-half)]
            for start, length in left:
                if length:
                    costs = [row[i] / (start * (start-1)) for row in coefficients]
                    segments.append((costs, length))
        deficit = sum(upper)-budget
        baseline = exact_certificate(corner, segments, deficit, worst_weights(corner, lo, hi))
        candidate, _ = optimize_certificate(corner, segments, deficit, lo, hi)
        bound = max(candidate, baseline)
        minimum = exact_minimum(coefficients, common, lower, upper, lo, hi, budget)
        assert bound <= minimum
        cases += 1
        improved += bound > baseline + F(1, 10**10)
        exact += bound == minimum
        target = baseline + (minimum - baseline) / 20
        excluded += bound > target + F(1, 10**10)
    print(f"{cases} boxes: {improved} stronger certificates, {exact} exact minima, "
          f"{excluded} additional exclusions")
    test, mix = optimize_certificate([F(1)]*3, [((F(1),F(0),F(0)),1),
                                                ((F(0),F(1),F(0)),1),
                                                ((F(0),F(0),F(1)),1)], 1, [F(0)]*3, [F(1)]*3)
    assert test <= F(4,3)
    assert min(mix) > F(3,10)
    print(f"Three-chart example: exact balanced certificate 4/3, rational LP witness {test}")


check()
