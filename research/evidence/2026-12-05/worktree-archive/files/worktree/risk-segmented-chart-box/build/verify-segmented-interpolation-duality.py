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


def probability_vertices(lower, upper):
    charts = len(lower)
    vertices = set()
    for remaining in range(charts):
        other = [i for i in range(charts) if i != remaining]
        for tail in product(*[(lower[i], upper[i]) for i in other]):
            missing = 1 - sum(tail)
            if lower[remaining] <= missing <= upper[remaining]:
                weights = [0] * charts
                weights[remaining] = missing
                for i, value in zip(other, tail, strict=True):
                    weights[i] = value
                vertices.add(tuple(weights))
    return vertices


def interpolate_minimum(coefficients, common, lo, hi, lower, upper, budget):
    d = len(lo)
    inequalities = [[1]*d+[0]*(d+1)]
    right = [budget]
    for i, (l, u) in enumerate(zip(lo, hi, strict=True)):
        for k in range(l, u):
            slope = F(1,k+1)-F(1,k)
            row = [0]*(2*d+1)
            row[i], row[d+i] = float(slope), -1
            inequalities.append(row)
            right.append(float(-F(1,k)+slope*k))

    for p in probability_vertices(lower, upper):
        coeff = [sum(w*c for w,c in zip(p, col, strict=True))
                 for col in zip(*coefficients, strict=True)]
        inequalities.append([0]*d+[float(c) for c in coeff]+[-1])
        right.append(-float(sum(w*c for w,c in zip(p, common, strict=True))))

    result = linprog(
        [0]*(2*d)+[1], A_ub=inequalities, b_ub=right,
        bounds=[*zip(lo,hi,strict=True), *[(float(F(1,u)),float(F(1,l))) for l,u in zip(lo,hi,strict=True)], (0,None)],
        method="highs",
    )
    assert result.success, result.message
    return result.fun


def check():
    rng = Random(22970)
    checked = integer_gap = 0
    for _ in range(320):
        d, charts = rng.randrange(2,5), rng.randrange(2,5)
        lo = [rng.randrange(1,4) for _ in range(d)]
        hi = [l+rng.randrange(4) for l in lo]
        cap = rng.randrange(sum(lo),sum(hi)+1)
        coefficients = [[F(rng.randrange(8),rng.randrange(1,8)) for _ in range(d)]
                        for _ in range(charts)]
        common = [F(rng.randrange(4),rng.randrange(1,8)) for _ in range(charts)]
        pl = [F(rng.randrange(3), 4*charts) for _ in range(charts)]
        pu = [l + (1-l)*F(rng.randrange(1,5),4) for l in pl]
        if sum(pu) < 1:
            continue
        segments = []
        for i, (l,u) in enumerate(zip(lo,hi,strict=True)):
            for k in range(l+1,u+1):
                segments.append(([row[i]*F(1,k*(k-1)) for row in coefficients],1))
        upper_risks = risk(coefficients,common,hi)
        exact_candidate, _ = optimize_certificate(upper_risks,segments,sum(hi)-cap,pl,pu)
        direct = interpolate_minimum(coefficients,common,lo,hi,pl,pu,cap)
        assert abs(float(exact_candidate)-direct) < 10**-7
        integer = exact_minimum(coefficients,common,lo,hi,pl,pu,cap)
        assert exact_candidate <= integer
        checked += 1
        integer_gap += float(integer) > direct + 10**-7
    print(f"{checked} independent secant LP matches, with {integer_gap} strict integer gaps")

    a = [[F(2), F(0)], [F(0), F(2)]]
    common, lo, hi, lower, upper = [F(0)]*2, [1,1], [2,2], [F(0)]*2, [F(1)]*2
    assert interpolate_minimum(a,common,lo,hi,lower,upper,3) == 1.5
    assert exact_minimum(a,common,lo,hi,lower,upper,3) == 2
    print("Controlled example: interpolated risk 3/2, exact integer risk 2")


check()
