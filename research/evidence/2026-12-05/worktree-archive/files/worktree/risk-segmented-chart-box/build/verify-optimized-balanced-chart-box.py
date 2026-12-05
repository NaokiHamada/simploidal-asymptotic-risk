from fractions import Fraction as F
from itertools import combinations, product
from random import Random


def dot(left, right):
    return sum((x*y for x, y in zip(left, right, strict=True)), F(0))


def certificate(corner, segments, deficit, probability):
    weights = (probability, 1 - probability)
    bound = dot(corner, weights)
    for rate, length in sorted((dot(coefficients, weights), count) for coefficients, count in segments):
        take = min(length, deficit)
        bound += take * rate
        deficit -= take
    assert deficit == 0
    return bound


def best_certificate(corner, segments, deficit, lower, upper):
    knots = {lower, upper}
    if deficit:
        for (cost_a, _), (cost_b, _) in combinations(segments, 2):
            dh = cost_a[0] - cost_b[0]
            dl = cost_a[1] - cost_b[1]
            if dh != dl:
                intersection = dl / (dl - dh)
                if lower < intersection < upper:
                    knots.add(intersection)
    values = [(certificate(corner, segments, deficit, q), q) for q in knots]
    return max(values)


def check():
    rng = Random(871203)
    improvements = interior = certified = exact = 0
    for _ in range(360):
        d = rng.randrange(2, 5)
        floors = [rng.randrange(1, 4) for _ in range(d)]
        ceilings = [l + rng.randrange(5) for l in floors]
        budget = rng.randrange(sum(floors), sum(ceilings) + 1)
        deficit = sum(ceilings) - budget
        a = [F(rng.randrange(8), rng.randrange(1, 8)) for _ in range(d)]
        b = [F(rng.randrange(8), rng.randrange(1, 8)) for _ in range(d)]
        at_upper = [sum(c / n for c, n in zip(row, ceilings, strict=True)) for row in (a,b)]
        match = max(at_upper)
        constant = [match - value + F(rng.choice([0, 0, 1]), 16) for value in at_upper]
        lower = F(rng.randrange(4), 10)
        upper = F(rng.randrange(7, 11), 10)
        corner = [offset + sum(c / n for c, n in zip(row, ceilings, strict=True))
                  for row, offset in zip((a,b), constant, strict=True)]
        segments = []
        for i, (floor, ceiling) in enumerate(zip(floors, ceilings, strict=True)):
            size = ceiling - floor
            first = (size + 1) // 2
            if size:
                delta = F(1, (ceiling - 1) * ceiling)
                segments.append(((a[i] * delta, b[i] * delta), first))
            if size > first:
                after = ceiling - first
                delta = F(1, (after - 1) * after)
                segments.append(((a[i] * delta, b[i] * delta), size - first))

        worst_at_corner = upper if corner[0] >= corner[1] else lower
        baseline = certificate(corner, segments, deficit, worst_at_corner)
        strengthened, selected = best_certificate(corner, segments, deficit, lower, upper)
        minimum = None
        for rows in product(*(range(l, u + 1) for l, u in zip(floors, ceilings, strict=True))):
            if sum(rows) > budget:
                continue
            scores = [offset + sum(c / n for c, n in zip(row, rows, strict=True))
                      for row, offset in zip((a,b), constant, strict=True)]
            value = max(dot(scores, (q, 1 - q)) for q in (lower, upper))
            minimum = value if minimum is None else min(minimum, value)

        assert baseline <= strengthened <= minimum
        for j in range(35):
            q = lower + (upper - lower) * j / 34
            assert certificate(corner, segments, deficit, q) <= strengthened
        improvements += baseline < strengthened
        interior += lower < selected < upper
        exact += strengthened == minimum
        target = baseline + (minimum - baseline) / 20
        certified += target < strengthened
    print(f"360 boxes: {improvements} improvements, {interior} interior optima, "
          f"{exact} exact robust bounds, {certified} extra infeasibility certificates")

    segments = [((F(1), F(0)), 1), ((F(0), F(1)), 1)]
    assert certificate([F(1),F(1)], segments, 1, F(1)) == F(1)
    assert best_certificate([F(1),F(1)], segments, 1, F(0), F(1)) == (F(3,2), F(1,2))
    print("Controlled example: risk bound increases from 1 to 3/2")


check()
