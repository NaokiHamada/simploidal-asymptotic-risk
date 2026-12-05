from fractions import Fraction
from itertools import combinations
from random import Random

def optimum(demands, prices, real_witness):
    n = len(prices)
    caps = [0] * n
    for (i, j), d in demands.items():
        caps[i] = max(caps[i], d)
        caps[j] = max(caps[j], d)
    best = sum(w * max(0, -(-value.numerator // value.denominator)) for w, value in zip(prices, real_witness))

    def visit(counts, cost):
        nonlocal best
        i = len(counts)
        if i == n:
            best = min(best, cost)
            return
        floor = max([0, *(demands[j, i] - counts[j] for j in range(i))])
        limit = min(caps[i], int((best - cost) // prices[i]))
        for count in range(floor, limit + 1):
            visit([*counts, count], cost + prices[i] * count)

    visit([], 0)
    return best

r = Random(13831)
edges = list(combinations(range(4), 2))
for _ in range(100):
    z = [Fraction(r.choice((1, 3, 5)), 2) for _ in range(3)] + [Fraction(0)]
    base = {(i, j): int(z[i] + z[j]) for i, j in edges}
    dual = {(i, j): Fraction(r.randrange(1, 6), r.randrange(1, 4)) if j < 3 else 0 for i, j in edges}
    prices = [sum(dual[e] for e in edges if i in e) for i in range(3)] + [Fraction(r.randrange(1, 8), 3)]
    real_base = sum(w * n for w, n in zip(prices, z))
    integer_base = optimum(base, prices, z)
    for g in range(1, 5):
        shift = [r.randrange(-int(g * n), 3) for n in z[:3]] + [0]
        demands = {(i, j): g * base[i, j] + shift[i] + shift[j] for i, j in edges}
        witness = [g * n + t for n, t in zip(z, shift)]
        expected = g * real_base + sum(w * t for w, t in zip(prices, shift)) + (integer_base - real_base if g % 2 else 0)
        assert optimum(demands, prices, witness) == expected

base = {(0, 1): 1, (0, 2): 3, (1, 2): 3}
z = [Fraction(1, 2), Fraction(1, 2), Fraction(5, 2)]
t = [2, 1, 0]
assert [
    optimum({(i, j): g * d + t[i] + t[j] for (i, j), d in base.items()}, [2, 3, 4], [g * v + k for v, k in zip(z, t)])
    for g in range(1, 5)
] == [20, 32, 45, 57]
print("400 exact affine budget checks with rational prices and signed shifts; four triangle example values")
