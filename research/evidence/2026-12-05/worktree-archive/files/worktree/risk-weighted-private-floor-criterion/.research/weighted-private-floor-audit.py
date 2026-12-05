from fractions import Fraction as Q
from itertools import product
from math import gcd, lcm
from random import Random

def pair(k, a, b, p, price_a, price_b, floor_a, floor_b):
    first = max(floor_a, a - k)
    second = max(floor_b, b - k)
    extra = max(0, p - first - second)
    return price_a * first + price_b * second + min(price_a, price_b) * extra

def criterion(root_floor, bound, pieces, price):
    grid = [Q(t, 4) for t in range(4 * root_floor, 4 * bound + 1)]
    totals = [sum(f(k) for f, _ in pieces) for k in grid]
    delta = [left - right for left, right in zip(totals, totals[1:])]
    assert delta == sorted(delta, reverse=True)
    assert all(grid[i].denominator <= 2 for i in range(1, len(delta)) if delta[i - 1] != delta[i])
    plateau = totals.index(totals[-1])
    phi = grid[plateau]
    assert phi.denominator <= 2
    ceil = -(-phi.numerator // phi.denominator)
    terminal = lambda k: price * k + sum(f(k) for f, _ in pieces)
    real_restricted = terminal(phi)
    integer_restricted = terminal(ceil)
    real = min(terminal(k) for k in grid)
    integer = min(terminal(k) for k in grid if k.denominator == 1)
    if phi > root_floor:
        slope = 2 * (totals[plateau - 2] - totals[plateau])
        integer_drop = terminal(ceil - 1) - terminal(ceil) + price
        assert (real_restricted == real) == (slope >= price)
        assert (integer_restricted == integer) == (integer_drop >= price)
        real_gcd = sum(unit for func, unit in pieces if func(phi - Q(1, 4)) > func(phi))
        integer_gcd = sum(unit for func, unit in pieces if func(ceil - 1) > func(ceil))
        assert slope >= real_gcd and integer_drop >= integer_gcd
    return phi, real, integer, real_restricted, integer_restricted

random = Random(252880)
for _ in range(800):
    pieces = []
    for _ in range(random.randrange(1, 5)):
        a, b, p = (random.randrange(7) for _ in range(3))
        price_a, price_b = prices = [Q(random.randrange(1, 6), random.randrange(1, 5)) for _ in range(2)]
        unit = lcm(*(price.denominator for price in prices))
        price_gcd = Q(gcd(*(int(price * unit) for price in prices)), unit)
        floors = [random.randrange(3) for _ in range(2)]
        pieces.append((lambda k, a=a, b=b, p=p, x=price_a, y=price_b, fa=floors[0], fb=floors[1]: pair(k, a, b, p, x, y, fa, fb), price_gcd))
    criterion(random.randrange(3), 6, pieces, Q(random.randrange(1, 8), random.randrange(1, 5)))

private = [(lambda k: pair(k, 3, 4, 2, 1, 1, 0, 0), 1)]
assert criterion(0, 4, private, Q(3, 2)) == (Q(5, 2), Q(23, 4), 6, Q(23, 4), Q(13, 2))
leaf = [(lambda k: max(0, 3 - k), 1)]
assert criterion(0, 4, private + leaf, Q(3, 2)) == (3, Q(25, 4), Q(13, 2), Q(13, 2), Q(13, 2))
for side_a, side_b in (([4, 4], [7]), ([Q(5, 6)], [Q(2, 3)]), ([5, 5, 5], [7, 7])):
    first, second = sum(side_a), sum(side_b)
    delta = first - second
    assert delta > 0
    for step in range(5):
        k = Q(step, 4)
        assert min(first * x + second * y for x, y in product([Q(j, 4) for j in range(5)], repeat=2) if x + y >= 1 and x >= 1 - k) == second + delta * (1 - k)
print("800 weighted attachment systems checked on a quarter-grid; both strict separation examples and 15 sharpness values")
