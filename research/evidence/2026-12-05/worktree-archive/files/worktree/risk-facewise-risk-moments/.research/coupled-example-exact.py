from fractions import Fraction as F
from itertools import product

def r(x):
    return 2 * x * (1 - x)

for scale in (F(1, 2), F(1, 4), F(1, 16), F(1, 256)):
    left = (scale / 2, 3 * scale / 4, scale)
    middle = (F(1, 4), F(1, 2), F(3, 4))
    for edge in product(left, repeat=3):
        for x in product(middle, repeat=3):
            proper = [r(u) * r(t) for u, t in zip(x, edge)]
            boundary = [r(u) * (1-t) ** 2 for u, t in zip(x, edge)]
            transfer = sum(a * b for a, b in zip(proper, boundary)) / sum(a*a for a in proper)
            edge_variance = 1 / sum(r(t) ** 2 for t in edge)
            assert transfer * scale >= F(9, 512)
            assert edge_variance * scale ** 2 >= F(1, 12)
            assert transfer ** 2 * edge_variance * scale ** 4 >= F(9, 512) ** 2 / 12
print("Exact transfer and variance bounds verified on 2916 rational square designs.")
