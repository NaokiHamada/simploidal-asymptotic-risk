from fractions import Fraction
from itertools import permutations, product
from random import Random


tile = tuple(product((0, 1), (2, 3, 4))) + ((2, 3),)
edges = tile + tuple((a + 5, b + 5) for a, b in tile) + ((4, 10), (9, 10))
witness = (Fraction(3, 2),) * 10 + (Fraction(2),)
assert sum(witness) == 17
assert len([1 for a, b in edges if witness[a] + witness[b] == 3]) == 2 * len(tile)
cycle = ((0, 2), (2, 3), (3, 1), (1, 4), (4, 0))
assert all(tuple(sorted(edge)) in tile for edge in cycle)
assert sorted(vertex for edge in cycle for vertex in edge) == [i for i in range(5) for _ in range(2)]
assert all(witness[a] + witness[b] >= 3 for a, b in edges)
for anchor in (2, 3):
    local = min(sum(x) for x in product(range(4), repeat=5)
                if x[4] + anchor >= 3 and all(x[a] + x[b] >= 3 for a, b in tile))
    assert local == 8
assert min(anchor + 2 * 8 for anchor in (2, 3)) == 18


rng = Random(468219)
checks = 0
for _ in range(400):
    size = rng.randrange(2, 6)
    bounds = [rng.randrange(1, 450) for _ in range(size)]
    actual = [rng.randrange(b + 1) for b in bounds]
    reserve = rng.randrange(400)
    admitted = sum(bounds) + reserve
    for order in permutations(range(size)):
        remaining = admitted
        for index, later in enumerate(order):
            remaining -= actual[later]
            assert remaining >= reserve + sum(bounds[i] for i in order[index + 1:])
        declined = admitted - 1
        available = declined - reserve
        for i in order:
            if bounds[i] > available:
                break
            available -= bounds[i]
        else:
            raise AssertionError("A budget below the summed plan must be declined")
        assert declined == admitted - 1
        checks += 1
print(f"{checks} component orders at the admission boundary; fractional value 17 and exact integer minimum 18")
