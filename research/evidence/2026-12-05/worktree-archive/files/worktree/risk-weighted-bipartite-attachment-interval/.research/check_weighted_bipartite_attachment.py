from fractions import Fraction
from itertools import product
from random import Random


def mirror_masses(prices, internals, root_neighbors):
    caps = [min(prices[i], prices[j]) for i, j in internals]
    masses = set()
    for amounts in product(*(range(c+1) for c in caps)):
        remaining = list(prices)
        for (i, j), val in zip(internals, amounts):
            remaining[i] -= val
            remaining[j] -= val
        if all(v >= 0 and (v == 0 or i in root_neighbors) for i, v in enumerate(remaining)):
            masses.add(sum(amounts))
    return masses


def doubled_hall(prices, edges, root_amount):
    n = len(prices)+1
    margins = prices + [root_amount]
    neighbor = [0]*n
    for i, j in edges:
        neighbor[i] |= 1 << j
        neighbor[j] |= 1 << i
    # Capacitated Hall tests on every subset of source-side clones.
    for bits in range(1 << n):
        demand = 0
        reachable = 0
        for i, supply in enumerate(margins):
            if bits & (1 << i):
                demand += supply
                reachable |= neighbor[i]
        if demand > sum(q for j, q in enumerate(margins) if reachable & (1 << j)):
            return False
    return True


def verify(prices, internals, root_neighbors, root_price):
    masses = mirror_masses(prices, internals, root_neighbors)
    root_edges = [(i, len(prices)) for i in root_neighbors]
    actual = {
        t for t in range(root_price+1)
        if doubled_hall(prices, internals + root_edges, t)
    }
    predicted = set()
    if masses:
        lo, hi = min(masses), max(masses)
        assert masses == set(range(lo, hi+1))
        mass = sum(prices)
        predicted = set(range(max(0, mass-2*hi), min(root_price, mass-2*lo)+1))
        for t in predicted:
            h = mass-t
            assert h//2 in masses and (h+1)//2 in masses
    assert predicted == actual, (prices, internals, root_neighbors, root_price)
    return actual


def run():
    assert verify([3, 2], [(0, 1)], {0, 1}, 2) == {1, 2}
    assert verify([3, 2], [(0, 1)], {0}, 2) == {1}
    assert verify([3, 2], [(0, 1)], {1}, 2) == set()
    assert verify([3, 2, 1, 1], [(0, 1), (2, 3)], {0, 1}, 2) == {1, 2}
    assert verify([1], [], {0}, 1) == {1}
    assert verify([], [], set(), 1) == {0}
    assert verify([2, 1, 1], [], {0, 1, 2}, 4) == {4}
    actual = verify([3, 2], [(0, 1)], {0, 1}, 2)
    rational = verify([9, 6], [(0, 1)], {0, 1}, 6)
    assert {Fraction(t, 6) for t in rational} == {
        Fraction(1, 2), Fraction(2, 3), Fraction(5, 6), Fraction(1)
    }
    assert {Fraction(t, 2) for t in actual} <= {Fraction(t, 6) for t in rational}

    count = yes = 0
    for mask in range(16):
        edges = [(i, j) for bit, (i, j) in enumerate(product(range(2), range(2, 4))) if mask & (1 << bit)]
        for rmask in range(16):
            root = {i for i in range(4) if rmask & (1 << i)}
            for prices in ([1, 1, 1, 1], [3, 2, 3, 2], [1, 3, 1, 2]):
                yes += bool(verify(prices, edges, root, 4))
                count += 1
    rng = Random(208)
    for _ in range(300):
        p, q = rng.randrange(3), rng.randrange(3)
        edges = [(i, j) for i in range(p) for j in range(p, p+q) if rng.randrange(2)]
        root = {i for i in range(p+q) if rng.randrange(2)}
        yes += bool(verify([rng.randint(1, 4) for _ in range(p+q)], edges, root, rng.randint(1, 5)))
        count += 1
    print(f"{count} exact Hall-vs-single-mirror cases ({yes} feasible), plus specific examples and a rational grid, passed")


if __name__ == "__main__":
    run()
