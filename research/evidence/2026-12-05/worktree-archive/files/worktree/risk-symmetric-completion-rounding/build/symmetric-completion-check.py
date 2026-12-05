"""Exact closure and closed-lattice checks for symmetric completion."""

from itertools import combinations
from random import Random


def closure(x, rules):
    while True:
        before = x
        for A, i in rules:
            if A & x == A:
                x |= i
        if x == before:
            return x


def check_table(g, bits, hard, known_hyperedges=None):
    rules = set()
    for i in bits:
        candidates = [A for A in range(len(g)) if not A & i and g[A | i] > g[A]]
        minimal = [A for A in candidates if not any(B != A and B & A == B for B in candidates)]
        rules.update((A, i) for A in minimal)

    hyperedges = {A | i for A, i in rules}
    completed = [(T ^ i, i) for T in hyperedges for i in bits if T & i]
    closed = {}
    for x in range(len(g)):
        c = closure(x, rules)
        assert closure(x, completed) == c
        assert c.bit_count() - g[c] <= x.bit_count() - g[x]
        if c == x:
            closed[x] = x.bit_count() - g[x]
            assert all(g[x | i] == g[x] for i in bits if not x & i)
    for U, V in combinations(closed, 2):
        assert closed[U] + closed[V] >= closed[U & V] + closed[closure(U | V, rules)]
    viable = [x for x in range(len(g)) if all(x & e for e in hard)]
    assert min(x.bit_count() - g[x] for x in viable) == min(closed[x] for x in viable if x in closed)
    if known_hyperedges is not None:
        forced = [(T ^ i, i) for T in known_hyperedges for i in bits if T & i]
        assert {closure(x, forced) for x in range(len(g))} == set(closed)
    return len(closed), len(rules)


def random_test():
    rng = Random(200)
    totals = [0, 0]
    for _ in range(350):
        n = rng.randint(1, 6)
        bits = tuple(1 << i for i in range(n))
        weights = tuple(rng.randint(0, 5) for _ in bits)
        c = rng.randint(0, sum(weights) + 1)
        edges = [rng.randrange(1, 1 << n) for _ in range(rng.randint(0, 12))]
        hard = [rng.randrange(1, 1 << n) for _ in range(rng.randint(0, n))]
        # A max-with-zero square of a nonnegative modular function
        # is monotone supermodular, as are the positive products.
        g = [max(sum(w for i, w in zip(bits, weights) if i & x) - c, 0) ** 2
             + sum(T & x == T for T in edges) for x in range(1 << n)]
        closed, rules = check_table(g, bits, hard)
        totals = [a + b for a, b in zip(totals, (closed, rules))]
    print("350 composite tables, closed states and minimal triggers:", totals)

    for _ in range(220):
        n = rng.randint(1, 6)
        bits = tuple(1 << i for i in range(n))
        edges = [rng.randrange(1, 1 << n) for _ in range(rng.randint(0, 12))]
        g = [sum(T & x == T for T in edges) for x in range(1 << n)]
        check_table(g, bits, [], edges)
    print("220 randomly prescribed symmetric families realized by unit stars")


def star_obstruction():
    for n in range(3, 9):
        bits = tuple(1 << i for i in range(n))
        top = (1 << n) - 1
        rules = [(top ^ i, i) for i in bits]
        D = {x for x in range(top + 1) if closure(x, rules) == x}
        assert D == {x for x in range(top + 1) if x.bit_count() != n - 1}
        for i, j in combinations(bits, 2):
            assert {x & (i | j) for x in D} == {0, i, j, i | j}
        i, j, k = bits[:3]
        witnesses = [top ^ i ^ j, top ^ i ^ k, top]
        for flips in range(top + 1):
            a, b, c = [x ^ flips for x in witnesses]
            majority = (a & b) | (a & c) | (b & c)
            assert majority ^ flips not in D
    print("Private stars through eight ports defeat every polarity")


if __name__ == "__main__":
    random_test()
    star_obstruction()

