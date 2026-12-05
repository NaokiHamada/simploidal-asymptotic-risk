"""Exact checks for the ternary separator cut reduction."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from random import Random
from runpy import run_path

exact_cut = run_path(str(Path(__file__).with_name("signed-block-rounding-r183-check.py")))["exact_cut"]
BITS = tuple(product((0, 1), repeat=3))


def full_submodular(table):
    for x, y in combinations(table, 2):
        if table[x] is None or table[y] is None:
            continue
        meet, join = tuple(map(min, zip(x, y))), tuple(map(max, zip(x, y)))
        a, b = table[meet], table[join]
        if a is None or b is None or a + b > table[x] + table[y]:
            return False
    return True


def extension(domain, bits):
    width = max(domain.values()) - min(domain.values()) + 1
    return {x: min(value + width * sum(a != b for a, b in zip(x, y)) for y, value in domain.items()) for x in bits}


def xor_constraints(table):
    """Pairwise forbidden XORs, derived before selecting a global polarity."""
    domain = {x: v for x, v in table.items() if v is not None}
    if not domain:
        return None, (), ()
    n = len(next(iter(domain)))
    fixed = {i: next(iter(domain))[i] for i in range(n) if len({x[i] for x in domain}) == 1}
    free = tuple(i for i in range(n) if i not in fixed)
    reduced = {tuple(x[i] for i in free): val for x, val in domain.items()}
    bits = tuple(product((0, 1), repeat=len(free)))
    constraints, forbidden = [], []
    for i, j in combinations(range(len(free)), 2):
        projected = {(x[i], x[j]) for x in reduced}
        for pair in product((0, 1), repeat=2):
            if pair not in projected:
                constraints.append((free[i], free[j], int(pair[0] == pair[1])))
                forbidden.append((i, j, pair))
    generated = {x for x in bits if all((x[i], x[j]) != pair for i, j, pair in forbidden)}
    if generated != reduced.keys():
        return None, (), ()
    extended = extension(reduced, bits)
    for i, j in combinations(range(len(free)), 2):
        for x in bits:
            if x[i] or x[j]:
                continue
            u, v = tuple(b ^ (k == i) for k, b in enumerate(x)), tuple(b ^ (k == j) for k, b in enumerate(x))
            w = tuple(b ^ (k == i or k == j) for k, b in enumerate(x))
            delta = extended[x] + extended[w] - extended[u] - extended[v]
            if delta:
                constraints.append((free[i], free[j], int(delta > 0)))
    return constraints, fixed, forbidden


def polarize(table, flips):
    return {tuple(a ^ b for a, b in zip(x, flips)): v for x, v in table.items()}


class Network:
    def __init__(self):
        self.constant = F(0)
        self.vertices = set()
        self.weights = defaultdict(F)
        self.soft, self.hard, self.pins = [], [], []

    def add_table(self, variables, table, tag):
        domain = {x: v for x, v in table.items() if v is not None}
        self.vertices.update(variables)
        fixed = {i: next(iter(domain))[i] for i in range(len(variables)) if len({x[i] for x in domain}) == 1}
        self.pins.extend((variables[i], bool(b)) for i, b in fixed.items())
        free = tuple(i for i in range(len(variables)) if i not in fixed)
        reduced = {tuple(x[i] for i in free): val for x, val in domain.items()}
        n = len(free)
        bits = tuple(product((0, 1), repeat=n))
        local = tuple(variables[i] for i in free)
        for i, j in combinations(range(n), 2):
            projected = {(x[i], x[j]) for x in reduced}
            assert (0, 0) in projected and (1, 1) in projected
            if (0, 1) not in projected:
                self.hard.append((local[j], local[i]))
            if (1, 0) not in projected:
                self.hard.append((local[i], local[j]))
        f = extension(reduced, bits)
        coeff = {}
        for x in bits:
            support = frozenset(i for i, b in enumerate(x) if b)
            coeff[support] = f[x] - sum(c for indices, c in coeff.items() if indices < support)
        self.constant += coeff[frozenset()]
        for i, u in enumerate(local):
            self.weights[u] += coeff[frozenset({i})]
        cubic = coeff.get(frozenset({0, 1, 2}), 0)
        if cubic:
            aux = ("aux", tag)
            self.vertices.add(aux)
            self.weights[aux] += (1 if cubic > 0 else 2) * abs(cubic)
            for u in local:
                self.add_pair(aux, u, -abs(cubic))
        for i, j in combinations(range(n), 2):
            self.add_pair(local[i], local[j], coeff[frozenset({i, j})] + max(0, cubic))

    def add_pair(self, u, v, coeff):
        assert coeff <= 0
        if coeff:
            self.soft.append((u, v, -coeff))
            self.weights[u] += coeff

    def solve(self, fixed=()):
        constant = self.constant + sum(min(0, c) for c in self.weights.values())
        hard = 1 + sum(map(abs, self.weights.values())) + sum(c for _, _, c in self.soft)

        def arcs(source, sink):
            yield from self.soft
            yield from ((u, v, hard) for u, v in self.hard)
            for u, b in (*self.pins, *fixed):
                yield (source, u, hard) if b else (u, sink, hard)
            for u, value in self.weights.items():
                yield (u, sink, value) if value >= 0 else (source, u, -value)

        cost, side = exact_cut(self.vertices, arcs)
        return None if cost >= hard else cost + constant, side


def check_table(table, *, run_cuts):
    constraints, _, _ = xor_constraints(table)
    if all(v is None for v in table.values()):
        assert constraints is None
        return 0
    cuts = 0
    for flips in BITS:
        transformed = polarize(table, flips)
        submodular = full_submodular(transformed)
        assert submodular == (constraints is not None and all(flips[i] ^ flips[j] == need for i, j, need in constraints))
        if submodular and run_cuts:
            graph = Network()
            graph.add_table((0, 1, 2), transformed, 0)
            assert len(graph.vertices) <= 4
            for x, val in transformed.items():
                got, _ = graph.solve(tuple(enumerate(x)))
                assert got == val
                cuts += 1
    return cuts


def check_gadget(r, *, brute=False):
    m = 3 * r
    graph = Network()
    left, right = tuple(range(m)), tuple(range(m, 2 * m))
    graph.vertices.update((*left, *right))
    # Orient state 1 as selection on the port shore and nonselection on
    # the opposite shore, so each central clause is right=>left.
    graph.hard.extend((b, a) for a, b in product(left, right))
    graph.constant += m
    graph.weights.update({**{a: F(1) for a in left}, **{b: F(-1) for b in right}})
    for i in range(r):
        table = {}
        for bits in BITS:
            choices = [
                sum(selected) for selected in BITS
                if sum(selected) >= 2 and all(port or priv for port in bits for priv in selected)
            ]
            table[bits] = min(choices)
            assert table[bits] == 3 - bits[0] * bits[1] * bits[2]
        graph.add_table(tuple(range(3 * i, 3 * i + 3)), table, i)
    cost, side = graph.solve()
    assert cost == 5 * r
    if brute:
        independent = []
        for bits in product((0, 1), repeat=9 * r):
            if all(bits[a] or bits[b] for a, b in product(left, right)):
                if all(
                    sum(bits[2 * m + 3 * i:2 * m + 3 * i + 3]) >= 2
                    and all(bits[a] or bits[y] for a in range(3 * i, 3 * i + 3) for y in range(2 * m + 3 * i, 2 * m + 3 * i + 3))
                    for i in range(r)
                ):
                    independent.append(sum(bits))
        assert min(independent) == cost
    return cost, len(graph.vertices) - 2 * m


def main():
    cuts = 0
    exhaustive = 0
    for values in product((-2, 3, None), repeat=8):
        cuts += check_table(dict(zip(BITS, values)), run_cuts=True)
        exhaustive += 1
    print(f"{exhaustive} extended ternary tables ×8 polarities, {cuts} pinned exact network cuts")
    rng = Random(1843)
    holdout = 0
    for _ in range(500):
        holdout += check_table(
            {x: None if rng.randrange(5) == 0 else F(rng.randint(-20, 20), rng.randint(1, 5)) for x in BITS},
            run_cuts=True,
        )
    print(f"500 signed rational holdouts ×8 polarities, {holdout} pinned exact network cuts")
    for r in (1, 2, 5, 20):
        print(f"r={r}: root cut gives (optimum, auxiliaries)={check_gadget(r, brute=r < 3)}")


if __name__ == "__main__":
    main()

