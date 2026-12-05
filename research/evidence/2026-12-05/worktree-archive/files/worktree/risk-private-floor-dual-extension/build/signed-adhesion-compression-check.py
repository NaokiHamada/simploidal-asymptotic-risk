"""Exact independent tests for the adhesion-compression scratch note."""

from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from random import Random
from runpy import run_path

prior = run_path(str(Path(__file__).with_name("signed-ternary-separator-check.py")))
Network = prior["Network"]
def full_submodular(table):
    """Test sparse extended tables directly."""
    for x, y in combinations(table, 2):
        meet, join = tuple(map(min, zip(x, y))), tuple(map(max, zip(x, y)))
        if meet not in table or join not in table or table[meet] + table[join] > table[x] + table[y]:
            return False
    return True
polarize = prior["polarize"]


def support_encoding(n, domain):
    whole = (1 << n) - 1
    bottom, top = whole, 0
    for x in domain:
        bottom &= x
        top |= x
    arcs = []
    for i in range(n):
        bit = 1 << i
        if not (bottom & bit) and top & bit:
            common = whole
            for x in domain:
                if x & bit:
                    common &= x
            arcs.append((bit, common))
    return bottom, top, arcs


def support_matches(x, bottom, top, arcs):
    return (x & top) == x and (x & bottom) == bottom and all(
        not (x & source) or (x & targets) == targets for source, targets in arcs
    )


def check_supports():
    n = 4
    whole = 1 << n
    total = 0
    for encoded in range(1, 1 << whole):
        domain = {x for x in range(whole) if encoded & (1 << x)}
        lattice = all(x & y in domain and x | y in domain for x, y in combinations(domain, 2))
        m = support_encoding(n, domain)
        represented = {x for x in range(whole) if support_matches(x, *m)}
        assert lattice == (domain == represented)
        total += lattice
    return total


def network_extension(seed):
    cases = cuts = 0
    rng = Random(seed)
    for _ in range(180):
        n = rng.randint(3, 5)
        hidden = rng.randint(0, 2)
        nodes = tuple(range(n + hidden))
        known_valid = tuple(rng.randrange(2) for _ in nodes)
        soft = [(u, v, F(rng.randint(1, 10), rng.randint(1, 3))) for u, v in (rng.sample(nodes, 2) for _ in range(11))]
        hard = [(u, v) for u, v in (rng.sample(nodes, 2) for _ in range(8)) if known_valid[u] <= known_valid[v]]
        pins = [(v, known_valid[v]) for v in rng.sample(nodes, rng.randint(0, 2))]
        weights = [F(rng.randint(-7, 7), rng.randint(1, 3)) for _ in nodes]
        direct = {}
        for bits in product((0, 1), repeat=len(nodes)):
            if any(bits[v] != b for v, b in pins) or any(bits[u] > bits[v] for u, v in hard):
                continue
            value = sum(w * b for w, b in zip(weights, bits)) + sum(w for u, v, w in soft if bits[u] and not bits[v])
            direct[bits[:n]] = min(value, direct.get(bits[:n], value))
        L = max(direct.values()) - min(direct.values()) + F(1, 2)
        graph = Network()
        graph.vertices.update((*nodes, *range(len(nodes), len(nodes) + n)))
        graph.soft.extend(soft)
        graph.hard.extend(hard)
        graph.pins.extend(pins)
        graph.weights.update(dict(zip(nodes, weights)))
        for i in range(n):
            j = i + len(nodes)
            graph.soft.extend(((i, j, L), (j, i, L)))
        complete = {}
        for x in product((0, 1), repeat=n):
            target = min(w + L * sum(a != b for a, b in zip(x, y)) for y, w in direct.items())
            cost, _ = graph.solve(tuple((i + len(nodes), bit) for i, bit in enumerate(x)))
            assert cost == target
            if x in direct:
                assert target == direct[x]
            complete[x] = target
            cuts += 1
        assert full_submodular(complete)
        cases += 1
    return cases, cuts


def recover_groups(table):
    finite = tuple(table)
    n = len(finite[0])
    inverse = {}
    reps = []
    offsets, pins = {}, {}
    for i in range(n):
        column = tuple(row[i] for row in finite)
        if len(set(column)) == 1:
            pins[i] = column[0]
        elif column in inverse:
            offsets[i] = inverse[column]
        else:
            reps.append(i)
            inverse[column] = i, 0
            inverse[tuple(1 - bit for bit in column)] = i, 1
            offsets[i] = i, 0
    quotient = {tuple(row[i] for i in reps): cost for row, cost in table.items()}
    return reps, offsets, pins, quotient


def grouping_check(seed):
    rng = Random(seed)
    tested = 0
    for _ in range(200):
        classes = rng.randint(1, 3)
        q = {x: rng.randint(-7, 8) for x in product((0, 1), repeat=classes) if rng.random() < 0.8}
        if not q:
            continue
        links = list(range(classes)) + [rng.randrange(-1, classes) for _ in range(rng.randint(2, 4))]
        flips = [rng.randrange(2) for _ in links]
        table = {tuple((x[j] if j >= 0 else 0) ^ d for j, d in zip(links, flips)): cost for x, cost in q.items()}
        reps, offsets, pins, quotient = recover_groups(table)
        assert len(reps) <= classes
        for bits in product((0, 1), repeat=len(links)):
            compatible = all(bits[i] ^ bits[rep] == offset for i, (rep, offset) in offsets.items())
            q_bits = tuple(bits[rep] for rep in reps)
            assert full_submodular(polarize(table, bits)) == (compatible and full_submodular(polarize(quotient, q_bits)))
            tested += 1
        for state, cost in quotient.items():
            rvals = dict(zip(reps, state))
            restored = {**pins, **{i: rvals[rep] ^ offset for i, (rep, offset) in offsets.items()}}
            assert table[tuple(restored[i] for i in range(len(links)))] == cost
    return tested


def long_example(r, h):
    m = 3 * r
    groups = tuple(tuple((g, j) for j in range(h)) for g in range(m))
    right = tuple(range(m))
    same_cut = Network()
    compact_cut = Network()
    message = {}
    for state in product((0, 1), repeat=3):
        literal_ports = [v for v in state for _ in range(h)]
        message[state] = min(
            sum(priv) for priv in product((0, 1), repeat=3)
            if sum(priv) >= 2 and all(a or z for a, z in product(literal_ports, priv))
        )
        assert message[state] == 3 - state[0] * state[1] * state[2]
    polarity = {(g, j): j % 2 for g, j in product(range(m), range(h))}
    for graph, all_ports in ((same_cut, True), (compact_cut, False)):
        ports = tuple(port for members in groups for port in (members if all_ports else members[:1]))
        graph.vertices.update((*ports, *right))
        graph.constant = F(m)
        graph.weights.update({p: F(1, h) if all_ports else F(1) for p in ports})
        graph.weights.update({vertex: F(-1) for vertex in right})
        graph.hard.extend((b, a) for b, a in product(right, ports))
        for i, group in enumerate(groups):
            if all_ports:
                for clone in group[1:]:
                    graph.hard.extend(((group[0], clone), (clone, group[0])))
        for i in range(r):
            reps = tuple(groups[j][0] for j in range(3 * i, 3 * i + 3))
            graph.add_table(reps, message, i)
        cost, side = graph.solve()
        assert cost == 5 * r
        normalized = {port: int(group[0] in side) for group in groups for port in group}
        original = {port: val ^ polarity[port] for port, val in normalized.items()}
        assert all(original[port] ^ original[group[0]] == polarity[port] for group in groups for port in group)
        private = [message[tuple(normalized[groups[j][0]] for j in range(3 * i, 3 * i + 3))] for i in range(r)]
        root = sum(F(v, h) for v in normalized.values()) + sum(b not in side for b in right)
        assert root + sum(private) == cost
        assert all(normalized[a] or b not in side for a, b in product(normalized, right))
    return cost, len(same_cut.vertices), len(compact_cut.vertices)


if __name__ == "__main__":
    print(f"65,535 arbitrary 4-bit supports checked; {check_supports()} lattice-closed")
    cases, cuts = network_extension(2027)
    print(f"{cases} arbitrary-size generated networks, {cuts} pinned Hamming extension cuts")
    print(f"{grouping_check(2107)} prescribed-polarity grouping comparisons + exact traceback")
    for r, h in ((1, 2), (2, 3), (3, 7), (4, 32)):
        val, big, small = long_example(r, h)
        print(f"r={r}, h={h}: adhesion={3*h}, cost={val}; root {big} -> {small} nonterminal vertices")


