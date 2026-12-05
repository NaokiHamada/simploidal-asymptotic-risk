"""Exact scratch checks for signed-separator-rounding.md."""

from collections import defaultdict
from fractions import Fraction as F
from itertools import combinations, product
from pathlib import Path
from random import Random
from runpy import run_path

exact_cut = run_path(str(Path(__file__).with_name("signed-block-rounding-r183-check.py")))["exact_cut"]
BITS = tuple(product((0, 1), repeat=2))


def finite_min(values):
    return min((x for x in values if x is not None), default=None)


def clause(u, v, pu, pv):
    return (u, v), {bits: 0 if bits[0] == pu or bits[1] == pv else None for bits in BITS}


def restrict(scope, table, fixed):
    free = tuple(v for v in scope if v not in fixed)
    result = {}
    for bits in product((0, 1), repeat=len(free)):
        assignment = {**fixed, **dict(zip(free, bits))}
        result[bits] = table[tuple(assignment[v] for v in scope)]
    return free, result


def admissible(f):
    a, b, c, d = (f[key] for key in BITS)
    return b is None or c is None or (a is not None and d is not None and a + d <= b + c)


def reflected(f, left, right):
    return {(i, j): f[i ^ left, j ^ right] for i, j in BITS}


def choose_polarity(terms):
    adj = defaultdict(list)
    free = set()
    for scope, table in terms:
        free.update(scope)
        if len(scope) != 2:
            continue
        u, v = scope
        valid = [flip for flip in (0, 1) if admissible(reflected(table, 0, flip))]
        if not valid:
            return None
        if len(valid) == 1:
            adj[u].append((v, valid[0]))
            adj[v].append((u, valid[0]))
    flips = {}
    for u in free:
        if u in flips:
            continue
        flips[u] = 0
        stack = [u]
        while stack:
            v = stack.pop()
            for w, parity in adj[v]:
                expected = flips[v] ^ parity
                if w not in flips:
                    flips[w] = expected
                    stack.append(w)
                elif flips[w] != expected:
                    return None
    return flips


def local_terms(terms, flips):
    """Return exact minimum and truth bits after a certified polarity choice."""
    constant, weights, soft, hard_arcs, pins = F(0), defaultdict(F), [], [], []
    for scope, table in terms:
        if all(x is None for x in table.values()):
            return None, None, 0
        if not scope:
            constant += table[()]
        elif len(scope) == 1:
            v, = scope
            a, b = (table[(i ^ flips[v],)] for i in (0, 1))
            if a is None or b is None:
                pins.append((v, int(a is None)))
                constant += b if a is None else a
            else:
                constant += a
                weights[v] += b - a
        else:
            u, v = scope
            polarized = reflected(table, flips[u], flips[v])
            assert admissible(polarized)
            support = [p for p in BITS if polarized[p] is not None]
            if len(support) == 4:
                a, b, c, d = (polarized[p] for p in BITS)
                constant += a
                weights[u] += c - a
                weights[v] += d - c
                soft.append((v, u, b + c - a - d))
            else:
                base = support[0]
                dw = [F(0), F(0)]
                varying = tuple({p[i] for p in support} for i in (0, 1))
                if len(support) == 2:
                    other = support[1]
                    i = next(i for i in (0, 1) if other[i] != base[i])
                    dw[i] = (polarized[other] - polarized[base]) / F(other[i] - base[i])
                elif len(support) == 3:
                    for i in (0, 1):
                        lo = next(p for p in support if p[i] == 0 and tuple(x ^ (k == i) for k, x in enumerate(p)) in support)
                        hi = tuple(x ^ (k == i) for k, x in enumerate(lo))
                        dw[i] = polarized[hi] - polarized[lo]
                intercept = polarized[base] - sum(a * b for a, b in zip(dw, base))
                assert all(polarized[p] == intercept + sum(a * b for a, b in zip(dw, p)) for p in support)
                constant += intercept
                weights[u] += dw[0]
                weights[v] += dw[1]
                for var, states in zip((u, v), varying):
                    if len(states) == 1:
                        pins.append((var, next(iter(states))))
                if all(len(s) == 2 for s in varying):
                    if (0, 1) not in support:
                        hard_arcs.append((v, u))
                    if (1, 0) not in support:
                        hard_arcs.append((u, v))
    constant += sum(min(0, cost) for cost in weights.values())
    hard = 1 + sum(map(abs, weights.values())) + sum(cap for _, _, cap in soft)

    def network(source, sink):
        yield from soft
        yield from ((u, v, hard) for u, v in hard_arcs)
        for u, value in pins:
            yield (source, u, hard) if value else (u, sink, hard)
        for u, cost in weights.items():
            yield (u, sink, cost) if cost >= 0 else (source, u, -cost)

    val, side = exact_cut(flips, network)
    if val >= hard:
        return None, None, 1
    assignment = {v: int(v in side) ^ flip for v, flip in flips.items()}
    assert all(table[tuple(assignment[v] for v in scope)] is not None for scope, table in terms)
    assert constant + val == sum(table[tuple(assignment[v] for v in scope)] for scope, table in terms)
    return constant + val, assignment, 1


def optimize(bags, *, compress):
    """Bags are in parent-first order, each with owned terms and a deletion set."""
    children = [[] for _ in bags]
    adhesion = []
    for i, (parent, vertices, _, _) in enumerate(bags):
        adhesion.append(tuple(sorted(set(vertices) & set(bags[parent][1]))) if parent is not None else ())
        if parent is not None:
            children[parent].append(i)
    results, witnesses = {}, {}
    cut_counts = [0 for _ in bags]
    refinements = 0
    for i in reversed(range(len(bags))):
        _, vertices, owned, deletes = bags[i]
        interface = set(adhesion[i]).union(*(adhesion[j] for j in children[i]))
        start = tuple(sorted(set(deletes).union(adhesion[i] if compress else interface)))
        tables = [*owned, *(unary(v, 0) for v in vertices), *((adhesion[j], results[j]) for j in children[i])]
        results[i] = {bits: None for bits in product((0, 1), repeat=len(adhesion[i]))}
        witnesses[i] = {}
        for bits in product((0, 1), repeat=len(start)):
            fixed = dict(zip(start, bits))
            rhs = [restrict(*term, fixed) for term in tables]
            if any(all(value is None for value in f.values()) for _, f in rhs):
                continue
            flips = choose_polarity(rhs)
            candidates = [(fixed, rhs, flips)]
            if flips is None:
                assert compress
                refinements += 1
                residual = tuple(sorted(interface.difference(fixed)))
                candidates = []
                for extra in product((0, 1), repeat=len(residual)):
                    expanded = {**fixed, **dict(zip(residual, extra))}
                    final = [restrict(*term, expanded) for term in tables]
                    polarity = choose_polarity(final)
                    assert polarity is not None
                    candidates.append((expanded, final, polarity))
            for chosen, reduced, polarity in candidates:
                value, free, cuts = local_terms(reduced, polarity)
                cut_counts[i] += cuts
                if value is None:
                    continue
                state = tuple(chosen[v] for v in adhesion[i])
                current = results[i][state]
                if current is None or value < current:
                    results[i][state] = value
                    witnesses[i][state] = {**chosen, **free}
        assert cut_counts[i] <= 2 ** len(set(deletes).union(interface))
    if results[0][()] is None:
        return None, None, cut_counts, refinements
    stack = [(0, ())]
    full = {}
    while stack:
        i, state = stack.pop()
        partial = witnesses[i][state]
        assert all(v not in full or full[v] == val for v, val in partial.items())
        full.update(partial)
        stack.extend((j, tuple(partial[v] for v in adhesion[j])) for j in children[i])
    return results[0][()], full, cut_counts, refinements


def evaluate(assignment, terms):
    vals = [table[tuple(assignment[v] for v in scope)] for scope, table in terms]
    return None if None in vals else sum(vals)


def all_owned(bags):
    return [term for _, _, terms, _ in bags for term in terms]


def direct(bags):
    vertices = tuple(sorted({v for _, bag, _, _ in bags for v in bag}))
    terms = all_owned(bags)
    return finite_min(evaluate(dict(zip(vertices, bits)), terms) for bits in product((0, 1), repeat=len(vertices)))


def unary(v, w):
    return (v,), {(0,): 0, (1,): w}


def random_bags(rng):
    sizes = [rng.randint(2, 4)] + [rng.randint(1, 2) for _ in range(rng.randint(1, 3))]
    bags = []
    size = 0
    for i, new in enumerate(sizes):
        parent = rng.randrange(i) if i else None
        shared = rng.sample(bags[parent][1], rng.randrange(1, 3)) if i else []
        owned = [unary(v, F(rng.randint(-7, 7), rng.randint(1, 4))) for v in range(size, size + new)]
        vertices = (*shared, *range(size, size + new))
        size += new
        for _ in range(rng.randrange(2, 8)):
            u, v = rng.sample(vertices, 2)
            owned.append(clause(u, v, *rng.choices((0, 1), k=2)))
        deletes = next(
            set(subset) for k in range(len(vertices) + 1)
            for subset in combinations(vertices, k)
            if choose_polarity([(scope, table) for scope, table in owned if not set(scope).intersection(subset)]) is not None
        )
        bags.append((parent, vertices, owned, deletes))
    return bags


def gadget(m):
    left, right = tuple(range(m)), tuple(range(m, 2 * m))
    terms = [unary(v, 1) for v in (*left, *right)]
    terms += [clause(u, v, 1, 1) for i, u in enumerate(left) for j, v in enumerate(right) if i != j]
    bags = [(None, (*left, *right), terms, ())]
    for i, a in enumerate(left):
        b = right[i]
        y, z, w = range(2 * m + 3 * i, 2 * m + 3 * i + 3)
        private = [clause(u, v, 1, 1) for u, v in ((a, y), (b, z), (y, z), (y, w), (z, w))]
        private += [unary(v, cost) for v, cost in ((y, 2), (z, 2), (w, 1))]
        table = tuple(finite_min(evaluate({a: s, b: t, y: p, z: q, w: r}, private) for p, q, r in product((0, 1), repeat=3)) for s, t in BITS)
        assert table == (4, 3, 3, 3)
        bags.append((0, (a, b, y, z, w), private, (w,)))
    return bags


def main():
    pair_checks = 0
    for values in product((-2, 0, 3, None), repeat=4):
        table = dict(zip(BITS, values))
        for flips in BITS:
            if not admissible(reflected(table, *flips)):
                continue
            for states in product((None, 0, 1), repeat=2):
                fixed = {v: s for v, s in enumerate(states) if s is not None}
                scope, restricted = restrict((0, 1), table, fixed)
                result, _, _ = local_terms([(scope, restricted)], {v: flips[v] for v in scope})
                assert result == finite_min(restricted.values())
                pair_checks += 1
    print(f"256 extended tables, {pair_checks} admissible polarity/pinning cuts verified")
    rng = Random(184)
    counts = [0, 0, 0, 0]
    for _ in range(450):
        bags = random_bags(rng)
        v, witness, cuts, refined = optimize(bags, compress=True)
        baseline, _, basic_cuts, _ = optimize(bags, compress=False)
        assert v == baseline == direct(bags)
        if v is not None:
            assert v == evaluate(witness, all_owned(bags))
        counts = [a + b for a, b in zip(counts, (v is None, sum(cuts), sum(basic_cuts), refined))]
    print(f"450 exhaustive global comparisons ({counts[0]} infeasible): compressed/basic cuts {counts[1]}/{counts[2]}, refinements {counts[3]}")
    for m in (3, 4, 8, 20, 60):
        bags = gadget(m)
        val, witness, cuts, refined = optimize(bags, compress=True)
        assert val == evaluate(witness, all_owned(bags)) == 4 * m
        assert cuts[0] == 1 and sum(cuts) <= 8 * m + 1 and not refined
        if m <= 3:
            assert val == direct(bags)
            ordinary, _, plain, _ = optimize(bags, compress=False)
            center_states = sum(evaluate(dict(enumerate(bits)), bags[0][2]) is not None
                                for bits in product((0, 1), repeat=2 * m))
            assert ordinary == val and plain[0] == center_states
            assert center_states == 2 ** (m + 1) + m - 1
            expensive = {v: int(v not in (0, m)) for v in range(2 * m)}
            assert evaluate(expensive, bags[0][2]) == 2 * m - 2
        print(f"crown({m}) + {m} triangles: cost {val}, {sum(cuts)} cuts (1 central), no refinements")


if __name__ == "__main__":
    main()





