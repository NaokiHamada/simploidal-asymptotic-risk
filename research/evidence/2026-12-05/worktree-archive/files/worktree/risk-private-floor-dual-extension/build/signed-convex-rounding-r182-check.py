"""Exact finite checks for signed-convex-rounding-r182.md."""

from fractions import Fraction as F
from itertools import combinations, product
from random import Random


def vertices(bounds, rows):
    size = len(bounds)
    inequalities = []
    for i, j, si, sj, rhs in rows:
        coeff = [0] * size
        coeff[i], coeff[j] = si, sj
        inequalities.append((coeff, rhs))
    for i, (lo, hi) in enumerate(bounds):
        for sign, rhs in ((1, lo), (-1, -hi)):
            coeff = [0] * size
            coeff[i] = sign
            inequalities.append((coeff, rhs))
    result = set()
    for indices in combinations(range(len(inequalities)), size):
        matrix = [[F(x) for x in [*inequalities[i][0], inequalities[i][1]]] for i in indices]
        for col in range(size):
            pivot = next((i for i in range(col, size) if matrix[i][col]), None)
            if pivot is None:
                break
            matrix[col], matrix[pivot] = matrix[pivot], matrix[col]
            scale = matrix[col][col]
            matrix[col] = [v / scale for v in matrix[col]]
            for i in range(col + 1, size):
                scale = matrix[i][col]
                if scale:
                    matrix[i] = [a - scale * b for a, b in zip(matrix[i], matrix[col])]
        else:
            point = [F(0)] * size
            for i in reversed(range(size)):
                point[i] = matrix[i][-1] - sum(matrix[i][j] * point[j] for j in range(i + 1, size))
            if all(sum(c * v for c, v in zip(coeff, point)) >= rhs for coeff, rhs in inequalities):
                result.add(tuple(point))
    return result


def satisfies(point, rows):
    return all(si * point[i] + sj * point[j] >= rhs for i, j, si, sj, rhs in rows)


def floor(x):
    return x.numerator // x.denominator


def cost(point, bounds, slopes):
    total = F(0)
    for x, (lo, hi), sequence in zip(point, bounds, slopes):
        integer = floor(x)
        total += sum(sequence[:integer - lo])
        if integer < hi:
            total += (x - integer) * sequence[integer - lo]
    return total


def clause_satisfied(bits, clauses):
    return all(bits[i] == (si == 1) or bits[j] == (sj == 1) for i, j, si, sj in clauses)


def orients(flips, clauses):
    return all((si == sj) != (flips[i] == flips[j]) for i, j, si, sj in clauses)


def check_cut(clauses, flips, weights):
    """Enumerate cuts of the proposed network and compare their costs."""
    hard = 1 + sum(map(abs, weights))
    costs = tuple(-w if flip else w for w, flip in zip(weights, flips))
    arcs = [
        (j, i) if (si == 1) != flips[i] else (i, j)
        for i, j, si, _ in clauses
    ]
    constant = sum(w for w, flip in zip(weights, flips) if flip)
    constant += sum(w for w in costs if w < 0)
    cut_values, feasible_values = [], []
    for side in product((False, True), repeat=len(weights)):
        b = tuple(p != flip for p, flip in zip(side, flips))
        original_cost = sum(w * choice for w, choice in zip(weights, b))
        cut_cost = sum(abs(w) for p, w in zip(side, costs) if (w > 0 and p) or (w < 0 and not p))
        cut_cost += hard * sum(side[i] and not side[j] for i, j in arcs)
        cut_values.append(cut_cost + constant)
        if clause_satisfied(b, clauses):
            assert cut_cost + constant == original_cost
            feasible_values.append(original_cost)
        else:
            assert cut_cost >= hard
    assert min(cut_values) == min(feasible_values)


def check_closure(clauses, size):
    all_bits = list(product((False, True), repeat=size))
    feasible = [bits for bits in all_bits if clause_satisfied(bits, clauses)]
    if not feasible:
        return False
    free = [i for i in range(size) if len({bits[i] for bits in feasible}) == 2]
    positions = {v: i for i, v in enumerate(free)}
    remaining = [(positions[i], positions[j], si, sj) for i, j, si, sj in clauses if i in positions and j in positions]
    projected = {tuple(bits[i] for i in free) for bits in feasible}
    for flips in product((False, True), repeat=len(free)):
        polarized = {tuple(p != flip for p, flip in zip(bits, flips)) for bits in projected}
        closed = all(
            tuple(a and b for a, b in zip(x, y)) in polarized
            and tuple(a or b for a, b in zip(x, y)) in polarized
            for x in polarized for y in polarized
        )
        assert closed == orients(flips, remaining)
        if closed:
            check_cut(remaining, flips, tuple(F((-1)**i * (i + 1), i + 2) for i in range(len(free))))
    return True


def check_rounding(bounds, rows, slopes, check_cells):
    size = len(bounds)
    real_vertices = vertices(bounds, rows) if check_cells else ()
    assert all(x.denominator <= 2 for p in real_vertices for x in p)
    integer_feasible = [
        p for p in product(*(range(lo, hi + 1) for lo, hi in bounds))
        if satisfies(p, rows)
    ]
    half_feasible = [
        p for p in product(*(tuple(F(k, 2) for k in range(2 * lo, 2 * hi + 1)) for lo, hi in bounds))
        if satisfies(p, rows)
    ]
    if check_cells:
        choices = [[(k, k + 1) for k in range(lo, hi)] or [(lo, hi)] for lo, hi in bounds]
        exact_vertices = set().union(*(vertices(cell, rows) for cell in product(*choices)))
        assert all(x.denominator <= 2 for p in exact_vertices for x in p)
        assert bool(exact_vertices) == bool(half_feasible)
        assert bool(real_vertices) == bool(half_feasible)
        assert min((cost(p, bounds, slopes) for p in exact_vertices), default=None) == min(
            (cost(p, bounds, slopes) for p in half_feasible), default=None
        )
    if not half_feasible:
        assert not integer_feasible
        return False, 0, 0, 0
    best = min(cost(p, bounds, slopes) for p in half_feasible)
    optima = [p for p in half_feasible if cost(p, bounds, slopes) == best]
    target = min((cost(p, bounds, slopes) for p in integer_feasible), default=None)
    clamped, fractional = 0, 0
    for z in optima:
        left = tuple(map(floor, z))
        right = tuple(k + (k != x) for k, x in zip(left, z))
        active = [i for i, (lo, hi) in enumerate(zip(left, right)) if lo != hi]
        fractional += bool(active)
        tight = [(i, j, si, sj) for i, j, si, sj, rhs in rows if si * z[i] + sj * z[j] == rhs]
        clauses = [(i, j, si, sj) for i, j, si, sj in tight if i in active and j in active]
        local = []
        for bits in product((False, True), repeat=size):
            point = tuple(hi if b else lo for lo, hi, b in zip(left, right, bits))
            assert satisfies(point, rows) == clause_satisfied(bits, clauses)
            if satisfies(point, rows):
                local.append(cost(point, bounds, slopes))
        assert min(local, default=None) == target
        for y in integer_feasible:
            q = tuple(max(lo, min(x, hi)) for lo, hi, x in zip(left, right, y))
            assert satisfies(q, rows)
            assert cost(q, bounds, slopes) <= cost(y, bounds, slopes)
            r = tuple(x - u for x, u in zip(y, q))
            assert all(si * r[i] + sj * r[j] >= 0 for i, j, si, sj in tight)
            clamped += 1
    blocked_components = 0
    if check_cells:
        for point in real_vertices:
            residual = {i for i, x in enumerate(point) if x.denominator == 2}
            tight = [(i, j, si, sj) for i, j, si, sj, rhs in rows if si * point[i] + sj * point[j] == rhs]
            while residual:
                comp = {residual.pop()}
                while True:
                    neighbors = {v for i, j, _, _ in tight if i in comp or j in comp for v in (i, j)}
                    if neighbors <= comp:
                        break
                    comp.update(neighbors)
                assert all(point[i].denominator == 2 for i in comp)
                residual.difference_update(comp)
                pos = {v: i for i, v in enumerate(sorted(comp))}
                clauses = [(pos[i], pos[j], si, sj) for i, j, si, sj in tight if i in comp and j in comp]
                assert not any(orients(flips, clauses) for flips in product((False, True), repeat=len(comp)))
                blocked_components += 1
    return True, clamped, fractional, blocked_components


def random_instance(rng, size, max_width, max_rows):
    bounds = tuple((lo, lo + rng.randint(0, max_width)) for lo in (rng.randint(-2, 1) for _ in range(size)))
    baseline = tuple(F(rng.randint(2 * lo, 2 * hi), 2) for lo, hi in bounds)
    rows = []
    for _ in range(rng.randint(0, max_rows) if size > 1 else 0):
        i, j = sorted(rng.sample(range(size), 2))
        si, sj = rng.choices((-1, 1), k=2)
        rhs = floor(si * baseline[i] + sj * baseline[j]) + rng.choice((-1, 0, 0, 0, 1))
        rows.append((i, j, si, sj, rhs))
    slopes = tuple(sorted(F(rng.randint(-5, 5), rng.randint(1, 4)) for _ in range(hi - lo)) for lo, hi in bounds)
    return bounds, rows, slopes


def check_named_examples():
    pair_bounds = ((0, 1),) * 2
    triangle_bounds = ((0, 1),) * 3
    examples = (
        (pair_bounds, [(0, 1, 1, 1, 1), (0, 1, -1, -1, -1), (0, 1, 1, -1, 0), (0, 1, -1, 1, 0)],
         (0, 0), F(0), None, True, False),
        (triangle_bounds, [(0, 1, 1, 1, 1), (1, 2, 1, 1, 1), (0, 2, 1, 1, 1)],
         (1, 1, 1), F(3, 2), F(2), True, False),
        (triangle_bounds, [(0, 1, 1, -1, 0), (1, 2, 1, 1, 1), (0, 2, -1, -1, -1)],
         (1, 0, 1), F(1), F(1), False, True),
        (triangle_bounds, [(0, 1, 1, 1, 1), (0, 1, 1, -1, 0), (0, 2, 1, 1, 1), (1, 2, 1, 1, 1)],
         (2, 1, 1), F(2), F(3), True, False),
    )
    for bounds, rows, weights, real_cost, integer_cost, extreme, orientable in examples:
        size = len(bounds)
        half = (F(1, 2),) * size
        objective = lambda p: sum(w * x for w, x in zip(weights, p))
        real_vertices = vertices(bounds, rows)
        clauses = [(i, j, si, sj) for i, j, si, sj, _ in rows]
        assert satisfies(half, rows)
        assert objective(half) == min(map(objective, real_vertices)) == real_cost
        assert (half in real_vertices) == extreme
        feasible = [p for p in product((0, 1), repeat=size) if satisfies(p, rows)]
        assert min(map(objective, feasible), default=None) == integer_cost
        assert any(orients(flips, clauses) for flips in product((False, True), repeat=size)) == orientable
        assert check_closure(clauses, size) == bool(feasible)
        check_rounding(bounds, rows, tuple((w,) for w in weights), check_cells=True)
    assert all(bits[0] for bits in feasible)
    assert {(bits[1], bits[2]) for bits in feasible} == {(0, 1), (1, 0), (1, 1)}


def main():
    check_named_examples()
    print("4 named signed examples checked")

    seed = Random(182)
    checks = [0, 0, 0, 0]
    for trial in range(600):
        instance = random_instance(seed, seed.randint(1, 3 if trial < 120 else 4), 2, 7)
        result = check_rounding(*instance, check_cells=trial < 120)
        checks = [a + b for a, b in zip(checks, result)]
    feasible_formulas = 0
    for size in (2, 3):
        atoms = [(i, j, si, sj) for i, j in combinations(range(size), 2) for si, sj in product((-1, 1), repeat=2)]
        formulas = product((False, True), repeat=4) if size == 2 else (seed.choices((False, True), k=len(atoms)) for _ in range(400))
        for included in formulas:
            clauses = [clause for clause, flag in zip(atoms, included) if flag]
            feasible_formulas += check_closure(clauses, size)
    print(f"600 exact rounding instances (120 with independent polyhedral vertex enumeration): {checks[0]} real feasible, {600-checks[0]} real infeasible")
    print(f"{checks[1]} individual clamps, {checks[2]} fractional optimum witnesses, {checks[3]} fractional vertex components checked")
    print(f"416 cut-polarity/closure instances checked ({feasible_formulas} satisfiable)")


if __name__ == "__main__":
    main()


