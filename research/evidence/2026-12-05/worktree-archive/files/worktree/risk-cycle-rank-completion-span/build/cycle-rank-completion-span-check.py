"""Exact tests for binary span inference with a small incidence boundary."""

from collections import deque
from itertools import combinations
from random import Random


def bits(mask):
    while mask:
        bit = mask & -mask
        mask ^= bit
        yield bit.bit_length() - 1


def ordinary(S, rows):
    while True:
        extra = 0
        for row in rows:
            unk = row & ~S
            if unk.bit_count() == 1:
                extra |= unk
        if not extra:
            return S
        S |= extra


def boundary_columns(n, rows, rng=None):
    incidences = [(i, j) for j, T in enumerate(rows, n) for i in bits(T)]
    if rng is not None:
        rng.shuffle(incidences)
    roots = list(range(n + len(rows)))

    def find(v):
        while roots[v] != v:
            roots[v] = roots[roots[v]]
            v = roots[v]
        return v

    boundary, k = set(), 0
    for i, j in incidences:
        a, b = find(i), find(j)
        if a == b:
            boundary.add(i)
            k += 1
        else:
            roots[a] = b
    return sorted(boundary), k


def kernel_closure(n, rows, init, rng=None, specified_boundary=None):
    known = ordinary(init, rows)
    trows = [row & ~known for row in rows if row & ~known]
    boundary, cycles = boundary_columns(n, trows, rng)
    if specified_boundary is not None:
        boundary = specified_boundary
    assert len(boundary) <= cycles
    forms = {i: 1 << j for j, i in enumerate(boundary)}
    remaining, rhs, column_rows = [], [], [set() for _ in range(n)]
    equations = []
    queue = deque()
    for j, T in enumerate(trows):
        unknown, form = T, 0
        for i in bits(T):
            if i in forms:
                unknown ^= 1 << i
                form ^= forms[i]
            else:
                column_rows[i].add(j)
        remaining.append(unknown)
        rhs.append(form)
        if unknown.bit_count() <= 1:
            queue.append(j)
    while queue:
        j = queue.popleft()
        mask, form = remaining[j], rhs[j]
        if mask == 0:
            equations.append(form)
            continue
        assert mask.bit_count() == 1
        i = mask.bit_length() - 1
        forms[i] = form
        for k in column_rows[i]:
            remaining[k] ^= mask
            rhs[k] ^= form
            if k != j and remaining[k].bit_count() == 1:
                queue.append(k)
        column_rows[i].clear()
    basis = {}

    def reduce(mask):
        while mask and mask.bit_length() in basis:
            mask ^= basis[mask.bit_length()]
        return mask

    for e in equations:
        reduced = reduce(e)
        if reduced:
            basis[reduced.bit_length()] = reduced
    for i, form in forms.items():
        if reduce(form) == 0:
            known |= 1 << i
    return known, cycles, len(boundary), len(equations)


def exhaustive_kernel(n, rows, init):
    varying = 0
    solutions = []
    for x in range(1 << n):
        if not (x & init) and all((x & T).bit_count() % 2 == 0 for T in rows):
            varying |= x
            solutions.append(x)
    return ((1 << n) - 1) ^ varying, solutions


def test():
    cases = cyclic = 0
    for n in range(1, 5):
        possible = range(1, 1 << n)
        for m in range(n + 1):
            for rows in combinations(possible, m):
                for S in range(1 << n):
                    ans, k, _, _ = kernel_closure(n, rows, S)
                    assert ans == exhaustive_kernel(n, rows, S)[0]
                    cyclic += k > 0
                    cases += 1
    print(f"Exhaustive small systems: {cases} initial sets, {cyclic} cyclic residuals")
    rng = Random(203)
    checks = repeats = 0
    for _ in range(1800):
        n = rng.randint(2, 9)
        rows = tuple(rng.randrange(1, 1 << n) for _ in range(rng.randint(0, 12)))
        S = rng.randrange(1 << n)
        exact, _ = exhaustive_kernel(n, rows, S)
        for _ in range(2):
            actual, k, b, _ = kernel_closure(n, rows, S, rng)
            assert actual == exact and b <= k
            repeats += b < k
            checks += 1
    print(f"Random systems: {checks} spanning choices, {repeats} repeated endpoints compressed")
    rows = (3, 7, 12, 9)
    assert kernel_closure(4, rows, 0, specified_boundary=[0, 2]) == (15, 2, 2, 2)
    assert ordinary(0, rows) == 0
    print("Four-variable worked example with two boundary equations verified")


if __name__ == "__main__":
    test()

