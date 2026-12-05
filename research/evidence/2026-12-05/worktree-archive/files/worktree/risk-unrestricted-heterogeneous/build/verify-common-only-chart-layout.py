import sys
from fractions import Fraction as F
from itertools import product
from random import Random
from time import perf_counter

if sys.argv[1] == "R":
    from tools.risk_research.overlapping_chart_budgets import minimum_chart_box_profile_counts
    def solve(rows, floors, target, budget):
        return minimum_chart_box_profile_counts(
            rows, floors, [0] * len(rows), [1] * len(rows), target, budget - sum(floors)
        )
else:
    from torch_bsf.sampling import _minimum_overlapping_box_chart_counts
    def solve(rows, floors, target, budget):
        profiles = [tuple((i, F(c)) for i, c in enumerate(row) if c) for row in rows]
        return _minimum_overlapping_box_chart_counts(
            profiles, list(floors), [F(0)] * len(rows), [F(1)] * len(rows),
            target, budget - sum(floors), unrestricted=True,
        )


def risk(rows, counts):
    return max(sum(F(c) / n for c, n in zip(row, counts, strict=True)) for row in rows)


def check_small():
    rng = Random(869)
    for trial in range(150):
        d = rng.randrange(3, 6)
        c0, c1 = rng.randint(1, 3), rng.randint(1, 3)
        rows = [(c0, c1, *([0] * (d - 2)))]
        if trial % 3:
            rows.append((c0 * 2, c1 * 2, *([0] * (d - 2))))
        for j in range(2, d):
            a, b = rng.randint(0, 2), rng.randint(1, 4)
            rows.append(tuple(c0 * a if i == 0 else c1 * a if i == 1 else b if i == j else 0
                              for i in range(d)))
        rng.shuffle(rows)
        floors = tuple(rng.randint(1, 2) for _ in range(d))
        extra = rng.randint(0, 8)
        budget = sum(floors) + extra
        target = F(rng.randint(1, 9), rng.randint(1, 5))
        expected = None
        for offsets in product(range(extra + 1), repeat=d):
            if sum(offsets) > extra:
                continue
            counts = tuple(f + bump for f, bump in zip(floors, offsets, strict=True))
            total = sum(counts)
            if expected is not None and total >= expected:
                continue
            if risk(rows, counts) <= target:
                expected = total
        found = solve(rows, floors, target, budget)
        assert (None if found is None else sum(found)) == expected
        if found:
            assert risk(rows, found) <= target
    print("150 randomized standalone-common layouts passed exact enumeration", flush=True)


def check_large():
    for n in (2, 10, 10**12, 10**30, 10**100):
        rows = [(3, 3, 0, 0, 0), (1, 1, 1, 0, 0), (1, 1, 0, 3, 0), (1, 1, 0, 0, 5)]
        budget = 51 * n // 2
        start = perf_counter()
        result = solve(rows, (1,) * 5, F(1, n), budget)
        assert result is not None and sum(result) == budget
        assert solve(rows, (1,) * 5, F(1, n), budget - 1) is None
        print(f"{len(str(n))}-digit scale, adjacent budgets certified in {perf_counter()-start:.4f}s", flush=True)


check_large()
check_small()
