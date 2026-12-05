from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "risk-positive-clone-margin-scratch"))
from directed_oracle import direct


def merge(left, right, cap):
    intervals = [None] * (cap + 1)
    for amount in range(cap + 1):
        values = [
            (left[a][0] + right[amount - a][0], left[a][1] + right[amount - a][1])
            for a in range(amount + 1) if left[a] is not None and right[amount - a] is not None
        ]
        if values:
            intervals[amount] = min(l for l, _ in values), max(r for _, r in values)
    return intervals


def table(v, parent_cap, children, margins, modes, cap):
    child = [(0, 0)] * (cap + 1)
    for w, edge in children[v]:
        child = merge(child, table(w, edge, children, margins, modes, cap), cap)
    result = [None] * (cap + 1)
    for amount in range(cap + 1):
        intervals = []
        for diagonal, fee in modes[v]:
            if fee > amount or child[amount - fee] is None:
                continue
            a, b = child[amount - fee]
            lo = max(0, margins[v] - diagonal - b)
            hi = min(parent_cap, margins[v] - a)
            if lo <= hi:
                intervals.append((lo, hi))
        if intervals:
            for a, b in intervals:
                for c, d in intervals:
                    assert max(a, c) <= min(b, d)
            result[amount] = min(l for l, _ in intervals), max(r for _, r in intervals)
    return result


def brute(margins, arcs, modes, parent_load):
    n = len(margins)
    record = None
    extra = {**arcs, (n, 0): parent_load, (0, n): parent_load}
    for choices in product(*modes):
        data = [(r, r, c, 0) for r, (c, _) in zip(margins, choices)]
        data.append((parent_load, parent_load, 0, 0))
        if direct(data, extra, ()):
            fee = sum(p for _, p in choices)
            record = fee if record is None else min(fee, record)
    return record


def verify():
    rng = Random(29317)
    samples = 260
    modes = probes = checks = positive = 0
    for i in range(samples):
        n = rng.randrange(2, 6)
        denominator = rng.choice((1, 2, 3))
        parents = [rng.randrange(v) for v in range(1, n)]
        children = [[] for _ in range(n)]
        arcs = {}
        data = [[] for _ in range(n)]
        margins = []
        parent_cap = Q(rng.randrange(1, 9), denominator)
        for v, u in enumerate(parents, 1):
            edge = Q(rng.randrange(1, 6), denominator)
            arcs[u, v] = arcs[v, u] = edge
            children[u].append((v, edge))
        for v in range(n):
            margins.append(Q(rng.randrange(0, 7), denominator))
            for _ in range(rng.randrange(2, 5)):
                data[v].append((Q(rng.randrange(0, 8), denominator), rng.randrange(0, 7)))
        budget = 6 * n
        declared = table(0, parent_cap, children, margins, data, budget)
        evaluated = {Q(j, denominator * 2) for j in range(int(2 * denominator * parent_cap) + 1)}
        evaluated.update(v for interval in declared if interval for v in interval)
        number_modes = 1
        for levels in data:
            number_modes *= len(levels)
        for q in evaluated:
            optimum = brute(margins, arcs, data, q)
            probes += 1
            modes += number_modes
            positive += optimum is not None and optimum > 0
            for b, feasible in enumerate(declared):
                predicted = feasible is not None and feasible[0] <= q <= feasible[1]
                assert predicted == (optimum is not None and optimum <= b), (i, q, b, optimum, feasible)
                checks += 1
    print(f"{samples} rational trees, {probes} parent-load probes, {modes} original exact level flows, {checks} budgets, {positive} positive optima")


if __name__ == "__main__":
    verify()

