from fractions import Fraction as Q
from itertools import product
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "risk-positive-clone-margin-scratch"))
from check_capacity_profiles_full_open import test_shore
from directed_oracle import direct


def private_modes(relief):
    if set(relief) != {0, 1, 2}:
        return relief
    p1, p2 = relief[1], relief[2]
    result = {}
    for yz, iy, iz, yw in product((0, 1), repeat=4):
        if yz + iy + yw == yz + iz == 1:
            result[iy + iz] = p2 * iz + (p1 - p2) * yw
    return result


def matching(hubs, leaves):
    remaining = []
    offsets = []
    for caps, margin, choices in leaves:
        upper = min(margin, sum(caps))
        best = {}
        for cap, cost in choices:
            lower = max(0, margin - cap)
            if lower <= upper:
                best[lower] = min(cost, best.get(lower, cost))
        if not best:
            return None
        filtered = {}
        minimum = None
        for lower in sorted(best):
            if minimum is None or best[lower] < minimum:
                filtered[lower] = minimum = best[lower]
        baseline = max(filtered)
        fixed = filtered[baseline]
        relief = {baseline - b: fee - fixed for b, fee in filtered.items()}
        assert max(relief) <= 2
        remaining.append((baseline, private_modes(relief)))
        offsets.append(fixed)
    caps = [leaf[0] for leaf in leaves]
    upper = [min(leaf[1], sum(leaf[0])) for leaf in leaves]
    if not test_shore(hubs, caps, upper, False):
        return None
    states = {tuple(leaf[0] for leaf in remaining)}
    for j, supply in enumerate(hubs):
        new = set()
        for residual in states:
            allowed = [range(min(vec[j], b) + 1) for vec, b in zip(caps, residual)]
            for use in product(*allowed):
                if sum(use) <= supply:
                    new.add(tuple(b - a for b, a in zip(residual, use)))
        states = new
    possibilities = []
    for residual in states:
        charge = sum(offsets)
        for b, (_, modes) in zip(residual, remaining):
            if b not in modes:
                break
            charge += modes[b]
        else:
            possibilities.append(charge)
    return min(possibilities, default=None)


def brute_original(hubs, leaves):
    h = len(hubs)
    arcs = {}
    for i, (caps, _, _) in enumerate(leaves, h):
        for j, cap in enumerate(caps):
            arcs[i, j] = arcs[j, i] = cap
    optimum = None
    count = 0
    for selected in product(*(leaf[2] for leaf in leaves)):
        data = [(m, m, 0, 0) for m in hubs]
        for (_, margin, _), (cap, _) in zip(leaves, selected):
            data.append((margin, margin, cap, 0))
        count += 1
        if direct(data, arcs, ()):
            cost = sum(fee for _, fee in selected)
            optimum = cost if optimum is None else min(optimum, cost)
    return optimum, count


def main():
    rng = Random(416728)
    count = 450
    modes = feasible = all_three = 0
    for i in range(count):
        h, n = rng.randrange(1, 5), rng.randrange(1, 5)
        hubs = tuple(rng.randrange(1, 2 * n + 1) for _ in range(h))
        leaves = []
        for k in range(n):
            caps = tuple(rng.randrange(4) for _ in range(h))
            margin = rng.randrange(1, 9)
            lower_cap = rng.randrange(max(1, margin))
            fees = [Q(rng.randrange(1, 12), rng.randrange(1, 6)) for _ in range(2)]
            fees.insert(0, Q(rng.randrange(0, 3), 2))
            options = [(lower_cap + pos, fee) for pos, fee in enumerate(fees) if rng.randrange(6)]
            if not options:
                options.append((lower_cap, fees[0]))
            if rng.randrange(5) == 0:
                options.append((lower_cap, fees[0] + 3))
            leaves.append((caps, margin, options))
        actual, tried = brute_original(hubs, leaves)
        assert actual == matching(hubs, leaves), (hubs, leaves, actual)
        feasible += actual is not None
        modes += tried
    for fee1, fee2 in ((Q(2, 3), Q(3, 4)), (Q(2, 3), Q(5, 3)), (Q(2, 3), Q(4, 3))):
        hard = [((5,), 5, [(0, 0), (1, fee1), (2, fee2)])]
        for wanted, cost in ((3, fee2), (4, fee1), (5, 0)):
            assert matching((wanted,), hard) == brute_original((wanted,), hard)[0] == cost
            all_three += 1
    print(f"{count} geometries, {modes} exact original mode combinations; {feasible} feasible and {all_three} explicit positive-tier checks")


if __name__ == "__main__":
    main()

