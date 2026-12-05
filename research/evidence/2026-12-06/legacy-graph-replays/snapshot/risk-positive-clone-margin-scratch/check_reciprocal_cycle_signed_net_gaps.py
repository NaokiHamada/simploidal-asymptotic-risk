from fractions import Fraction as Q

from search_unicyclic_signed_net import budget_regions, fixed_interval


def reciprocal_cycle(centers, radii, cap, scale):
    n = 2 * len(centers)
    margins, free, paid = [], [], []
    caps = {}
    for j, (center, rho) in enumerate(zip(centers, radii)):
        anchor = (2 * cap - rho) * scale
        delta = center - centers[(j + 1) % len(centers)]
        left, right = (2 * cap + Q(delta, 2)) * scale, (2 * cap - Q(delta, 2)) * scale
        margins.extend(((anchor, anchor), (left, right)))
        free.extend((0, min(left, right)))
        paid.extend((anchor, None))
    for j in range(n):
        a, b = j, (j + 1) % n
        caps[a, b] = caps[b, a] = cap * scale
    return margins, caps, free, paid, (0, 1)


def witness_original(instance, centers, radii, cap, scale, t, closed):
    margins, capacities, free, paid, _ = instance
    flow = {}
    n = len(margins)
    for j in range(n):
        a, b = j, (j + 1) % n
        anchor = (a if a % 2 == 0 else b) // 2
        y = t - centers[anchor]
        q = cap - radii[anchor] / 2 if anchor in closed else abs(y) / 2
        flow[a, b] = (q + y / 2) * scale
        flow[b, a] = (q - y / 2) * scale
    assert all(0 <= f <= capacities[edge] for edge, f in flow.items())
    for v, (r, c) in enumerate(margins):
        z = r - sum(f for (a, b), f in flow.items() if a == v)
        assert z == c - sum(f for (a, b), f in flow.items() if b == v)
        limit = paid[v] if v % 2 == 0 and v // 2 not in closed else free[v]
        assert 0 <= z <= limit


def verify_family(centers, radii, cap, scale, expected, budget, imbalance, positive_sum=None):
    centers, radii = tuple(map(Q, centers)), tuple(map(Q, radii))
    instance = reciprocal_cycle(centers, radii, cap, scale)
    margins, capacities, free, paid, chord = instance
    delta = [r - c for r, c in margins]
    assert sum(delta) == 0 and all(delta[i] == 0 for i in range(0, len(delta), 2))
    assert max(map(abs, delta)) <= imbalance
    assert positive_sum is None or sum(max(0, d) for d in delta) == positive_sum
    assert min(min(r, c) for r, c in margins) > 0
    cost, got, _ = next(budget_regions(*instance))
    assert cost == budget
    intervals = [((a - centers[0]) * scale, (b - centers[0]) * scale) for a, b in expected]
    assert got == intervals, (centers, radii, got, expected)
    all_active = [paid[i] if paid[i] is not None else c for i, c in enumerate(free)]
    total_domain = ((max(centers) - cap - centers[0]) * scale,
                    (min(centers) + cap - centers[0]) * scale)
    assert fixed_interval(margins, capacities, all_active, chord) == total_domain
    for left, right in expected:
        for t in (left, (left + right) / 2, right):
            closed = {i for i, (s, radius) in enumerate(zip(centers, radii)) if abs(t - s) <= radius}
            assert len(centers) - len(closed) <= budget
            witness_original(instance, centers, radii, cap, scale, t, closed)
    return 2**len(centers)


def verify_ordered(m, M, eta, scale):
    centers = [2 * i for i in range(1, m + 1, 2)] + [2 * i for i in reversed(range(2, m + 1, 2))]
    expected = [(2 * i - eta, 2 * i + eta) for i in range(1, m + 1)]
    return verify_family(centers, [eta] * m, M, scale, expected, m - 1, 4 * scale)


def verify_unit(m, M, scale):
    N = 2 * m + 1
    centers = [0] * m + [1] * m
    radii = [Q(2 * i - 1, N) for i in range(1, m + 1)] + [1 - Q(2 * i, N) for i in range(1, m + 1)]
    intervals = [(Q(-1, N), Q(1, N))]
    intervals.extend((Q(2 * i, N), Q(2 * i + 1, N)) for i in range(1, m))
    intervals.append((Q(2 * m, N), 1 + Q(1, N)))
    return verify_family(centers, radii, M, scale, intervals, m, scale, scale)


if __name__ == '__main__':
    first = [(m, 3 * m, eta, scale) for m in range(2, 8)
             for eta, scale in [(Q(0), 1), (Q(1, 2), 2), (Q(1, 3), 1)]]
    first.append((5, 2**165 + 17, Q(1, 2), 1))
    modes = sum(verify_ordered(*case) for case in first)
    print(f'{len(first)} bounded-local-imbalance cases, {modes} exact fixed modes; integer, rational, and 166-bit data')
    second = [(m, 2, 1) for m in range(1, 6)] + [(4, 2**160 + 7, 1), (3, 4, 14)]
    modes = sum(verify_unit(*case) for case in second)
    print(f'{len(second)} two-transition cases, {modes} exact fixed modes; total positive imbalance one before scaling')
