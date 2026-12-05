from fractions import Fraction as Q

from search_unicyclic_signed_net import budget_regions, fixed_interval


def cycle_instance(margin, caps, free, paid):
    n = len(margin)
    directed = {}
    for u, (a, b) in enumerate(caps):
        v = (u + 1) % n
        directed[u, v], directed[v, u] = a, b
    return [(r, r) for r in margin], directed, free, paid, (0, 1)


def validate_witness(instance, t, means, mode):
    margins, caps, free, paid, chord = instance
    n = len(margins)
    flow = {}
    for u, q in enumerate(means):
        v = (u + 1) % n
        flow[u, v] = q + Q(t, 2)
        flow[v, u] = q - Q(t, 2)
        assert 0 <= flow[u, v] <= caps[u, v]
        assert 0 <= flow[v, u] <= caps[v, u]
    for u in range(n):
        outgoing = sum(x for (a, b), x in flow.items() if a == u)
        incoming = sum(x for (a, b), x in flow.items() if b == u)
        r, s = margins[u]
        diag = r - outgoing
        limit = paid[u] if u in mode else free[u]
        assert diag == s - incoming and 0 <= diag <= limit


def verify_small():
    regular = cycle_instance([3, 2, 3, 2], [(2, 1), (1, 2), (1, 2), (2, 1)],
                             [0] * 4, [3, None, 3, None])
    k, parts, slices = next(budget_regions(*regular))
    assert k == 1 and parts == [(-1, -1), (1, 1)]
    validate_witness(regular, 1, (Q(3, 2), Q(1, 2), Q(1, 2), Q(3, 2)), {2})
    validate_witness(regular, -1, (Q(1, 2), Q(3, 2), Q(3, 2), Q(1, 2)), {0})

    wide = cycle_instance([7, 5, 7, 5], [(6, 3), (3, 6), (3, 6), (6, 3)],
                          [0] * 4, [7, None, 7, None])
    k, parts, slices = next(budget_regions(*wide))
    assert k == 1 and parts == [(-3, -1), (1, 3)]
    for t in (1, 2, 3):
        validate_witness(wide, t, (Q(7, 2), Q(3, 2), Q(3, 2), Q(7, 2)), {2})
        validate_witness(wide, -t, (Q(3, 2), Q(7, 2), Q(7, 2), Q(3, 2)), {0})


def verify_family(m, M, eta, scale):
    n = 2 * m
    r = (2 * M - eta) * scale
    anchor_of_edge = [(u if u % 2 == 0 else (u + 1) % n) // 2 + 1 for u in range(n)]
    caps = [((M + i) * scale, (M - i) * scale) for i in anchor_of_edge]
    free = [0 if u % 2 == 0 else r for u in range(n)]
    paid = [r if u % 2 == 0 else None for u in range(n)]
    inst = cycle_instance([r] * n, caps, free, paid)
    k, parts, slices = next(budget_regions(*inst))
    expected = [((2 * i - eta) * scale, (2 * i + eta) * scale) for i in range(1, m + 1)]
    assert k == m - 1 and parts == expected
    assert len(slices) == m
    all_open = [r] * n
    assert fixed_interval(inst[0], inst[1], all_open, inst[4]) == (-(M - m) * scale, (M + 1) * scale)
    for i, (lo, hi) in enumerate(expected, 1):
        mode = set(range(0, n, 2)) - {2 * (i - 1)}
        for t in (lo, (lo + hi) / 2, hi):
            means = [r / 2 if a == i else t / 2 for a in anchor_of_edge]
            validate_witness(inst, t, means, mode)
    return 2**m


if __name__ == '__main__':
    verify_small()
    configurations = [(m, 3 * m, slack, scale) for m in range(2, 8)
                      for slack, scale in [(0, Q(1)), (Q(1, 2), Q(2)), (Q(1, 3), Q(7, 11))]]
    configurations.append((5, 2**162 + 17, Q(1, 2), Q(1)))
    modes = sum(verify_family(*family) for family in configurations)
    print(f'two four-cycle examples; {len(configurations)} families with up to seven components, '
          f'{modes} fixed modes using exact clone extrema; singleton, nondegenerate, rational and 163-bit cases')
