from itertools import combinations


def verify_endpoints():
    intervals = singleton_pairs = 0
    for b in range(3, 27):
        scores = [t * (b + 1 - t) for t in range(b + 1)]
        for left in range(1, b - 1):
            for right in range(left + 2, b + 1):
                outer_min = min(scores[left], scores[right])
                outer_max = max(scores[left], scores[right])
                inward_min = min(scores[left + 1:right])
                for missing in range(outer_min, max(scores) + 2):
                    expected = outer_max <= missing < inward_min
                    actual = scores[left] == scores[right] and scores[left + 1] > missing
                    assert actual == expected, (b, left, right, missing)
                    intervals += 1
                    singleton_pairs += actual
    return intervals, singleton_pairs


def verify_degrees():
    supports = certificates = 0
    for a, b in [(2, 3), (3, 3), (3, 4), (4, 3)]:
        for mask in range(1 << (a * b)):
            edges = {(u, v) for u in range(a) for v in range(b) if mask >> (u * b + v) & 1}
            left = [sum((u, v) in edges for v in range(b)) for u in range(a)]
            right = [sum((u, v) in edges for u in range(a)) for v in range(b)]
            for size in range(1, min(a, b) + 1):
                deficient = any(
                    len({v for u, v in edges if u in shore}) < size
                    for shore in combinations(range(a), size)
                )
                missing = a * b - len(edges)
                ruled_out = (
                    sum(d <= size - 1 for d in left) < size
                    or sum(d <= a - size for d in right) < b + 1 - size
                )
                if ruled_out:
                    assert not deficient, (a, b, mask, size)
                    certificates += 1
                if deficient:
                    assert missing >= size * (b + 1 - size)
            supports += 1
    return supports, certificates


def verify_interior_counterexample():
    edges = {(u, v) for u in range(5) for v in range(5) if max(u, v) >= 3}
    assert all(any(u == a for a, _ in edges) for u in range(5))
    assert all(any(v == b for _, b in edges) for v in range(5))
    assert len({v for u, v in edges if u < 3}) == 2
    missing = 25 - len(edges)
    assert missing == 3 * (6 - 3)


if __name__ == '__main__':
    print('integer instances / exact singleton pairs:', *verify_endpoints())
    print('crossing supports / valid degree exclusions:', *verify_degrees())
    verify_interior_counterexample()
    print('The 5-by-5 interior Hall obstruction passes the edge-count filter.')
