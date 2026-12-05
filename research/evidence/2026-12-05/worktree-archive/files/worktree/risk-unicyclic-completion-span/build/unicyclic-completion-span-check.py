"""Exhaustive binary tests for unicyclic completion."""

from collections import deque
from itertools import combinations
from random import Random


def usual(S, checks):
    while True:
        extra = 0
        for T in checks:
            unknown = T & ~S
            if unknown.bit_count() == 1:
                extra |= unknown
        if not extra:
            return S
        S |= extra


def row_span(checks):
    values = {0}
    for T in checks:
        values |= {x ^ T for x in values}
    return values


def span_closure(n, S, checks):
    restricted = row_span(T & ~S for T in checks)
    return S | sum(1 << i for i in range(n) if not S & (1 << i) and 1 << i in restricted)


def component_checks(n, checks):
    adj = [set() for _ in range(n + len(checks))]
    for k, row in enumerate(checks, n):
        for i in range(n):
            if row & (1 << i):
                adj[k].add(i)
                adj[i].add(k)
    remaining = {i for i, row in enumerate(adj) if row}
    while remaining:
        start = remaining.pop()
        comp = {start}
        todo = [start]
        while todo:
            i = todo.pop()
            new = adj[i] - comp
            comp.update(new)
            remaining.difference_update(new)
            todo.extend(new)
        rank = sum(len(adj[i]) for i in comp) // 2 - len(comp) + 1
        support = [checks[i - n] for i in comp if i >= n]
        if rank != 1:
            yield rank, support, []
            continue
        current = set(comp)
        degrees = {i: len(adj[i]) for i in comp}
        leaves = deque(i for i in comp if degrees[i] == 1)
        while leaves:
            i = leaves.popleft()
            current.remove(i)
            for j in adj[i] & current:
                degrees[j] -= 1
                if degrees[j] == 1:
                    leaves.append(j)
        off_cycle = [j for i in current if i >= n for j in adj[i] - current]
        yield rank, support, off_cycle


def review(n, initial, rows):
    start = usual(initial, rows)
    restricted = [T & ~start for T in rows if T & ~start]
    add, all_at_most_one, count = 0, True, 0
    for rank, support, off_cycle in component_checks(n, restricted):
        if rank == 0:
            assert not any(value.bit_count() == 1 for value in row_span(support))
        elif rank == 1:
            actual = {x for x in row_span(support) if x.bit_count() == 1}
            assert bool(actual) == (len(off_cycle) == 1)
            if len(off_cycle) == 1:
                picked = 1 << off_cycle[0]
                add |= picked
                assert picked in actual
            count += 1
        else:
            all_at_most_one = False
    if all_at_most_one:
        actual = usual(start | add, rows)
        assert actual == span_closure(n, initial, rows)
        return 1, count
    return 0, count


def main():
    tested = unicycles = 0
    for n in range(1, 6):
        families = [a for a in range(1 << n) if a.bit_count() >= 2]
        for k in range(n + 1):
            for rows in combinations(families, k):
                x, y = review(n, 0, rows)
                tested += x
                unicycles += y
    print(f"Enumerated residual 1–5-column families: {tested} pseudoforests, {unicycles} unicyclic components")
    rng = Random(202)
    totals = [0, 0]
    for _ in range(3600):
        n = rng.randint(2, 8)
        rows = [rng.randrange(1, 1 << n) for _ in range(rng.randint(1, 8))]
        result = review(n, rng.randrange(1 << n), rows)
        totals = [a + b for a, b in zip(totals, result)]
    print(f"3,600 initial-set cases: {totals[0]} residual pseudoforests, {totals[1]} unicyclic components")
    assert usual(0, [3, 7]) == 0 and span_closure(3, 0, [3, 7]) == 4
    assert review(3, 0, [3, 7]) == (1, 1)
    # A second column is already in the span but follows by ordinary
    # completion after inferring the designated branch neighbor.
    assert usual(0, [3, 7, 12]) == 0 and span_closure(4, 0, [3, 7, 12]) == 12
    assert review(4, 0, [3, 7, 12]) == (1, 1)


if __name__ == "__main__":
    main()

