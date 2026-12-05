"""Exact comparisons of local mirror tests with the private equality double."""

from itertools import product
from random import Random


def matching(left, right, edges):
    nbr = {u: tuple(v for v in right if (u, v) in edges) for u in left}
    reverse = {}

    def find(u, visited):
        for v in nbr[u]:
            if v in visited:
                continue
            visited.add(v)
            if v not in reverse or find(reverse[v], visited):
                reverse[v] = u
                return True
        return False

    for u in left:
        find(u, set())
    return {u: v for v, u in reverse.items()}


def direct(p, q, root, J, links):
    J = J | {(v, u) for u, v in J}
    active = (*p, *q)
    internal = len(matching(active, active, J)) == len(active)
    augmented = J | {(root, u) for u in links} | {(u, root) for u in links}
    active += (root,)
    with_root = len(matching(active, active, augmented)) == len(active)
    return internal, with_root


def mirror(p, q, root, J, links):
    if len(p) < len(q):
        return mirror(q, p, root, {(v, u) for u, v in J}, links)
    if len(p) > len(q) + 1:
        return False, False
    if len(p) > len(q):
        E = J | {(u, root) for u in p if u in links}
        return False, len(matching(p, (*q, root), E)) == len(p)

    fixed = matching(p, q, J)
    if len(fixed) != len(p):
        return False, False
    reverse = {v: u for u, v in fixed.items()}
    reached = set()
    next_right = [v for v in q if v in links]
    while next_right:
        r = next_right.pop()
        if r in reached:
            continue
        reached.add(r)
        left = reverse[r]
        if left in links:
            return True, True
        next_right.extend(v for v in q if v != r and (left, v) in J)
    return True, False


def subsets(values):
    for mask in range(1 << len(values)):
        yield {v for i, v in enumerate(values) if mask & (1 << i)}


def exhaustive():
    cases = 0
    results = {(i, a): 0 for i, a in product((False, True), repeat=2)}
    for r, s in product(range(4), repeat=2):
        p, q = tuple(range(r)), tuple(range(r, r + s))
        root = r + s
        for J in subsets(tuple(product(p, q))):
            for links in subsets((*p, *q)):
                large = direct(p, q, root, J, links)
                assert large == mirror(p, q, root, J, links)
                results[large] += 1
                cases += 1
    print(f"{cases} exhaustive local equality graphs (internal, augmented): {results}")


def rand():
    rng = Random(206)
    for _ in range(2300):
        r, s = rng.randrange(7), rng.randrange(7)
        p, q = tuple(range(r)), tuple(range(r, r + s))
        root = r + s
        J = {e for e in product(p, q) if rng.randrange(3)}
        links = {i for i in (*p, *q) if rng.randrange(3) == 0}
        expected = direct(p, q, root, J, links)
        assert expected == mirror(p, q, root, J, links)
    print("2,300 additional disconnected and larger random examples")


if __name__ == "__main__":
    exhaustive()
    rand()
    assert mirror((0, 2), (1, 3), 4, {(0, 1), (2, 3)}, {0, 1}) == (True, True)
    assert mirror((0, 2), (1, 3), 4, {(0, 1), (2, 3)}, {0, 3}) == (True, False)
    print("Both disconnected worked examples checked")

