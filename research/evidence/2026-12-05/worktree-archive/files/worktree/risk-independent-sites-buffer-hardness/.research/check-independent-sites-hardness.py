from itertools import combinations, product
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "risk-positive-clone-margin-scratch"))
from directed_oracle import direct, sets


def model(q, triples):
    resources = 2 * q
    base = 3 * resources
    large = 2 * len(triples) + 3
    data = [(large, large, large, 0)] * base
    data.extend((2, 2, 0, 2) for _ in triples)
    arcs = {}
    for j in range(resources):
        entry = 3 * j
        arcs[entry, entry + 1] = arcs[entry + 1, entry + 2] = 1
    for index, (x, y, z) in enumerate(triples, base):
        arcs[3 * x + 2, index] = arcs[3 * (q + y) + 2, index] = 1
        arcs[index, 3 * z] = arcs[index, 3 * (q + y)] = 1
    assert all((j, i) not in arcs for i, j in arcs)
    shore = {3*j + 1 for j in range(resources)} | set(range(base, len(data)))
    assert all((i in shore) != (j in shore) for i, j in arcs)
    for v in range(base):
        assert sum(c for e, c in arcs.items() if v in e) <= 2 * large
    return base, data, arcs


def test_case(q, triples):
    base, data, arcs = model(q, triples)
    paid = frozenset(range(base, base + len(triples)))
    assert direct(data, arcs, paid)
    tried = 1
    for k in range(q, len(triples) + 1):
        for closed in combinations(range(len(triples)), k):
            perfect = k == q and all(
                len({triples[i][shore] for i in closed}) == q for shore in range(3)
            )
            activated = paid - {base + i for i in closed}
            assert direct(data, arcs, activated) == perfect, (q, triples, closed)
            tried += 1
    return tried


def main():
    rng = Random(732)
    choices_two = tuple(product(range(2), repeat=3))
    choices_three = tuple(product(range(3), repeat=3))
    families = list((2, family) for family in sets(choices_two) if len(family) >= 2)
    families.extend((3, rng.sample(choices_three, size)) for size in [4, 5, 6, 7] * 16)
    tested = sum(test_case(q, tris) for q, tris in families)
    print(f"{len(families)} 3-D matching families, {tested} exact original opening modes")


if __name__ == "__main__":
    main()

