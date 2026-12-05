from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "risk-positive-clone-margin-scratch"))
from directed_oracle import direct


def partial(data, arcs, target, opened):
    total = sum(r for r, *_ in data)
    dummy = len(data)
    padding = total - target
    extended = [*data, (padding, padding, 0, 0)]
    new_arcs = dict(arcs)
    for i, (row, col, _, _) in enumerate(data):
        new_arcs[i, dummy] = row
        new_arcs[dummy, i] = col
    return direct(extended, new_arcs, opened)


def run():
    u, v, a, b, f, g = range(6)
    arcs = {}
    for i, j in ((u, a), (u, f), (v, f), (v, b)):
        arcs[i, j] = arcs[j, i] = 1
    leaves = [(1, 1, 0, 1), (1, 1, 0, 1), (1, 1, 1, 0)]
    unpadded = [(1, 0, 0, 0), (0, 1, 0, 0), *leaves]
    equal = [(1, 1, 0, 0)] * 2 + leaves + [(1, 1, 0, 0)]
    cases = [(unpadded, arcs), (equal, {**arcs, (v, g): 1, (g, u): 1})]
    for size in (1, 2, 8, 100, 2**45):
        reciprocal = [(size + 1, size, 0, 0), (size, size + 1, 0, 0), *leaves]
        reciprocal.extend([(size, size, 0, 0)] * 2)
        augmented = {**arcs, (u, g): size, (g, u): size, (v, g+1): size, (g+1, v): size}
        cases.append((reciprocal, augmented))
    for data, caps in cases:
        total = sum(r for r, *_ in data)
        assert [direct(data, caps, opened) for opened in ((), (a,), (b,), (a, b))] == [False, False, False, True]
        assert all(partial(data, caps, total - 1, opened) for opened in ((), (a,), (b,), (a, b)))
    print(f"{len(cases)} exact geometries, {len(cases)*4} opening modes and pinned one-unit deficits")


if __name__ == "__main__":
    run()

