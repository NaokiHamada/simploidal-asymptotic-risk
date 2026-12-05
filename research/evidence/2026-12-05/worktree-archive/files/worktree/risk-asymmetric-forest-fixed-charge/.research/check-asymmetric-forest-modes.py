from fractions import Fraction as Q
from pathlib import Path
from random import Random
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "risk-positive-clone-margin-scratch"))
from directed_oracle import direct, sets


def symmetric(data, arcs, tree, chord=None, guessed=0):
    n = len(data)
    delta = [r - c for r, c, _, _ in data]
    y = {}
    if chord is not None:
        u, v = chord
        delta[u] -= guessed
        delta[v] += guessed
        y[u, v] = guessed
    links = [[] for _ in data]
    for u, v in tree:
        links[u].append(v)
        links[v].append(u)
    seen = set()

    def traverse(u, parent):
        seen.add(u)
        total = delta[u]
        for v in links[u]:
            if v != parent:
                known = traverse(v, u)
                y[v, u] = known
                total += known
        return total

    for v in range(n):
        if v not in seen and traverse(v, -1):
            return None

    row = [r for r, _, _, _ in data]
    col = [c for _, c, _, _ in data]
    caps = {}
    for (u, v), net in y.items():
        forward, reverse = max(0, net), max(0, -net)
        edge1 = arcs.get((u, v), 0) - forward
        edge2 = arcs.get((v, u), 0) - reverse
        if min(edge1, edge2) < 0:
            return None
        caps[u, v] = caps[v, u] = min(edge1, edge2)
        row[u] -= forward
        col[v] -= forward
        row[v] -= reverse
        col[u] -= reverse
    if min(row) < 0 or row != col:
        return None
    new = []
    for m, (_, _, free, paid) in zip(row, data):
        new_free = min(m, free)
        new.append((m, m, new_free, min(m, free + paid) - new_free))
    return new, caps


def main():
    rng = Random(737577)
    forest_modes = cyclic_modes = accepted = 0
    for case in range(450):
        n = rng.randrange(3, 7)
        cyc = case >= 300
        tree = [(v, rng.randrange(v)) for v in range(1, n) if cyc or rng.randrange(4)]
        all_pairs = [(v, u) for v in range(n) for u in range(v) if (v, u) not in tree]
        chord = rng.choice(all_pairs) if cyc else None
        vertices = tree if chord is None else [*tree, chord]
        scale = 1 if cyc or case % 2 else 3
        arcs = {}
        for u, v in vertices:
            a, b = rng.randrange(4), rng.randrange(4)
            if a == b == 0:
                a = 1
            arcs[u, v], arcs[v, u] = Q(a, scale), Q(b, scale)
        r = [0] * n
        c = [0] * n
        for (u, v), cap in arcs.items():
            flow = Q(rng.randrange(0, int(cap * scale) + 1), scale)
            r[u] += flow
            c[v] += flow
        data = []
        for i in range(n):
            diag = Q(rng.randrange(0, 3), scale)
            free = Q(rng.randrange(0, 3), scale)
            paid = Q(rng.randrange(0, 3), scale)
            data.append((r[i] + diag, c[i] + diag, free, paid))
        if case % 7 == 0:
            got = data[0]
            data[0] = (got[0], got[1] + 1, got[2], got[3])
        variants = []
        if cyc:
            u, v = chord
            for guess in range(-int(arcs[v,u]), int(arcs[u,v]) + 1):
                variants.append(symmetric(data, arcs, tree, chord, guess))
        else:
            variants.append(symmetric(data, arcs, tree))
        for opened in sets(range(n)):
            expected = direct(data, arcs, opened)
            actual = any(direct(*pair, opened) for pair in variants if pair is not None)
            assert actual == expected, (case, data, arcs, opened)
            accepted += expected
            forest_modes += not cyc
            cyclic_modes += cyc
    print(f"300 forests and 150 unicyclic instances, {forest_modes} forest modes, {cyclic_modes} cycle modes, {accepted} feasible")


if __name__ == "__main__":
    main()

