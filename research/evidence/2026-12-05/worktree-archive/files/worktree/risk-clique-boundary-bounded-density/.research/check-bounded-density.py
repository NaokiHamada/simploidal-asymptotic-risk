from collections import Counter

spokes = Counter()
upper = Counter()
ports = []
for i in range(17):
    left, right = i, 17 + i
    ports.append((left, right, left, right))
    if i == 0:
        ports.append((0, 0, 0))
    elif i == 1:
        ports.append((18, 18, 18))
    elif i in (2, 4, 6, 8):
        ports.append((left, left + 1, left))
    else:
        ports.append((left, right, left))
for piece in ports:
    distinct = set(piece)
    spokes.update(piece)
    for port in distinct:
        upper[port] += len(piece) - (len(distinct) == 2)

forced = {0, 18}
covered_shore = set(range(17))
selected = covered_shore | forced
for degree in (14,):
    edges = {(u, 17 + ((u + j) % 17)) for u in covered_shore for j in range(1, degree + 1)}
    omissions={(2,21),(1,28),(3,28),(4,28),(5,28)}
    assert omissions <= edges
    edges -= omissions
    surviving = {(u, v) for u, v in edges if u not in forced and v not in forced}
    assert all((i, 17 + ((i + 1) % 17)) in edges for i in covered_shore)
    assert len({(i, 17 + ((i + 1) % 17)) for i in covered_shore - forced} & surviving) == 16
    assert all(port in selected for port, in (tuple(set(piece)) for piece in ports if len(set(piece)) == 1))
    assert all(set(piece) & selected for piece in ports)
    crossing=Counter(v for edge in edges for v in edge)
    mins = tuple(min(crossing[v] + spokes[v] - upper[v] - 2 for v in shore - forced) for shore in (covered_shore, set(range(17,34))))
    private_baseline = sum(len(piece)-1 for piece in ports)
    total = 8 * 153 + 153 + len(selected) + private_baseline
    print(f'degree={degree} crossing_minimum_bounds={mins} private_baseline={private_baseline} rows={total} cap={4 * (len(edges) + 272)}')
    assert mins == (9,6)
    assert len(surviving) == 16*16 - 35 - 15
    assert (len(edges)+272)*4 == 2020
    first,last=mins[0]+1,16-mins[1]
    assert first==last==10 and first*(17-first)==70
    assert total == 1480

