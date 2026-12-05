def quote(vertices, edges, allowance):
    q = 8 * vertices + 6 * edges
    s = 32 * vertices + 16 * edges
    tight_negative = 10 * vertices + 2 * edges
    assert tight_negative <= s - q
    if allowance < 2 * q + s:
        return 3 * q if 3 * q <= allowance else None
    if 3 * q + s <= allowance:
        return 3 * q + s
    return 3 * q + (s - q)


sizes = [(v, e) for v in range(2, 22) for e in (v - 1, v, v * (v - 1) // 2)]
sizes += [(21, 25), (491, 814), (533, 884), (541, 545)]
cases = 0
for vertices, edges in sizes:
    q = 8 * vertices + 6 * edges
    s = 32 * vertices + 16 * edges
    for allowance in range(3 * q + s + 2):
        actual = quote(vertices, edges, allowance)
        current = (3 * q if allowance < 2 * q + s else 3 * q + s)
        already_accepted = current <= allowance
        if already_accepted:
            assert actual == current
        assert (actual is not None) == (allowance >= 3 * q)
        if actual is not None:
            assert actual <= allowance
        cases += 1
print(f"{cases:,} exact allowance checks over {len(sizes)} graph sizes")
