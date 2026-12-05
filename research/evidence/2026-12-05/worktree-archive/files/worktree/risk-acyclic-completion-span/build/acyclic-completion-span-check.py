"""Exact closure/linear-span comparisons on explicit incidence forests."""

from random import Random


def completion(seed, checks):
    known = set(seed)
    while True:
        more = {next(iter(T - known)) for T in checks if len(T - known) == 1}
        if not more:
            return known
        known.update(more)


def pivot_reduce(vector, basis, p):
    row = list(vector)
    for i in range(len(row)):
        if i in basis and row[i]:
            q = row[i]
            row = [(a - q * b) % p for a, b in zip(row, basis[i])]
    return row


def add_row(vector, basis, p):
    combined = pivot_reduce(vector, basis, p)
    pivot = next((k for k, x in enumerate(combined) if x), None)
    if pivot is not None:
        inv = pow(combined[pivot], -1, p)
        basis[pivot] = [(a * inv) % p for a in combined]


def quotient_closure(base, n, checks, p, rng):
    initial = {}
    for T in checks:
        add_row([rng.randrange(1, p) if i in T else 0 for i in range(n)], initial, p)
    units = [tuple(int(i == j) for j in range(n)) for i in range(n)]
    result = dict(initial)
    for i in base:
        add_row(units[i], result, p)
    return {i for i in range(n) if not any(pivot_reduce(units[i], result, p))}


def forest(rng, n):
    groups = [{i} for i in range(n)]
    checks = []
    for _ in range(2 * n + 2):
        arity = rng.randint(1, min(n, 4))
        T = frozenset(rng.sample(range(n), arity))
        active = [part for part in groups if part & T]
        if T in checks or len(active) != arity:
            continue
        groups = [part for part in groups if not part & T] + [set().union(*active)]
        checks.append(T)
    return checks


def all_subsets(n):
    for b in range(1 << n):
        yield {i for i in range(n) if b & (1 << i)}


def named():
    checks = [{0, 2, 3}, {1, 2, 4}, {3, 4, 5}]
    seed = {0, 1}
    assert completion(seed, checks) == seed
    assert 5 in quotient_closure(seed, 6, checks, 2, Random(1))
    assert completion(seed | {2}, checks) == set(range(6))
    assert completion(seed | {5}, checks) == seed | {5}
    for p in (2, 3, 5):
        # Starting with u removes the only cycle even though the
        # original incidence graph is cyclic.
        assert completion({2}, checks) == quotient_closure({2}, 6, checks, p, Random(1))
    print("Cyclic exchange, span mismatch, and residual-forest cases verified")


if __name__ == "__main__":
    rng = Random(201)
    sets = 0
    for _ in range(160):
        n = rng.randint(1, 8)
        checks = forest(rng, n)
        for S in all_subsets(n):
            answer = completion(S, checks)
            for prime in (2, 3, 5):
                assert quotient_closure(S, n, checks, prime, rng) == answer
            sets += 1
    print(f"160 forests; {sets} initial sets and {3*sets} field/span comparisons")
    named()

