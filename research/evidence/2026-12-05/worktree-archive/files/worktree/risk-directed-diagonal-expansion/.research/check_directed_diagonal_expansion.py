from functools import lru_cache
from itertools import product
from random import Random


def values(r, edges, c, b, prices):
    n = len(r)

    @lru_cache(None)
    def visit(row, remaining, paid_arcs):
        if row == n:
            return 0, 0, 0
        limits = [
            min(r[row], remaining[j]) if (row,j) in edges else
            min(remaining[j], c[row] + (b[row] if paid_arcs else 0)) if row==j else 0
            for j in range(n)
        ]
        mass_best, pay_best, cost_best = (-1, 0, 0)
        for amounts in product(*(range(t+1) for t in limits)):
            s = sum(amounts)
            if s > r[row]:
                continue
            mass, pay, cost = visit(row+1, tuple(a-t for a,t in zip(remaining, amounts)), paid_arcs)
            additional = max(0, amounts[row]-c[row])
            mass += s
            pay += additional
            cost += prices[row]*additional
            if mass > mass_best:
                mass_best, pay_best, cost_best = mass, pay, cost
            elif mass == mass_best:
                pay_best = min(pay_best, pay)
                cost_best = min(cost_best, cost)
        return mass_best, pay_best, cost_best
    
    # The recursion below uses separate cost- and mass-optimal witnesses at
    # equal volume. They have identical possible continuations by the state.
    free = visit(0, tuple(r), False)[0]
    full, mass, cost = visit(0, tuple(r), True)
    return sum(r)-free, None if full != sum(r) else (mass, cost)


def group_components(n, edges):
    reached = [{i} | {v for u,v in edges if u==i} for i in range(n)]
    for k in range(n):
        for i in range(n):
            if k in reached[i]:
                reached[i] |= reached[k]
    return {tuple(sorted(j for j in reached[i] if i in reached[j])) for i in range(n)}


def verify(r, c, b, prices, edges):
    d, optimum = values(r, edges, c, b, prices)
    group_results = []
    for group in group_components(len(r), edges):
        local_edges = {(i,j) for i,u in enumerate(group) for j,v in enumerate(group) if (u,v) in edges}
        dg, og = values([r[i] for i in group], local_edges, [c[i] for i in group],
                        [b[i] for i in group], [prices[i] for i in group])
        group_results.append((dg, og))
    assert d <= sum(dg for dg, _ in group_results)
    if optimum is None:
        assert any(og is None for _, og in group_results)
        return False
    assert all(og is not None for _, og in group_results)
    assert optimum == tuple(sum(og[i] for _, og in group_results) for i in range(2))
    mass, cost = optimum
    assert d <= mass <= d*sum(v > 0 for v in b)
    assert cost <= d*sum(p for p,v in zip(prices,b) if v > 0)
    return True


def run():
    for n in range(1, 9):
        chain = {(i,i+1) for i in range(n-1)}
        prices = list(range(1,n+1))
        assert values([1]*n, chain, [0]*n, [1]*n, prices) == (1, (n, sum(prices)))
        assert verify([1]*n, [0]*n, [1]*n, prices, chain)
    assert not verify([1]*3, [0]*3, [1,0,1], [4,2,0], {(0,1),(1,2)})
    cnt = yes = 0
    states = [(0,0,0), (1,0,1), (2,0,1), (2,1,1)]
    possible = [(i,j) for i in range(3) for j in range(3) if i != j]
    for mask in range(1 << len(possible)):
        edges = {e for i,e in enumerate(possible) if mask & (1 << i)}
        for case in product(states, repeat=3):
            r,c,b = map(list,zip(*case))
            yes += verify(r,c,b,[0,2,3],edges)
            cnt += 1
    rng = Random(212)
    for _ in range(320):
        n = rng.randint(1,4)
        edges = {(i,j) for i in range(n) for j in range(n) if i != j and rng.randrange(2)}
        r = [rng.randint(0,3) for _ in range(n)]
        c = [rng.randint(0,v) for v in r]
        b = [rng.randint(0,v-u) for u,v in zip(c,r)]
        yes += verify(r,c,b,[rng.randint(0,4) for _ in range(n)],edges)
        cnt += 1
    print(f"{cnt} exact directed instances ({yes} feasible), SCC cost and mass decomposition and sharp weighted chains passed")


if __name__ == "__main__":
    run()
